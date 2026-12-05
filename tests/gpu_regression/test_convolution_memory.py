#!/usr/bin/env python3
"""Compare a convolution SD run before/after setup-memory release.

Usage: test_convolution_memory.py --before-bin PATH --after-bin PATH --precision DOUBLE|SINGLE
The two executables must differ only by the memory-lifetime change under test.
Run with no competing GPU workloads: cudaMemGetInfo reports device-wide usage.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import run as regression


SNAPSHOT = re.compile(r"GPU_MEM_SNAPSHOT (after_setup|after_first_step) free=(\d+) total=(\d+) used=(\d+)")
TENSOR_INVENTORY = re.compile(r"GPU_TENSOR_INVENTORY (after_setup|after_first_step) count=(\d+) tracked_bytes=(\d+)")
RELEASE_ESTIMATE = re.compile(r"Gpu:\s+releasable convolution staging\s+(\d+) B")
SPARSE_ESTIMATE = re.compile(r"Gpu:\s+releasable SD sparse pair inputs\s+(\d+) B")
KERNEL_REAL_ESTIMATE = re.compile(
    r"Gpu:\s+convolution tensor kernel_real \(setup only\)\s+(\d+) B")
SPARSE_ALLOCATION_ESTIMATE = re.compile(r"Gpu:\s+sparse input\s+\S+\s+(\d+) B")
OUTPUTS = ("befftot.*.out", "totenergy.*.out", "restart.*.out")
MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]
FFT_WORKAREA_MARGIN_BYTES = 1 * 1024 * 1024


def run_one(binary: Path, destination: Path, precision: str, fixture: str,
            ncell: str, compare_outputs: bool,
            convolution: str, retain_memory: bool = False) -> tuple[dict[str, tuple[int, int, int]], dict[str, bytes], int | None,
                                       dict[str, tuple[int, int]]]:
    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    case = {
        "name": "convolution_memory_sd",
        "fixture": fixture,
        "steps": 3,
        "gpu_overrides": {"do_gpu_measurements": "Y", "do_avrg": "N"},
        "overrides": {
            "ncell": ncell, "BC": "P P P", "do_reduced": "Y",
            "do_gpu_convolution": convolution, "do_sc": "N", "skyno": "N",
            "do_meminfo": "0", "temp": "0.0", "damping": "0.0",
            "do_prn_beff": "Y" if compare_outputs else "N", "beff_step": "1", "beff_buff": "1",
            "do_tottraj": "Y" if compare_outputs else "N", "tottraj_step": "1", "tottraj_buff": "1",
            "plotenergy": "1" if compare_outputs else "0", "ene_step": "1", "ene_buff": "1",
        },
    }
    if fixture == "tests/SCsurf":
        if compare_outputs:
            case["restart_moments"] = MOMENTS
            case["restart_repeat"] = 8
        else:
            # Large memory snapshots cannot use the small checked-in restart
            # configuration.  Let UppASD initialize moments for this
            # measurement-only run instead.
            case["overrides"]["Initmag"] = "1"
    regression.prepare_run(case, defaults, gpu=True, destination=destination)
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "UPPASD_PRECISION": precision,
                "UPPASD_GPU_TEST_MEM_SNAPSHOT": "1"})
    if retain_memory:
        env["UPPASD_GPU_TEST_RETAIN_CONVOLUTION_MEMORY"] = "1"
    completed = subprocess.run([str(binary)], cwd=destination, env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log_path = destination / "run.log"
    log_path.write_text(completed.stdout)
    if completed.returncode:
        raise RuntimeError(f"{binary}: run failed ({completed.returncode}); last output follows:\n"
                           f"{completed.stdout[-8000:]}")
    snapshots = {stage: (int(free), int(total), int(used))
                 for stage, free, total, used in SNAPSHOT.findall(completed.stdout)}
    if set(snapshots) != {"after_setup", "after_first_step"}:
        raise AssertionError(f"{binary}: incomplete device-memory snapshots: {snapshots}")
    inventories = {stage: (int(count), int(bytes_))
                   for stage, count, bytes_ in TENSOR_INVENTORY.findall(completed.stdout)}
    if set(inventories) != {"after_setup", "after_first_step"}:
        raise AssertionError(f"{binary}: incomplete per-tensor inventories: {inventories}")
    files = {path.name: path.read_bytes()
             for pattern in OUTPUTS for path in destination.glob(pattern)}
    if compare_outputs and not any(name.startswith("befftot.") for name in files):
        raise AssertionError("field output missing; enable do_prn_beff")
    if compare_outputs and not any(name.startswith("totenergy.") for name in files):
        raise AssertionError("energy output missing")
    if compare_outputs and not any(name.startswith("restart.") for name in files):
        raise AssertionError("trajectory/restart output missing")
    estimates = RELEASE_ESTIMATE.findall(completed.stdout)
    sparse = SPARSE_ESTIMATE.findall(completed.stdout)
    kernel_real = KERNEL_REAL_ESTIMATE.findall(completed.stdout)
    sparse_allocations = [int(value) for value in SPARSE_ALLOCATION_ESTIMATE.findall(completed.stdout)]
    expected_saving = None
    if convolution == "Y":
        if len(estimates) != 1 or len(sparse) != 1 or len(kernel_real) != 1:
            raise AssertionError("convolution run lacks unique staging and per-allocation estimates")
        if int(estimates[0]) != int(kernel_real[0]):
            raise AssertionError(
                f"kernel_real setup estimate={kernel_real[0]} B disagrees with releasable staging="
                f"{estimates[0]} B")
        if not sparse_allocations or sum(sparse_allocations) != int(sparse[0]):
            raise AssertionError(
                f"sparse per-allocation sum={sum(sparse_allocations)} B disagrees with aggregate="
                f"{sparse[0]} B")
        expected_saving = int(kernel_real[0]) + sum(sparse_allocations)
    print(f"MEMORY_DIAGNOSTICS {destination.name} precision={precision}")
    for line in completed.stdout.splitlines():
        if ("planned device tensor inventory" in line or "convolution tensor " in line or
                "FFT convolution steady-state" in line or "releasable convolution staging" in line or
                "releasable SD sparse pair inputs" in line or "sparse input " in line or
                "cuFFT plan workspace" in line or
                "GPU_MEM_SNAPSHOT" in line or
                line.startswith("GPU_TENSOR_INVENTORY ") or line.startswith("GPU_TENSOR ")):
            print(line)
    return snapshots, files, expected_saving, inventories


def require_idle_gpu() -> None:
    nvidia_smi = shutil.which("nvidia-smi")
    if not nvidia_smi:
        return
    query = subprocess.run([nvidia_smi, "--query-compute-apps=pid", "--format=csv,noheader"],
                          capture_output=True, text=True, timeout=10)
    if query.returncode != 0:
        raise RuntimeError("could not verify GPU idleness before device-wide memory measurement: " +
                           query.stderr.strip())
    if query.stdout.strip():
        raise RuntimeError("memory snapshots require an idle GPU; active compute PIDs: " +
                           ", ".join(line.strip() for line in query.stdout.splitlines() if line.strip()))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before-bin", type=Path, required=True)
    parser.add_argument("--after-bin", type=Path, required=True)
    parser.add_argument("--precision", choices=("DOUBLE", "SINGLE"), required=True)
    parser.add_argument("--fixture", default="tests/SCsurf")
    parser.add_argument("--ncell", default="4 4 2")
    parser.add_argument("--convolution", choices=("Y", "N"), default="Y")
    parser.add_argument("--snapshot-only", action="store_true",
                        help="measure memory on a larger fixture without writing parity outputs")
    parser.add_argument("--assert-saving", action="store_true",
                        help="assert measured setup/first-step saving against staging + sparse-byte estimates")
    parser.add_argument("--retain-before", action="store_true",
                        help="use the startup test hook to keep setup allocations in the before run")
    args = parser.parse_args()
    before_bin, after_bin = args.before_bin.resolve(), args.after_bin.resolve()
    if not before_bin.is_file() or not after_bin.is_file():
        raise SystemExit("both comparison binaries must exist")

    with tempfile.TemporaryDirectory(prefix="uppasd-convolution-memory-") as temp:
        root = Path(temp)
        require_idle_gpu()
        compare_outputs = not args.snapshot_only
        before, before_files, expected_saving, before_inventory = run_one(
            before_bin, root / "before", args.precision, args.fixture, args.ncell,
            compare_outputs, args.convolution, retain_memory=args.retain_before)
        require_idle_gpu()
        after, after_files, after_expected_saving, after_inventory = run_one(
            after_bin, root / "after", args.precision, args.fixture, args.ncell,
            compare_outputs, args.convolution)
        if expected_saving is None:
            expected_saving = after_expected_saving
        if expected_saving is not None:
            for stage in ("after_setup", "after_first_step"):
                before_count, before_bytes = before_inventory[stage]
                after_count, after_bytes = after_inventory[stage]
                tracked_saving = before_bytes - after_bytes
                print(f"{stage}: tracked tensors before={before_count}/{before_bytes} B; "
                      f"after={after_count}/{after_bytes} B; saving={tracked_saving} B "
                      f"(estimate={expected_saving} B)")
                if tracked_saving != expected_saving:
                    raise AssertionError(
                        f"{stage}: per-tensor tracked saving={tracked_saving} B, "
                        f"expected kernel_real + named sparse tensors={expected_saving} B")
        if compare_outputs and before_files.keys() != after_files.keys():
            raise AssertionError(f"output sets differ: before={sorted(before_files)}, after={sorted(after_files)}")
        if compare_outputs:
            changed = [name for name in before_files if before_files[name] != after_files[name]]
            if changed:
                raise AssertionError(f"memory-only change altered output bytes: {changed}")
            print(f"bitwise fields/energy/trajectory parity: {len(before_files)} files identical ({args.precision})")
        for stage in ("after_setup", "after_first_step"):
            bfree, btotal, bused = before[stage]
            afree, atotal, aused = after[stage]
            if btotal != atotal:
                raise AssertionError(f"device total memory differs: before={btotal}, after={atotal}")
            print(f"{stage}: before used={bused} B free={bfree} B; after used={aused} B free={afree} B; saving={bused-aused} B")
            if args.assert_saving:
                if expected_saving is None:
                    raise AssertionError("build output lacks staging/sparse release estimates")
                measured_saving = bused - aused
                if abs(measured_saving - expected_saving) > FFT_WORKAREA_MARGIN_BYTES:
                    raise AssertionError(
                        f"{stage}: device-wide saving={measured_saving} B, expected released "
                        f"kernel_real setup tensor + SD sparse arrays={expected_saving} B, "
                        f"allocator/FFT-workspace margin={FFT_WORKAREA_MARGIN_BYTES} B. "
                        "Check the printed per-tensor inventories: a missing kernel_real release "
                        "must not be hidden by omitting it from the expected estimate.")
                print(f"  saving check: measured={measured_saving} B expected={expected_saving} B "
                      f"(FFT work-area margin={FFT_WORKAREA_MARGIN_BYTES} B)")
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
