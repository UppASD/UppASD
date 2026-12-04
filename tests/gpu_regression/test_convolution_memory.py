#!/usr/bin/env python3
"""Compare a convolution SD run before/after setup-memory release.

Usage: test_convolution_memory.py --before-bin PATH --after-bin PATH --precision DOUBLE|SINGLE
The two executables must differ only by the memory-lifetime change under test.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

import run as regression


SNAPSHOT = re.compile(r"GPU_MEM_SNAPSHOT (after_setup|after_first_step) free=(\d+) total=(\d+) used=(\d+)")
OUTPUTS = ("befftot.*.out", "totenergy.*.out", "restart.*.out")
MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]


def run_one(binary: Path, destination: Path, precision: str, fixture: str,
            ncell: str, compare_outputs: bool) -> tuple[dict[str, tuple[int, int, int]], dict[str, bytes]]:
    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    case = {
        "name": "convolution_memory_sd",
        "fixture": fixture,
        "steps": 3,
        "gpu_overrides": {"do_gpu_measurements": "Y", "do_avrg": "N"},
        "overrides": {
            "ncell": ncell, "BC": "P P P", "do_reduced": "Y",
            "do_gpu_convolution": "Y", "do_sc": "N", "skyno": "N",
            "do_meminfo": "0", "temp": "0.0", "damping": "0.0",
            "do_prn_beff": "Y" if compare_outputs else "N", "beff_step": "1", "beff_buff": "1",
            "do_tottraj": "Y" if compare_outputs else "N", "tottraj_step": "1", "tottraj_buff": "1",
            "plotenergy": "1" if compare_outputs else "0", "ene_step": "1", "ene_buff": "1",
        },
    }
    if fixture == "tests/SCsurf":
        case["restart_moments"] = MOMENTS
        case["restart_repeat"] = 8
    regression.prepare_run(case, defaults, gpu=True, destination=destination)
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "UPPASD_PRECISION": precision,
                "UPPASD_GPU_TEST_MEM_SNAPSHOT": "1"})
    completed = subprocess.run([str(binary)], cwd=destination, env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log_path = destination / "run.log"
    log_path.write_text(completed.stdout)
    if completed.returncode:
        raise RuntimeError(f"{binary}: run failed ({completed.returncode}); see {log_path}")
    snapshots = {stage: (int(free), int(total), int(used))
                 for stage, free, total, used in SNAPSHOT.findall(completed.stdout)}
    if set(snapshots) != {"after_setup", "after_first_step"}:
        raise AssertionError(f"{binary}: incomplete device-memory snapshots: {snapshots}")
    files = {path.name: path.read_bytes()
             for pattern in OUTPUTS for path in destination.glob(pattern)}
    if compare_outputs and not any(name.startswith("befftot.") for name in files):
        raise AssertionError("field output missing; enable do_prn_beff")
    if compare_outputs and not any(name.startswith("totenergy.") for name in files):
        raise AssertionError("energy output missing")
    if compare_outputs and not any(name.startswith("restart.") for name in files):
        raise AssertionError("trajectory/restart output missing")
    return snapshots, files


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before-bin", type=Path, required=True)
    parser.add_argument("--after-bin", type=Path, required=True)
    parser.add_argument("--precision", choices=("DOUBLE", "SINGLE"), required=True)
    parser.add_argument("--fixture", default="tests/SCsurf")
    parser.add_argument("--ncell", default="4 4 2")
    parser.add_argument("--snapshot-only", action="store_true",
                        help="measure memory on a larger fixture without writing parity outputs")
    args = parser.parse_args()
    before_bin, after_bin = args.before_bin.resolve(), args.after_bin.resolve()
    if not before_bin.is_file() or not after_bin.is_file():
        raise SystemExit("both comparison binaries must exist")

    with tempfile.TemporaryDirectory(prefix="uppasd-convolution-memory-") as temp:
        root = Path(temp)
        compare_outputs = not args.snapshot_only
        before, before_files = run_one(before_bin, root / "before", args.precision,
                                       args.fixture, args.ncell, compare_outputs)
        after, after_files = run_one(after_bin, root / "after", args.precision,
                                     args.fixture, args.ncell, compare_outputs)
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
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
