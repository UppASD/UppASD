#!/usr/bin/env python3
"""Check initial GPU field snapshots, thermal statistics, and staging memory."""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import run as regression


MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]
THERMAL_SAMPLES = 16384
NATOM = 32
MOMENT = 1.0
ALPHA = 0.4
TEMPERATURE = 300.0
TIMESTEP = 1.0e-4
# Physical constants from source/Parameters/constants.f90; this fixture uses
# aunits N, so change_constants() does not replace them with unity.
K_BOLT = 1.38064852e-23
GAMMA = 1.760859644e11
MU_B = 9.274009994e-24


def visible_device() -> bool:
    nvidia = shutil.which("nvidia-smi")
    if nvidia:
        result = subprocess.run([nvidia, "-L"], capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and any(line.startswith("GPU ") for line in result.stdout.splitlines()):
            return True
    rocm = shutil.which("rocminfo")
    if rocm:
        result = subprocess.run([rocm], capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and "Name:                    gfx" in result.stdout:
            return True
    return False


def base_case(name: str, steps: int, temperature: float) -> dict:
    return {
        "name": name,
        "fixture": "tests/SCsurf",
        "steps": steps,
        "restart_moments": MOMENTS,
        "restart_repeat": 8,
        "overrides": {
            "ncell": "4 4 2", "BC": "P P P", "do_reduced": "Y", "aunits": "N",
            "do_gpu_convolution": "N", "do_avrg": "N", "do_sc": "N", "skyno": "N",
            "do_meminfo": "0", "plotenergy": "0", "temp": f"{temperature:.1f}",
            "timestep": "1.0d-4", "damping": "0.4", "gpu_rng_seed": "24680",
        },
    }


def execute(binary: Path, case: dict, directory: Path, *, gpu: bool, mode: str = "N",
            precision: str = "DOUBLE", extra_env: dict[str, str] | None = None) -> str:
    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    if gpu:
        case["gpu_overrides"] = {"do_gpu_measurements": mode, "do_avrg": "N"}
    regression.prepare_run(case, defaults, gpu=gpu, destination=directory)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "UPPASD_PRECISION": precision}
    if extra_env:
        env.update(extra_env)
    completed = subprocess.run([str(binary)], cwd=directory, env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    (directory / "run.log").write_text(completed.stdout)
    if completed.returncode or "Simulation finished" not in completed.stdout:
        raise AssertionError(f"{case['name']}: run failed ({completed.returncode}):\n{completed.stdout[-6000:]}")
    return completed.stdout


def first_field_row(directory: Path) -> tuple[float, float, float]:
    path = regression.single_file(directory, "befftot.*.out", directory.name)
    rows = regression.numeric_table(path)
    if not rows:
        raise AssertionError(f"{directory.name}: total-field output has no rows")
    return tuple(rows[0][column] for column in (3, 4, 5))


def sample_stats(samples: list[tuple[float, float, float]]) -> tuple[tuple[float, ...], tuple[float, ...]]:
    if len(samples) < THERMAL_SAMPLES - 1:
        raise AssertionError(f"only {len(samples)} thermal samples; expected about {THERMAL_SAMPLES}")
    means = []
    variances = []
    for component in range(3):
        values = [sample[component] for sample in samples]
        mean = sum(values) / len(values)
        means.append(mean)
        variances.append(sum((value - mean) ** 2 for value in values) / len(values))
    return tuple(means), tuple(variances)


def cpu_thermal_samples(directory: Path) -> list[tuple[float, float, float]]:
    path = regression.single_file(directory, "thermfields.*.out", directory.name)
    rows = regression.numeric_table(path)
    # The file stores step, site, ensemble, Bx, By, Bz, |B|.
    return [tuple(row[c] for c in (3, 4, 5)) for row in rows if int(row[1]) == 1 and int(row[0]) > 0]


def gpu_thermal_samples(log: str) -> list[tuple[float, float, float]]:
    pattern = re.compile(r"GPU_TEST_THERMAL_FIELD\s+([-+\deE.]+)\s+([-+\deE.]+)\s+([-+\deE.]+)")
    return [tuple(float(value) for value in match) for match in pattern.findall(log)]


def tracker_bytes(log: str) -> int:
    matches = re.findall(r"GPU_TENSOR_INVENTORY after_setup count=\d+ tracked_bytes=(\d+)", log)
    if len(matches) != 1:
        raise AssertionError("GPU setup log lacks a unique TensorMemoryTracker inventory")
    return int(matches[0])


def thermal_staging_estimate(log: str) -> int:
    match = re.search(r"GPU thermal snapshot staging\s+(\d+) B", log)
    if not match:
        raise AssertionError("GPU preflight did not report the thermal snapshot device-buffer estimate")
    return int(match.group(1))


def check_initial_field(binary: Path, root: Path, precision: str) -> dict[str, tuple[float, float, float]]:
    fields = {}
    for backend, gpu, mode in (("cpu", False, "N"), ("gpu_N", True, "N"), ("gpu_Y", True, "Y")):
        name = f"initial_field_{backend}"
        case = base_case(name, 1, TEMPERATURE)
        case["overrides"].update({
            "do_prn_beff": "Y", "beff_step": "1", "beff_buff": "1",
            "do_prn_torques": "Y", "torques_step": "1", "torques_buff": "1",
            "do_larmor_loc": "Y", "larm_step": "1", "larm_buff": "1",
        })
        directory = root / name
        execute(binary, case, directory, gpu=gpu, mode=mode, precision=precision)
        fields[name] = first_field_row(directory)
        for pattern in ("torques.*.out", "larmor_loc.*.out"):
            output = regression.single_file(directory, pattern, name)
            records = regression.numeric_table(output)
            if not records or not all(math.isfinite(value) for row in records for value in row):
                raise AssertionError(f"{name}: {pattern} output is missing or non-finite")

    cpu = fields["initial_field_cpu"]
    cpu_norm = math.sqrt(sum(value * value for value in cpu))
    tolerance = 1e-8 if precision == "DOUBLE" else 5e-5
    for backend in ("gpu_N", "gpu_Y"):
        gpu = fields[f"initial_field_{backend}"]
        difference = math.sqrt(sum((a - b) ** 2 for a, b in zip(cpu, gpu)))
        relative = difference / max(cpu_norm, 1e-300)
        if relative > tolerance:
            raise AssertionError(
                f"first befftot row differs for do_gpu_measurements {backend[-1]}: "
                f"CPU={cpu}, GPU={gpu}, relative norm error={relative:.3e}, tolerance={tolerance:.1e}")
        print(f"PASS first befftot row, GPU measurements {backend[-1]}: relative error={relative:.3e}")
    return fields


def check_thermal_statistics(binary: Path, root: Path, precision: str) -> None:
    statistics = {}
    for backend, gpu, temperature in (("cpu", False, TEMPERATURE), ("gpu", True, TEMPERATURE),
                                      ("cpu_zero", False, 0.0), ("gpu_zero", True, 0.0)):
        name = f"noise_{backend}"
        case = base_case(name, THERMAL_SAMPLES, temperature)
        if gpu:
            case["overrides"].update({"do_thermfield": "N", "do_prn_beff": "N"})
            log = execute(binary, case, root / name, gpu=True, precision=precision,
                          extra_env={"UPPASD_GPU_TEST_TRACE_THERMAL_FIELD": "1"})
            samples = gpu_thermal_samples(log)
        else:
            case["overrides"].update({
                "do_thermfield": "Y", "thermfield_step": "1", "thermfield_buff": "64",
                "do_prn_beff": "N",
            })
            execute(binary, case, root / name, gpu=False, precision=precision)
            samples = cpu_thermal_samples(root / name)
        statistics[name] = sample_stats(samples)
        print(f"PASS {name}: thermal means={statistics[name][0]} variances={statistics[name][1]}")

    expected_variance = (2 * ALPHA * K_BOLT * TEMPERATURE /
                         (TIMESTEP * GAMMA * MU_B * MOMENT))
    for backend in ("cpu", "gpu"):
        means_t, variances_t = statistics[f"noise_{backend}"]
        _, variances_zero = statistics[f"noise_{backend}_zero"]
        for component in range(3):
            corrected = variances_t[component] - variances_zero[component]
            if corrected <= 0 or abs(corrected / expected_variance - 1.0) > 0.05:
                raise AssertionError(
                    f"{backend} thermal component {component} variance={corrected:.8g}; "
                    f"expected {expected_variance:.8g} within 5% after subtracting T=0")
            mean_tolerance = 0.02 * math.sqrt(expected_variance)
            if abs(means_t[component]) > mean_tolerance:
                raise AssertionError(
                    f"{backend} thermal component {component} mean={means_t[component]:.8g}; "
                    f"expected about zero (limit {mean_tolerance:.8g})")
        print(f"PASS {backend} per-component thermal variance vs analytic value {expected_variance:.8g} (5%)")


def check_staging_tracker(binary: Path, root: Path, precision: str, fast_copy: bool) -> None:
    for mode in ("N", "Y"):
        inventories = {}
        estimates = {}
        for label, outputs in (("off", False), ("on", True)):
            name = f"thermal_staging_{mode}_{label}"
            case = base_case(name, 1, TEMPERATURE)
            case["overrides"].update({"do_gpu_measurements": mode})
            if outputs:
                case["overrides"].update({"do_prn_beff": "Y", "beff_step": "1"})
            else:
                case["overrides"].update({"do_prn_beff": "N", "do_prn_torques": "N", "do_larmor_loc": "N"})
            log = execute(binary, case, root / name, gpu=True, mode=mode, precision=precision,
                          extra_env={"UPPASD_GPU_TEST_MEM_SNAPSHOT": "1"})
            inventories[label] = tracker_bytes(log)
            estimates[label] = thermal_staging_estimate(log)
        expected = 3 * NATOM * 1 * (8 if precision == "DOUBLE" else 4) if fast_copy else 0
        actual_delta = inventories["on"] - inventories["off"]
        if estimates["on"] != expected or estimates["off"] != 0 or actual_delta != expected:
            raise AssertionError(
                f"mode {mode} thermal staging budget/tracker mismatch: expected={expected} B, "
                f"estimate_on/off={estimates['on']}/{estimates['off']} B, "
                f"tracker delta={actual_delta} B")
        print(f"PASS mode {mode} thermal staging tracker: {actual_delta} B, estimate={expected} B")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--precision", choices=("DOUBLE", "SINGLE"), default="DOUBLE")
    parser.add_argument("--fast-copy", action="store_true")
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    with tempfile.TemporaryDirectory(prefix="uppasd-gpu-thermal-field-output-") as temporary:
        root = Path(temporary)
        check_initial_field(binary, root, args.precision)
        check_thermal_statistics(binary, root, args.precision)
        check_staging_tracker(binary, root, args.precision, args.fast_copy)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
