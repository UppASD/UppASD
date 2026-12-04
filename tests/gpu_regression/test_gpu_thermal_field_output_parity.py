#!/usr/bin/env python3
"""Compare finite-temperature total-field statistics on CPU and GPU paths."""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import run as regression


MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]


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


def field_stats(directory: Path) -> tuple[float, float, float]:
    path = regression.single_file(directory, "befftot.*.out", directory.name)
    rows = regression.numeric_table(path)
    components = [[row[column] for row in rows] for column in (3, 4, 5)]
    if any(len(values) < 128 for values in components):
        raise AssertionError(f"{directory.name}: too few total-field samples ({len(rows)} rows)")
    result = []
    for values in components:
        mean = sum(values) / len(values)
        variance = sum((value - mean) ** 2 for value in values) / len(values)
        result.append(math.sqrt(variance))
    return tuple(result)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--precision", choices=("DOUBLE", "SINGLE"), default="DOUBLE")
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    with tempfile.TemporaryDirectory(prefix="uppasd-gpu-thermal-field-output-") as temporary:
        root = Path(temporary)
        results: dict[str, tuple[float, float, float]] = {}
        configurations = (("cpu", False, "N", "300.0"),
                          ("gpu", True, "N", "300.0"),
                          ("gpu", True, "Y", "300.0"),
                          ("gpu", True, "N", "0.0"))
        for backend, gpu, measurement_mode, temperature in configurations:
            suffix = "zero" if temperature == "0.0" else measurement_mode
            name = f"thermal_field_{backend}_{suffix}"
            case = {
                "name": name,
                "fixture": "tests/SCsurf",
                "steps": 64,
                "restart_moments": MOMENTS,
                "restart_repeat": 8,
                "overrides": {
                    "ncell": "4 4 2", "BC": "P P P", "do_reduced": "Y",
                    "do_gpu_convolution": "N", "do_prn_beff": "Y", "beff_step": "1",
                    "beff_buff": "1", "do_avrg": "N", "do_sc": "N", "skyno": "N",
                    "do_prn_torques": "Y", "torques_step": "1", "torques_buff": "1",
                    "do_larmor_loc": "Y", "larm_step": "1", "larm_buff": "1",
                    "do_meminfo": "0", "plotenergy": "0", "temp": temperature,
                    "timestep": "1.0d-4", "damping": "0.4",
                },
            }
            if gpu:
                case["gpu_overrides"] = {"do_gpu_measurements": measurement_mode, "do_avrg": "N"}
            directory = root / name
            regression.prepare_run(case, defaults, gpu=gpu, destination=directory)
            env = {**os.environ, "OMP_NUM_THREADS": "1", "UPPASD_PRECISION": args.precision}
            completed = subprocess.run([str(binary)], cwd=directory, env=env, text=True,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
            (directory / "run.log").write_text(completed.stdout)
            if completed.returncode or "Simulation finished" not in completed.stdout:
                raise AssertionError(f"{name}: run failed ({completed.returncode}):\n{completed.stdout[-6000:]}")
            results[name] = field_stats(directory)
            for pattern in ("torques.*.out", "larmor_loc.*.out"):
                output = regression.single_file(directory, pattern, name)
                records = regression.numeric_table(output)
                if not records or not all(math.isfinite(value) for row in records for value in row):
                    raise AssertionError(f"{name}: {pattern} output is missing or non-finite")
            print(f"PASS {name}: component field standard deviations={results[name]}")

        cpu = results["thermal_field_cpu_N"]
        for name in ("thermal_field_gpu_N", "thermal_field_gpu_Y"):
            gpu = results[name]
            for component, (reference, observed) in enumerate(zip(cpu, gpu)):
                if reference <= 0.0 or abs(observed / reference - 1.0) > 0.25:
                    raise AssertionError(
                        f"{name}: thermal field component {component} spread differs from CPU: "
                        f"CPU={reference:.8g}, GPU={observed:.8g}")
            print(f"PASS {name}: finite-temperature field statistics within 25% of CPU")
        zero = results["thermal_field_gpu_zero"]
        for component, (thermal, baseline) in enumerate(zip(results["thermal_field_gpu_N"], zero)):
            if thermal < 10.0 * baseline:
                raise AssertionError(
                    f"GPU field component {component} does not show the finite-temperature contribution: "
                    f"T>0 spread={thermal:.8g}, T=0 spread={baseline:.8g}")
        print("PASS GPU positive-temperature field spread clearly exceeds the T=0 control")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
