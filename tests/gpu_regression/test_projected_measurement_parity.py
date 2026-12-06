#!/usr/bin/env python3
"""Compare projected Fortran measurement outputs in CPU and GPU modes."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run as runner


def visible_device() -> bool:
    for command in (("nvidia-smi", "-L"), ("rocminfo",)):
        executable = shutil.which(command[0])
        if not executable:
            continue
        result = subprocess.run([executable, *command[1:]], capture_output=True,
                                text=True, timeout=10)
        if result.returncode == 0 and (
                (command[0] == "nvidia-smi" and "GPU " in result.stdout) or
                (command[0] == "rocminfo" and "gfx" in result.stdout.lower())):
            return True
    return False


def compare_file(cpu: Path, gpu: Path, label: str, precision: str) -> None:
    left = runner.numeric_table(cpu)
    right = runner.numeric_table(gpu)
    if not left or len(left) != len(right):
        raise AssertionError(f"{label}: row count CPU={len(left)} GPU={len(right)}")
    # The Fortran projected writers print eight significant decimal digits;
    # use a one-digit rounding floor plus precision-specific relative checks.
    rtol, atol = ((5e-4, 2e-6) if precision == "SINGLE" else (1e-8, 2e-8))
    max_abs = max_rel = 0.0
    for row_index, (cpu_row, gpu_row) in enumerate(zip(left, right)):
        if len(cpu_row) != len(gpu_row):
            raise AssertionError(f"{label} row {row_index}: column count differs")
        for column, (expected, actual) in enumerate(zip(cpu_row, gpu_row)):
            error = abs(expected - actual)
            relative = error / max(abs(expected), 1.0)
            max_abs = max(max_abs, error)
            max_rel = max(max_rel, relative)
            if error > atol + rtol * abs(expected):
                raise AssertionError(
                    f"{label} row {row_index}, column {column}: CPU={expected:.17g}, "
                    f"GPU={actual:.17g}, abs={error:.3e}, rel={relative:.3e}")
    print(f"PASS {label}: {len(left)} rows, max abs={max_abs:.2e}, max rel={max_rel:.2e}")


def run_case(binary: Path, root: Path, name: str, fixture: str,
             overrides: dict[str, str], precision: str) -> tuple[Path, Path]:
    case = {
        "name": name,
        "fixture": fixture,
        "steps": 40,
        "overrides": {
            "Nstep": "40", "temp": "0.0", "tseed": "1731",
            "damping": "0.0", "do_avrg": "Y", "avrg_step": "5",
            "avrg_buff": "4", "do_cumu": "Y", "cumu_step": "4",
            "cumu_buff": "2", "plotenergy": "0", "do_tottraj": "N",
            "do_ams": "N", "do_magdos": "N", "do_stiffness": "N",
            **overrides,
        },
        "cpu_overrides": {"do_gpu_measurements": "N"},
        "gpu_overrides": {"do_gpu_measurements": "Y"},
    }
    cpu_dir, gpu_dir = root / f"{name}-cpu", root / f"{name}-gpu"
    for is_gpu, directory in ((False, cpu_dir), (True, gpu_dir)):
        runner.prepare_run(case, {}, is_gpu, directory)
        if fixture.endswith("Mappings/FeCo/random"):
            input_path = directory / "inpsd.dat"
            text = input_path.read_text()
            text = runner.set_input_value(text, "ncell", "2 2 2")
            text = runner.set_input_value(text, "ip_mode", "N")
            # This mapping example is normally a long MC/IP run. The parity
            # case uses only its random-alloy geometry and deterministic SD.
            text = "\n".join(
                line for line in text.splitlines()
                if line.split()[:1] and line.split()[0].lower() not in
                {"ip_temp", "ip_mcnstep", "mcnstep"}) + "\n"
            input_path.write_text(text)
        runner.run(binary.resolve(), directory)
    return cpu_dir, gpu_dir


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--precision", choices=("DOUBLE", "SINGLE"), default="DOUBLE")
    args = parser.parse_args()
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    precision = os.environ.get("UPPASD_PRECISION", args.precision).upper()
    with tempfile.TemporaryDirectory(prefix="uppasd-projected-measurements-") as temporary:
        root = Path(temporary)
        base_overrides = {"do_proj_avrg": "N", "do_projch_avrg": "N", "do_cumu_proj": "N"}
        _, baseline_b2 = run_case(args.binary, root, "projected-base-b2", "tests/FeCo", base_overrides, precision)
        _, baseline_alloy = run_case(args.binary, root, "projected-base-alloy",
                                     "examples/Mappings/FeCo/random", base_overrides, precision)

        cases = (
            ("projected-type", "tests/FeCo",
             {"do_proj_avrg": "Y", "do_projch_avrg": "N", "do_cumu_proj": "Y"},
             ("projavgs.FeCo__B2.out", "projcumulants.FeCo__B2.out"), baseline_b2),
            ("projected-site", "tests/FeCo",
             {"do_proj_avrg": "A", "do_projch_avrg": "N", "do_cumu_proj": "N"},
             ("projavgs.FeCo__B2.out",), baseline_b2),
            ("projected-chemistry", "examples/Mappings/FeCo/random",
             {"do_proj_avrg": "N", "do_projch_avrg": "Y", "do_cumu_proj": "N",
              "ncell": "2 2 2"},
             ("projchavgs.bccFe100.out",), baseline_alloy),
        )
        for name, fixture, overrides, outputs, baseline in cases:
            cpu_dir, gpu_dir = run_case(args.binary, root, name, fixture, overrides, precision)
            for output in outputs:
                cpu_file, gpu_file = cpu_dir / output, gpu_dir / output
                if not cpu_file.is_file() or not gpu_file.is_file():
                    raise AssertionError(
                        f"{name}: expected {output}; CPU files={sorted(p.name for p in cpu_dir.iterdir())}; "
                        f"GPU files={sorted(p.name for p in gpu_dir.iterdir())}")
                compare_file(cpu_file, gpu_file, f"{name}/{output}", precision)

            # Projection snapshots must not alter the device-produced ordinary
            # averages or cumulants.
            for pattern in ("averages.*.out", "cumulants.*.out"):
                for baseline_file in baseline.glob(pattern):
                    projected_file = gpu_dir / baseline_file.name
                    if not projected_file.is_file() or projected_file.read_bytes() != baseline_file.read_bytes():
                        raise AssertionError(f"{name}: ordinary output changed: {baseline_file.name}")

        # CPU projected averages are part of do_avrg, but projected cumulants
        # have their own cadence and remain active when do_avrg/do_cumu are off.
        cpu_dir, gpu_dir = run_case(
            args.binary, root, "projected-cumulant-only", "tests/FeCo",
            {"do_avrg": "N", "do_proj_avrg": "Y", "do_projch_avrg": "N",
             "do_cumu": "N", "do_cumu_proj": "Y"}, precision)
        projected_average = "projavgs.FeCo__B2.out"
        if (cpu_dir / projected_average).exists() or (gpu_dir / projected_average).exists():
            raise AssertionError("do_avrg N unexpectedly wrote projected averages")
        projected_cumulant = "projcumulants.FeCo__B2.out"
        cpu_cumulant, gpu_cumulant = cpu_dir / projected_cumulant, gpu_dir / projected_cumulant
        if not cpu_cumulant.is_file() or not gpu_cumulant.is_file():
            raise AssertionError(
                f"projected cumulant-only: expected {projected_cumulant}; "
                f"CPU files={sorted(p.name for p in cpu_dir.iterdir())}; "
                f"GPU files={sorted(p.name for p in gpu_dir.iterdir())}")
        compare_file(cpu_cumulant, gpu_cumulant, "projected-cumulant-only", precision)
        print("PASS GPU ordinary average/cumulant files unchanged with projections enabled")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
