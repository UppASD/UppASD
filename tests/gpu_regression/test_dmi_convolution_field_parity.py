#!/usr/bin/env python3
"""Compare non-collinear DMI effective fields across CPU/GPU backends."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

import run as regression


MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]


def fields(directory: Path, expected_atoms: int = 32) -> list[float]:
    path = regression.single_file(directory, "befftot.*.out", directory.name)
    rows = regression.numeric_table(path)
    # Rows are iteration, site, replica, Bx, By, Bz, |B|.
    blocks: dict[tuple[int, int], list[list[float]]] = {}
    for row in rows:
        if len(row) < 7:
            raise AssertionError(f"{directory.name}: malformed field row: {row}")
        blocks.setdefault((int(row[0]), int(row[2])), []).append(row)
    if not blocks:
        raise AssertionError(f"{directory.name}: field output contains no numeric rows")
    complete = []
    for key, block in blocks.items():
        site_ids = [int(row[1]) for row in block]
        if len(site_ids) != len(set(site_ids)):
            raise AssertionError(f"{directory.name}: duplicate atom records in field block {key}")
        if set(site_ids) == set(range(1, expected_atoms + 1)):
            complete.append((key, block))
    if not complete:
        counts = {key: len(block) for key, block in blocks.items()}
        raise AssertionError(f"{directory.name}: no complete 32-site field block; counts={counts}")
    # The first complete sample is the startup-state field under test. Never
    # skip a zero block: a missing device field must fail parity.
    _, sample = min(complete, key=lambda item: item[0])
    sample.sort(key=lambda row: int(row[1]))
    return [value for row in sample for value in row[3:6]]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    precision = os.environ.get("UPPASD_PRECISION", "DOUBLE").upper()
    tolerance = 2e-8 if precision == "DOUBLE" else 2e-5
    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)

    base = {
        "name": "noncollinear_dmi_field",
        "fixture": "tests/SCsurf",
        "steps": 1,
        "restart_moments": MOMENTS,
        "restart_repeat": 8,
        "overrides": {
            "ncell": "4 4 2", "BC": "P P P", "do_reduced": "Y",
            "do_gpu_convolution": "N", "do_sc": "N", "skyno": "N",
            "do_meminfo": "0", "plotenergy": "0", "do_prn_beff": "Y",
            "beff_step": "1", "beff_buff": "1", "damping": "0.0",
        },
    }
    configurations = (
        ("cpu_sparse", False, "N", "P P P", "Y", None),
        ("cpu_convolution", False, "N", "P P P", "Y", None),
        ("gpu_sparse_fortran_measurement", True, "N", "P P P", "Y", "N"),
        ("gpu_sparse_device_measurement", True, "N", "P P P", "Y", "Y"),
        ("gpu_convolution", True, "Y", "P P P", "Y", "Y"),
        ("cpu_open_full", False, "N", "0 0 0", "N", None),
        ("gpu_open_full_fortran_measurement", True, "N", "0 0 0", "N", "N"),
        ("gpu_open_full_device_measurement", True, "N", "0 0 0", "N", "Y"),
    )
    with tempfile.TemporaryDirectory(prefix="uppasd-dmi-field-parity-") as temporary:
        root = Path(temporary)
        measured: dict[str, list[float]] = {}
        defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
        # Reduced site-shared coupling arrays are not valid for open boundaries.
        # Require the same early refusal from both CPU and GPU selectors.
        for name, gpu in (("cpu_open_reduced", False), ("gpu_open_reduced", True)):
            rejected_case = dict(base)
            rejected_case["overrides"] = {**base["overrides"], "BC": "0 0 0", "do_reduced": "Y"}
            directory = root / name
            regression.prepare_run(rejected_case, defaults, gpu=gpu, destination=directory)
            completed = subprocess.run(
                [str(binary)], cwd=directory, text=True, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT, env={**os.environ, "OMP_NUM_THREADS": "1"})
            (directory / "run.log").write_text(completed.stdout)
            if completed.returncode == 0 or "do_reduced Y shares a type stencil" not in completed.stdout:
                raise AssertionError(f"{name}: expected reduced open-boundary refusal; log:\n{completed.stdout}")
            print(f"PASS {name}: incomplete shared stencil refused")

        # A one-cell open cluster has NH == N, so do_reduced Y does not use a
        # shared type stencil and must remain supported on CPU and GPU.
        for name, gpu in (("cpu_single_cell_open_reduced", False),
                          ("gpu_single_cell_open_reduced", True)):
            single_cell_case = dict(base)
            single_cell_case["restart_moments"] = [[0.0, 0.0, 1.0], [0.6, 0.0, 0.8]]
            single_cell_case["restart_repeat"] = 1
            single_cell_case["overrides"] = {**base["overrides"], "ncell": "1 1 1",
                "BC": "0 0 0", "do_reduced": "Y", "do_gpu_convolution": "N"}
            if gpu:
                single_cell_case["gpu_overrides"] = {"do_gpu_measurements": "Y", "do_avrg": "N"}
            directory = root / name
            regression.prepare_run(single_cell_case, defaults, gpu=gpu, destination=directory)
            regression.run(binary, directory)
            if "Simulation finished" not in (directory / "run.log").read_text():
                raise AssertionError(f"{name}: expected the one-cell open reduced run to finish")
            print(f"PASS {name}: single-cell open boundaries with do_reduced Y")

        # A kagome monolayer has only in-plane couplings, so BC P P 0 retains
        # the complete type-shared stencil. Compare the reduced and explicit
        # per-site forms bit for bit within each backend.
        mono_base = {
            "name": "kagome_reduced_stencil",
            "fixture": "tests/kagome",
            "steps": 1,
            "restart_moments": [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]],
            "restart_repeat": 16,
            "overrides": {
                "ncell": "4 4 1", "BC": "P P 0", "do_reduced": "N",
                "do_gpu_convolution": "N", "do_sc": "N", "skyno": "N",
                "do_meminfo": "0", "plotenergy": "0", "do_prn_beff": "Y",
                "beff_step": "1", "beff_buff": "1", "damping": "0.0",
                "temp": "0.0", "do_avrg": "N",
            },
        }
        mono_fields: dict[str, list[float]] = {}
        for backend, gpu in (("cpu", False), ("gpu", True)):
            for reduced in ("N", "Y"):
                name = f"kagome_monolayer_{backend}_reduced_{reduced}"
                mono_case = dict(mono_base)
                mono_case["name"] = name
                mono_case["overrides"] = {**mono_base["overrides"], "do_reduced": reduced}
                if gpu:
                    mono_case["gpu_overrides"] = {"do_gpu_measurements": "Y", "do_avrg": "N"}
                directory = root / name
                regression.prepare_run(mono_case, defaults, gpu=gpu, destination=directory)
                regression.run(binary, directory)
                if "Simulation finished" not in (directory / "run.log").read_text():
                    raise AssertionError(f"{name}: simulation did not finish")
                mono_fields[name] = fields(directory, expected_atoms=48)
            explicit = mono_fields[f"kagome_monolayer_{backend}_reduced_N"]
            reduced_values = mono_fields[f"kagome_monolayer_{backend}_reduced_Y"]
            if explicit != reduced_values:
                first = next(i for i, (left, right) in enumerate(zip(explicit, reduced_values)) if left != right)
                raise AssertionError(
                    f"kagome monolayer {backend} reduced Y differs from N bitwise at field value {first}: "
                    f"{reduced_values[first]!r} != {explicit[first]!r}")
            print(f"PASS kagome monolayer {backend}: do_reduced Y matches N bit for bit")

        for name, gpu, convolution, boundary, reduced, gpu_measurements in configurations:
            case = dict(base)
            case["overrides"] = {**base["overrides"], "BC": boundary,
                                  "do_reduced": reduced, "do_gpu_convolution": convolution}
            if name == "cpu_convolution":
                case["overrides"]["do_convolution"] = "Y"
            if gpu and gpu_measurements is not None:
                # CpuRestMeasurement snapshots the device field together with
                # each queued sample. The Fortran-only measurement path has no
                # device-field snapshot and can print stale host beff data.
                case["gpu_overrides"] = {"do_gpu_measurements": gpu_measurements, "do_avrg": "N"}
            directory = root / name
            regression.prepare_run(case, defaults, gpu=gpu, destination=directory)
            regression.run(binary, directory)
            if name == "cpu_convolution":
                log = (directory / "run.log").read_text()
                if not re.search(r"CPU Hamiltonian backend: requested=\S+ resolved=convolution", log):
                    raise AssertionError(f"{name}: CPU convolution backend did not resolve; log:\n{log}")
            measured[name] = fields(directory)

        reference = measured["cpu_sparse"]
        for name in ("cpu_convolution", "gpu_sparse_fortran_measurement", "gpu_sparse_device_measurement",
                     "gpu_convolution", "gpu_open_full_fortran_measurement",
                     "gpu_open_full_device_measurement"):
            is_open = name.startswith("gpu_open_full")
            comparison_reference = measured["cpu_open_full"] if is_open else reference
            result = regression.compare_values(name, comparison_reference, measured[name], tolerance, 1e-12)
            print(f"PASS {name} vs {'CPU open full' if is_open else 'CPU sparse'}: n={result.count}, max_abs={result.max_abs:.3e}, "
                  f"max_rel={result.max_rel:.3e} (tol={tolerance:.1e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
