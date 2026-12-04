#!/usr/bin/env python3
"""Compare non-collinear DMI effective fields across CPU/GPU backends."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import tempfile

import run as regression


MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]


def fields(directory: Path) -> list[float]:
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
        if set(site_ids) == set(range(1, 33)):
            complete.append((key, block))
    if not complete:
        counts = {key: len(block) for key, block in blocks.items()}
        raise AssertionError(f"{directory.name}: no complete 32-site field block; counts={counts}")
    # GPU startup can emit a complete all-zero block before the first field
    # evaluation. Use the first complete, physically nonzero DMI sample.
    valid = [(key, block) for key, block in complete
             if any(value != 0.0 for row in block for value in row[3:6])]
    if not valid:
        raise AssertionError(f"{directory.name}: all complete DMI field blocks are zero")
    _, sample = min(valid, key=lambda item: item[0])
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
        ("cpu_sparse", False, "N", "P P P", "Y"),
        ("gpu_sparse", True, "N", "P P P", "Y"),
        ("gpu_convolution", True, "Y", "P P P", "Y"),
        ("cpu_open_reduced", False, "N", "0 0 0", "Y"),
        ("gpu_open_reduced", True, "N", "0 0 0", "Y"),
    )
    with tempfile.TemporaryDirectory(prefix="uppasd-dmi-field-parity-") as temporary:
        root = Path(temporary)
        measured: dict[str, list[float]] = {}
        for name, gpu, convolution, boundary, reduced in configurations:
            case = dict(base)
            case["overrides"] = {**base["overrides"], "BC": boundary,
                                  "do_reduced": reduced, "do_gpu_convolution": convolution}
            if gpu:
                # CpuRestMeasurement snapshots the device field together with
                # each queued sample. The Fortran-only measurement path has no
                # device-field snapshot and can print stale host beff data.
                case["gpu_overrides"] = {"do_gpu_measurements": "Y", "do_avrg": "N"}
            directory = root / name
            regression.prepare_run(case, defaults, gpu=gpu, destination=directory)
            regression.run(binary, directory)
            measured[name] = fields(directory)

        reference = measured["cpu_sparse"]
        for name in ("gpu_sparse", "gpu_convolution", "cpu_open_reduced", "gpu_open_reduced"):
            comparison_reference = measured["cpu_open_reduced"] if name.startswith(("cpu_open", "gpu_open")) else reference
            if name == "cpu_open_reduced":
                continue
            result = regression.compare_values(name, comparison_reference, measured[name], tolerance, 1e-12)
            print(f"PASS {name} vs CPU sparse: n={result.count}, max_abs={result.max_abs:.3e}, "
                  f"max_rel={result.max_rel:.3e} (tol={tolerance:.1e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
