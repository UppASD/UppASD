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
    # Rows are iteration, ensemble, atom, |m|, Bx, By, Bz.
    selected = [value for row in rows if int(row[0]) == 0 for value in row[4:7]]
    if not selected:
        raise AssertionError(f"{directory.name}: field output contains no iteration-zero rows")
    return selected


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
    configurations = (("cpu_sparse", False, "N"), ("gpu_sparse", True, "N"),
                      ("gpu_convolution", True, "Y"))
    with tempfile.TemporaryDirectory(prefix="uppasd-dmi-field-parity-") as temporary:
        root = Path(temporary)
        measured: dict[str, list[float]] = {}
        for name, gpu, convolution in configurations:
            case = dict(base)
            case["overrides"] = {**base["overrides"], "do_gpu_convolution": convolution}
            if gpu:
                case["gpu_overrides"] = {"do_gpu_measurements": "N", "do_avrg": "N"}
            directory = root / name
            regression.prepare_run(case, defaults, gpu=gpu, destination=directory)
            regression.run(binary, directory)
            measured[name] = fields(directory)

        reference = measured["cpu_sparse"]
        for name in ("gpu_sparse", "gpu_convolution"):
            result = regression.compare_values(name, reference, measured[name], tolerance, 1e-12)
            print(f"PASS {name} vs CPU sparse: n={result.count}, max_abs={result.max_abs:.3e}, "
                  f"max_rel={result.max_rel:.3e} (tol={tolerance:.1e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
