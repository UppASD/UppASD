#!/usr/bin/env python3
"""Check CPU/GPU static S(q) sampling cadence for C and combined Y modes."""
from __future__ import annotations

import os
from pathlib import Path
import tempfile

import run as regression


MOMENTS = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8]]


def read_sq(directory: Path) -> list[float]:
    paths = sorted(directory.glob("sq.*.out"))
    if len(paths) != 1:
        raise AssertionError(f"{directory.name}: expected one static S(q) output, found {paths}")
    return regression.numeric_rows(paths[0])


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")

    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    tolerance = 2e-7 if os.environ.get("UPPASD_PRECISION", "DOUBLE").upper() == "SINGLE" else 2e-8
    with tempfile.TemporaryDirectory(prefix="uppasd-static-sq-parity-") as temporary:
        root = Path(temporary)
        for mode in ("C", "Y"):
            measured: dict[str, list[float]] = {}
            base = {
                "name": f"static_sq_{mode}", "fixture": "tests/SCsurf", "steps": 12,
                "restart_moments": MOMENTS, "restart_repeat": 8,
                "gpu_overrides": {"do_gpu_correlations": "Y", "do_gpu_measurements": "N"},
                "overrides": {
                    "ncell": "4 4 2", "BC": "P P P", "do_sc": mode,
                    "sc_sep": "3", "sc_step": "2", "skyno": "N", "temp": "0.0",
                    "damping": "0.0", "timestep": "0.0", "plotenergy": "0", "do_prn_beff": "N",
                },
            }
            for label, gpu in (("cpu", False), ("gpu", True)):
                case_dir = root / f"{mode}-{label}"
                regression.prepare_run(base, defaults, gpu=gpu, destination=case_dir)
                env = os.environ.copy()
                env["OMP_NUM_THREADS"] = "1"
                if gpu:
                    env["UPPASD_GPU_TEST_TRACE_STATIC_SQ"] = "1"
                import subprocess
                import re
                completed = subprocess.run([str(binary)], cwd=case_dir, env=env, text=True,
                                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                (case_dir / "run.log").write_text(completed.stdout)
                if completed.returncode:
                    raise RuntimeError(f"{case_dir.name} failed ({completed.returncode}):\n{completed.stdout}")
                if gpu:
                    steps = [int(value) for value in re.findall(r"GPU_TEST_STATIC_SQ_STEP\s+(\d+)", completed.stdout)]
                    # Steps 1..Nstep with (step-1) % sc_sep == 0, as on the CPU (no step Nstep+1)
                    if steps != [1, 4, 7, 10]:
                        raise AssertionError(f"GPU static sampling cadence for mode={mode}: {steps}")
                measured[label] = read_sq(case_dir)
            result = regression.compare_values(f"S(q) mode={mode}", measured["cpu"],
                                              measured["gpu"], tolerance, 1e-12)
            print(f"PASS CPU/GPU static S(q) mode={mode}: {result.count} values, "
                  f"max_abs={result.max_abs:.3e}, max_rel={result.max_rel:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
