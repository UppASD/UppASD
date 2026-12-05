#!/usr/bin/env python3
"""Ensure GPU SD initial and measurement phases use distinct thermal streams."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import run as regression


TRACE = re.compile(r"GPU_TEST_THERMAL_FIELD\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")

    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    case = {
        "name": "phase_thermal_rng",
        "fixture": "tests/bccFe_cuda",
        "steps": 1,
        "compare": [],
        "overrides": {
            "mode": "S", "temp": "300.0", "damping": "0.1", "ip_mode": "N",
            "do_avrg": "N", "do_cumu": "N", "do_sc": "N",
            "plotenergy": "0", "gpu_rng_seed": "24680",
        },
    }
    with tempfile.TemporaryDirectory(prefix="uppasd-phase-thermal-rng-") as temporary:
        root = Path(temporary)
        fields = []
        for label, disable_offset in (("phase-offset", False), ("same-seed-control", True)):
            directory = root / label
            regression.prepare_run(case, defaults, gpu=True, destination=directory)
            env = os.environ.copy()
            env.update({"OMP_NUM_THREADS": "1", "UPPASD_GPU_TEST_TRACE_THERMAL_FIELD": "1"})
            if disable_offset:
                env["UPPASD_GPU_TEST_DISABLE_PHASE_SEED_OFFSET"] = "1"
            completed = subprocess.run([str(binary)], cwd=directory, env=env, text=True,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
            (directory / "run.log").write_text(completed.stdout)
            if completed.returncode:
                raise RuntimeError(f"GPU phase RNG case {label} failed ({completed.returncode}):\n{completed.stdout}")
            current = [tuple(float(value) for value in match) for match in TRACE.findall(completed.stdout)]
            if len(current) != 1:
                raise AssertionError(f"{label}: expected one measurement thermal field, found {current}")
            fields.append(current[0])
        if fields[0] == fields[1]:
            raise AssertionError(f"measurement phase ignores its seed offset: {fields}")
        print(f"PASS measurement thermal field changes with the phase seed offset: offset={fields[0]}, zero={fields[1]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
