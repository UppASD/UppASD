#!/usr/bin/env python3
"""Verify that SD convolution releases cannot be followed by sparse launches."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import run as regression


MESSAGE = "sparse exchange Hamiltonian launch requested without device neighbour data"


def visible_device() -> bool:
    nvidia = shutil.which("nvidia-smi")
    if nvidia:
        result = subprocess.run([nvidia, "-L"], capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and any(line.startswith("GPU ") for line in result.stdout.splitlines()):
            return True
    rocm = shutil.which("rocminfo")
    if rocm:
        result = subprocess.run([rocm], capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and re.search(r"\bName:\s*gfx[0-9a-f]+", result.stdout, re.I):
            return True
    return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    defaults, cases = regression.load_cases(regression.DEFAULT_CASES)
    case = dict(next(item for item in cases if item["name"] == "bcc_convolution"))
    case["steps"] = 1
    case["overrides"] = {**case.get("overrides", {}), "do_reduced": "Y"}
    with tempfile.TemporaryDirectory(prefix="uppasd-sparse-fallback-guard-") as temporary:
        workdir = Path(temporary) / "case"
        regression.prepare_run(case, defaults, gpu=True, destination=workdir)
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        env["UPPASD_GPU_TEST_FORCE_SPARSE_FALLBACK"] = "1"
        completed = subprocess.run([str(binary)], cwd=workdir, env=env, text=True,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=45)
        if completed.returncode == 0 or MESSAGE not in completed.stdout:
            raise AssertionError(
                f"expected sparse fallback guard error, exit={completed.returncode}; output:\n{completed.stdout}")
        print("PASS: forced sparse launch after convolution-only setup was rejected before kernel launch")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
