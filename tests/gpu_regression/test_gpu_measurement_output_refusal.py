#!/usr/bin/env python3
"""Ensure unsupported host field-derived outputs are refused for GPU measurements."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import run as regression


FLAGS = ("do_thermfield", "do_prn_binteff")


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

    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    with tempfile.TemporaryDirectory(prefix="uppasd-gpu-field-output-refusal-") as temporary:
        root = Path(temporary)
        for flag in FLAGS:
            for mode in ("N", "Y"):
                case = {
                    "name": f"gpu_{flag}_refusal_{mode}",
                    "fixture": "tests/SCsurf",
                    "steps": 1,
                    "overrides": {
                        "ncell": "4 4 2", "BC": "P P P", "do_reduced": "Y",
                        "do_gpu_convolution": "N", "do_prn_beff": "N", "do_avrg": "N",
                        flag: "Y",
                    },
                    "gpu_overrides": {"do_gpu_measurements": mode, "do_avrg": "N"},
                }
                directory = root / f"{flag}_{mode}"
                regression.prepare_run(case, defaults, gpu=True, destination=directory)
                completed = subprocess.run(
                    [str(binary)], cwd=directory, text=True, stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT, env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=45)
                expected = f"do not support {flag} output"
                if completed.returncode == 0 or expected not in completed.stdout:
                    raise AssertionError(
                        f"{flag} mode {mode}: expected startup refusal, exit={completed.returncode}; output:\n{completed.stdout}")
                print(f"PASS {flag} with do_gpu_measurements {mode}: refused at startup")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
