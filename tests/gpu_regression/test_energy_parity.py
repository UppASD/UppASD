#!/usr/bin/env python3
"""Run energy-column CPU/GPU parity cases when an accelerator is present."""
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys


def visible_device() -> bool:
    for tool, args in (("nvidia-smi", ["-L"]), ("rocminfo", [])):
        executable = shutil.which(tool)
        if executable and subprocess.run([executable, *args], stdout=subprocess.DEVNULL,
                                        stderr=subprocess.DEVNULL, timeout=10).returncode == 0:
            return True
    return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77
    runner = Path(__file__).with_name("run.py")
    result = subprocess.run([sys.executable, str(runner), "--binary", str(binary),
                             "--case", "single_spin_zeeman_energy",
                             "--case", "sc_dm_uniaxial"], check=False)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
