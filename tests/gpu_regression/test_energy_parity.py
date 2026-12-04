#!/usr/bin/env python3
"""Run energy-column CPU/GPU parity cases when an accelerator is present."""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys


def visible_device() -> bool:
    for tool, args in (("nvidia-smi", ["-L"]), ("rocminfo", [])):
        executable = shutil.which(tool)
        if executable:
            result = subprocess.run([executable, *args], capture_output=True, timeout=10, text=True)
            if result.returncode == 0:
                if tool == "nvidia-smi" and any(line.startswith("GPU ") for line in result.stdout.splitlines()):
                    return True
                if tool == "rocminfo" and re.search(r"\bName:\s*gfx[0-9a-f]+", result.stdout, re.IGNORECASE):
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
                             "--case", "single_spin_mc_uniaxial_k2",
                             "--case", "sc_dm_uniaxial",
                             "--case", "sc_dm_uniaxial_damping1",
                             "--case", "sc_dm_uniaxial_convolution",
                             "--case", "sc_cubic_k2_multiaxis_convolution",
                             "--case", "sc_exchange_only_convolution",
                             "--case", "sc_dm_only_convolution",
                             "--case", "bcc_mc_convolution",
                             "--case", "bcc_aniso_convolution_gpu_measurements",
                             "--case", "scalar_ip_schedule"], check=False)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
