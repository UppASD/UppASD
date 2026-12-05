#!/usr/bin/env python3
"""Check that GPU runs reject legacy dipoles when GPU dipoles are disabled."""
from __future__ import annotations

import argparse
from pathlib import Path
import tempfile

import run_wp5_e2e as wp5


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix="uppasd-gpu-legacy-dipole-rejection-") as temporary:
        wp5.check_rejection(
            binary, Path(temporary), "reject_legacy_dipoles",
            {"do_gpu": "Y", "do_dip": "1", "gpu_dipole_mode": "OFF"},
            "GPU runs with do_dip>0 require gpu_dipole_mode EWALD3D_FFT or OPEN_FFT")
    print("PASS GPU legacy do_dip request rejected before simulation setup")
    return 0


if __name__ == "__main__":
    main()
