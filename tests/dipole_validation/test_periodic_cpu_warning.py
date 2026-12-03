#!/usr/bin/env python3
"""Check the setup warning for finite-sample CPU dipoles with periodic BCs."""
from __future__ import annotations

import argparse
from pathlib import Path
import tempfile

import run_wp5_e2e as wp5


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix="uppasd-periodic-cpu-dipole-warning-") as temporary:
        parent = Path(temporary)
        shared = {
            "do_gpu": "N", "do_gpu_measurements": "N", "do_gpu_correlations": "N",
            "do_gpu_convolution": "N", "gpu_dipole_mode": "OFF", "do_dip": "1",
            "ncell": "2 1 1", "Nstep": "1", "Mensemble": "1",
        }
        _, periodic_log = wp5.launch(
            binary, parent, "periodic", {**shared, "simid": "dpwarnp", "BC": "P P P"})
        if "CPU do_dip finite-sample sums ignore periodic boundary conditions" not in periodic_log:
            raise AssertionError("periodic CPU dipole setup did not report the boundary warning")
        if "gpu_dipole_mode EWALD3D_FFT" not in periodic_log:
            raise AssertionError("periodic CPU dipole warning did not suggest GPU Ewald")

        _, open_log = wp5.launch(
            binary, parent, "open", {**shared, "simid": "dpwarno", "BC": "0 0 0"})
        if "CPU do_dip finite-sample sums ignore periodic boundary conditions" in open_log:
            raise AssertionError("open-boundary CPU dipole setup emitted a periodic warning")
    print("PASS periodic warning is emitted only for periodic CPU dipole runs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
