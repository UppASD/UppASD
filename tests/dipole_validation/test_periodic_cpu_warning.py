#!/usr/bin/env python3
"""Check CPU finite-sample dipole policy for periodic BCs."""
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
            binary, parent, "periodic",
            {**shared, "simid": "dpwppp", "BC": "P P P"}, expect_success=False)
        if "CPU do_dip finite-sample sums reject periodic boundaries" not in periodic_log or \
                "gpu_dipole_mode EWALD3D_FFT" not in periodic_log:
            raise AssertionError("fully periodic CPU refusal did not suggest GPU Ewald")

        for name, boundaries in (("periodic_x", "P 0 0"), ("film", "P P 0")):
            _, partial_log = wp5.launch(
                binary, parent, name,
                {**shared, "simid": f"dpw{name[:3]}", "BC": boundaries})
            if "finite-sample sum ignores periodic directions" not in partial_log:
                raise AssertionError(f"CPU do_dip with BC={boundaries} did not warn")

        _, open_log = wp5.launch(
            binary, parent, "open", {**shared, "simid": "dpwarno", "BC": "0 0 0"})
        if "CPU do_dip finite-sample sums ignore periodic boundary conditions" in open_log:
            raise AssertionError("open-boundary CPU dipole setup emitted a periodic warning")
    print("PASS P P P is refused; P 0 0 and P P 0 warn; open boundaries are quiet")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
