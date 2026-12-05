#!/usr/bin/env python3
"""Ensure the parsed CPU do_ewald flag is refused instead of ignored."""
from __future__ import annotations

import argparse
from pathlib import Path
import tempfile

import run_wp5_e2e as wp5


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix="uppasd-cpu-ewald-refusal-") as temporary:
        _, log = wp5.launch(
            binary, Path(temporary), "cpu_ewald",
            {"simid": "cpuewald", "do_gpu": "N", "do_dip": "0", "do_ewald": "Y",
             "gpu_dipole_mode": "OFF", "Nstep": "1"},
            expect_success=False)
        if "CPU do_ewald is unsupported" not in log:
            raise AssertionError(f"do_ewald was not refused with a clear CPU diagnostic:\n{log}")
    print("PASS CPU do_ewald=Y is rejected explicitly")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
