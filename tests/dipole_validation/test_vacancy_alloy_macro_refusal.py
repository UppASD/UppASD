#!/usr/bin/env python3
"""Ensure partial-occupancy alloys are refused by every macrocell dipole path."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


FIXTURE = Path(__file__).resolve().parents[2] / "examples" / "Mappings" / "RandomAlloy"
VACANCY_POSITIONS = """\
1 1 1 0.50 0.000000 0.000000 0.000000
1 1 2 0.25 0.000000 0.000000 0.000000
2 1 1 0.50 0.500000 0.500000 0.500000
2 1 2 0.50 0.500000 0.500000 0.500000
"""


def set_record(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"(?mi)^(\s*{re.escape(key)})(?:\s+.*)?$")
    updated, count = pattern.subn(f"{key} {value}", text, count=1)
    return updated if count else text.rstrip() + f"\n{key} {value}\n"


def run_case(binary: Path, parent: Path, name: str, updates: dict[str, str]) -> str:
    case = parent / name
    shutil.copytree(FIXTURE, case)
    text = (case / "inpsd.dat").read_text()
    common = {
        "simid": f"vac{name[:4]}", "ncell": "2 2 2", "BC": "0 0 0",
        "do_prnstruct": "0", "Nstep": "1", "Mensemble": "1", "temp": "0.0",
        "damping": "0.0", "mode": "S", "Initmag": "1", "do_avrg": "N",
        "do_tottraj": "N", "plotenergy": "0", "tseed": "352645",
        "do_ralloy": "1", "maptype": "2", "gpu_dipole_tol": "1.0d-10",
        "gpu_dipole_mode": "OFF", "do_gpu": "N", "do_gpu_llg": "Y",
        "do_gpu_measurements": "N", "do_gpu_correlations": "N", "do_gpu_convolution": "N",
    }
    for key, value in {**common, **updates}.items():
        text = set_record(text, key, value)
    (case / "inpsd.dat").write_text(text)
    (case / "posfile").write_text(VACANCY_POSITIONS)
    result = subprocess.run([str(binary)], cwd=case, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, env={**os.environ,
                            "OMP_NUM_THREADS": "1"}, timeout=30)
    if result.returncode == 0:
        raise AssertionError(f"{name}: expected incomplete-lattice macrocell refusal, run succeeded")
    expected = "fully occupied regular lattice (Natom must equal NA*N1*N2*N3)"
    if expected not in result.stdout:
        raise AssertionError(f"{name}: missing refusal reason; return={result.returncode}\n{result.stdout}")
    return result.stdout


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix="uppasd-vacancy-macro-refusal-") as temporary:
        parent = Path(temporary)
        for name, updates in (
            ("legacy_macro", {"do_macro_cells": "Y"}),
            ("cpu_dipole2", {"do_dip": "2", "do_macro_cells": "N"}),
            ("gpu_open_fft", {"do_gpu": "Y", "gpu_dipole_mode": "OPEN_FFT"}),
        ):
            run_case(binary, parent, name, updates)
            print(f"PASS vacancy alloy refused for {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
