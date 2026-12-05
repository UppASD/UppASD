#!/usr/bin/env python3
"""Compare deterministic CPU and GPU dynamic spin-correlation output."""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import os

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run as runner


def visible_device() -> bool:
    executable = shutil.which("nvidia-smi")
    if executable:
        result = subprocess.run([executable, "-L"], capture_output=True, text=True, timeout=10)
        return result.returncode == 0 and "GPU " in result.stdout
    executable = shutil.which("rocminfo")
    if executable:
        result = subprocess.run([executable], capture_output=True, text=True, timeout=10)
        return result.returncode == 0 and re.search(r"\bName:\s*gfx", result.stdout, re.I) is not None
    return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    base_case = {
        "name": "autocorrelation-parity",
        "fixture": "tests/HeisChain",
        "steps": 100,
        "overrides": {
            "do_sc": "Q", "sc_nstep": "8", "sc_sep": "1",
            "do_tottraj": "N", "do_avrg": "N", "do_ams": "N", "plotenergy": "0",
            "tseed": "1731", "damping": "0.0", "temp": "0.0",
        },
        "cpu_overrides": {"do_gpu_correlations": "N"},
        "gpu_overrides": {"do_gpu_correlations": "Y"},
    }
    defaults: dict = {}
    with tempfile.TemporaryDirectory(prefix="uppasd-autocorr-parity-") as temporary:
        root = Path(temporary)
        for sc_step in (1, 2):
            case = {**base_case,
                    "name": f"autocorrelation-parity-step-{sc_step}",
                    "overrides": {**base_case["overrides"], "sc_step": str(sc_step)}}
            directories = {"cpu": root / f"cpu-{sc_step}", "gpu": root / f"gpu-{sc_step}"}
            for backend, directory in directories.items():
                runner.prepare_run(case, defaults, backend == "gpu", directory)
                input_path = directory / "inpsd.dat"
                input_text = input_path.read_text().replace("20000 0.1 1d-16 4.0", "0 0.0 1d-16 4.0")
                input_path.write_text(input_text)
                runner.run(args.binary.resolve(), directory)

            # With one character label and simid HeisWire, dynamic structure factor
            # output is sqw.HeisWire.out. The shared input fixes the spin-wait table.
            outputs = {name: directory / "sqw.HeisWire.out" for name, directory in directories.items()}
            for name, path in outputs.items():
                if not path.is_file():
                    generated = sorted(item.name for item in directories[name].iterdir())
                    log = (directories[name] / "run.log").read_text()
                    raise AssertionError(f"sc_step={sc_step} {name} correlation did not write {path.name}; files={generated}; log tail={log[-1200:]}")
            cpu = runner.numeric_table(outputs["cpu"])
            gpu = runner.numeric_table(outputs["gpu"])
            if not cpu or len(cpu) != len(gpu):
                raise AssertionError(f"sc_step={sc_step}: CPU/GPU correlation row counts differ: {len(cpu)} vs {len(gpu)}")
            max_abs = 0.0
            max_rel = 0.0
            for row_index, (left, right) in enumerate(zip(cpu, gpu)):
                if len(left) != len(right):
                    raise AssertionError(f"sc_step={sc_step} row {row_index}: CPU/GPU column counts differ")
                for column, (a, b) in enumerate(zip(left, right)):
                    error = abs(a - b)
                    max_abs = max(max_abs, error)
                    max_rel = max(max_rel, error / max(abs(a), abs(b), 1.0e-14))
                    abs_tolerance, rel_tolerance = ((1.0e-8, 1.0e-5)
                                                    if os.environ.get("UPPASD_PRECISION", "DOUBLE").upper() == "SINGLE"
                                                    else (1.0e-10, 1.0e-8))
                    if error > abs_tolerance + rel_tolerance * max(abs(a), abs(b)):
                        raise AssertionError(
                            f"sc_step={sc_step} row {row_index}, column {column}: CPU {a:.16g}, GPU {b:.16g}, error {error:.3g}"
                        )
            print(f"PASS CPU/GPU autocorrelation sc_step={sc_step}: {len(cpu)} rows, max abs={max_abs:.2e}, max rel={max_rel:.2e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
