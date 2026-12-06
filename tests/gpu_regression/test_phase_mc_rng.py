#!/usr/bin/env python3
"""Ensure GPU MC initial and measurement phases use distinct random streams."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

import run as regression


TRACE = re.compile(r"GPU_TEST_MC_RNG_SEED\s+(\d+)\s+(\d+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")

    defaults, _ = regression.load_cases(regression.DEFAULT_CASES)
    case = {
        "name": "phase_mc_rng",
        "fixture": "tests/bccFe_cuda",
        "steps": 1,
        "compare": [],
        "overrides": {
            "mode": "M", "ip_mode": "M", "temp": "300.0",
            "do_avrg": "N", "do_cumu": "N", "do_sc": "N",
            "plotenergy": "0", "gpu_rng_seed": "24680",
        },
    }
    with tempfile.TemporaryDirectory(prefix="uppasd-phase-mc-rng-") as temporary:
        root = Path(temporary)
        for algorithm, gpu_mc_bf in (("strict", "N"), ("bruteforce", "Y")):
            seeds = []
            for label, disable_offset in (("phase-offset", False), ("same-seed-control", True)):
                run_case = {**case, "overrides": {**case["overrides"], "gpu_mc_bf": gpu_mc_bf}}
                directory = root / f"{algorithm}-{label}"
                regression.prepare_run(run_case, defaults, gpu=True, destination=directory)
                input_path = directory / regression.INPUT_NAME
                input_text = input_path.read_text()
                input_text = re.sub(r"(?im)^\s*ip_nphase\s+\d+\s*\n[^\n]*\n", "", input_text)
                input_text = re.sub(r"(?im)^(\s*ip_mcanneal\s+)\d+\s*$",
                                    r"\g<1>1", input_text)
                input_text = re.sub(r"(?m)^(\s*\d+\s+)500\.0\s*$", r"1 300.0", input_text, count=1)
                input_path.write_text(input_text)
                env = os.environ.copy()
                env.update({"OMP_NUM_THREADS": "1", "UPPASD_GPU_TEST_TRACE_MC_SEED": "1"})
                if disable_offset:
                    env["UPPASD_GPU_TEST_DISABLE_PHASE_SEED_OFFSET"] = "1"
                completed = subprocess.run([str(binary)], cwd=directory, env=env, text=True,
                                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
                (directory / "run.log").write_text(completed.stdout)
                if completed.returncode:
                    raise RuntimeError(f"GPU {algorithm} MC phase RNG case {label} failed ({completed.returncode}):\n{completed.stdout}")
                current = [(int(seed), int(offset)) for seed, offset in TRACE.findall(completed.stdout)]
                if len(current) != 2:
                    raise AssertionError(f"{algorithm}/{label}: expected initial and measurement seeds, found {current}")
                expected_offsets = [0, 0] if disable_offset else [0, 0x9E3779B97F4A7C15]
                if [offset for _, offset in current] != expected_offsets:
                    raise AssertionError(f"{algorithm}/{label}: unexpected phase offsets: {current}")
                seeds.append(current)

            if seeds[0][0][0] != seeds[1][0][0]:
                raise AssertionError(f"{algorithm}: fixed-seed initial phase changed between controls: {seeds}")
            if seeds[0][1][0] == seeds[1][1][0]:
                raise AssertionError(f"{algorithm}: measurement phase ignores its seed offset: {seeds}")
            if seeds[1][0][0] != seeds[1][1][0]:
                raise AssertionError(f"{algorithm}: same-seed control should reproduce the old phase stream: {seeds}")
            print(f"PASS {algorithm} MC measurement stream differs from initial with phase salt: {seeds[0]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
