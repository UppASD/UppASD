#!/usr/bin/env python3
"""Require every CPU Hamiltonian do_* input to be classified for GPU runs."""
from __future__ import annotations

from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
INPUT_TYPE = ROOT / "source/Input/inputdatatype.f90"
GPU_PREFLIGHT = ROOT / "source/chelper.f90"

# These are the only CPU do_* flags currently evaluated by GPU Hamiltonian
# kernels. Every other do_* flag must appear in the runtime refusal table.
GPU_SUPPORTED = {"do_jtensor", "do_anisotropy", "do_dm"}
GPU_REFUSED = {
    "do_sa", "do_chir", "do_fourx", "do_pd", "do_biqdm", "do_bq",
    "do_ring", "do_dip", "do_ewald",
}


def main() -> int:
    source = INPUT_TYPE.read_text()
    match = re.search(r"type\s+ham_inp_t(.*?)end\s+type\s+ham_inp_t", source, re.I | re.S)
    if not match:
        raise AssertionError("could not find ham_inp_t in inputdatatype.f90")
    cpu_flags = {
        name.lower()
        for name in re.findall(
            r"^\s*(?:integer|logical|character\s*\([^)]*\))\s*::\s*(do_\w+)",
            match.group(1), re.I | re.M,
        )
    }
    classified = GPU_SUPPORTED | GPU_REFUSED
    missing = cpu_flags - classified
    stale = classified - cpu_flags
    if missing or stale:
        raise AssertionError(f"GPU do_* classification drift: unclassified={sorted(missing)}, stale={sorted(stale)}")

    preflight = GPU_PREFLIGHT.read_text().lower()
    missing_runtime = GPU_REFUSED - {name.lower() for name in re.findall(r"ham_inp%(do_\w+)", preflight)}
    if missing_runtime:
        raise AssertionError(f"runtime refusal preflight does not inspect: {sorted(missing_runtime)}")
    print(f"PASS GPU Hamiltonian do_* audit: {len(cpu_flags)} CPU flags classified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
