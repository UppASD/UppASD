#!/usr/bin/env python3
"""CPU/GPU parity of projected S(q,w) and the |Q|-shell (powder) outputs.

Cases
-----
proj_sqw   two-sublattice bcc, do_sc Y and do_sc_proj Y, sc_nstep spanning
           more than one 64-slice GPU chunk plus a partial chunk. Compares the
           per-q S(q), S(q,w), their projections and all powder files.
many_q     qpoints R with more than 65535 q-vectors, exercising the q-batched
           kernel launches (grid y/z limit). Compares S(q) and powder S(|Q|,w).
features   sc_qhalf, sc_filter (anti-aliasing), sc_print_emax (restricted DFT),
           sc_powder_nmax (shell subsampling) and sc_static_total, with projections.
ensembles  two ensembles with sc_ensemble I (per-ensemble series) and
           sc_transform F (host FFT of the streamed S(q,t)).
metatype3  user-defined projection groups (metatype 3, metatypefile).

The CPU reference can be exercised on its own with --cpu-only (no GPU needed),
which checks that the reference runs and produces every compared file.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run as runner

SKIP = 77

# Tilted, non-collinear start so that T=0 precession gives a non-trivial S(q,w)
MOMENTS = [[0.3, 0.1, 0.95], [-0.2, 0.25, 0.9]]

CASES = {
    "proj_sqw": {
        "atoms": 54,
        "overrides": {"ncell": "3 3 3", "Nstep": "200", "sc_step": "2", "sc_nstep": "100",
                      "do_sc": "Y", "sc_sep": "10", "do_sc_proj": "Y", "qpoints": "C",
                      "do_sc_powder": "Y"},
        "files": ["sq.*.out", "sqw.*.out", "sq_proj.*.out", "sqw_proj.*.out",
                  "sq_powder.*.out", "sqw_powder.*.out",
                  "sq_proj_powder.*.out", "sqw_proj_powder.*.out"],
    },
    "many_q": {
        "atoms": 16,
        "overrides": {"ncell": "2 2 2", "Nstep": "20", "sc_step": "1", "sc_nstep": "10",
                      "do_sc": "Y", "sc_sep": "5", "do_sc_proj": "N", "qpoints": "R",
                      "sc_qmax": "28.0", "do_sc_powder": "O", "sc_powder_dq": "0.5"},
        "files": ["sq.*.out", "sq_powder.*.out", "sqw_powder.*.out"],
        "min_nq": 65536,
    },
    "features": {
        "atoms": 54,
        "overrides": {"ncell": "3 3 3", "Nstep": "400", "sc_step": "4", "sc_nstep": "90",
                      "do_sc": "Y", "sc_sep": "10", "do_sc_proj": "Y", "qpoints": "R",
                      "sc_qmax": "3.0", "sc_qhalf": "Y", "sc_filter": "3", "sc_print_emax": "800",
                      "sc_powder_nmax": "40", "sc_static_total": "Y", "do_sc_powder": "Y"},
        "files": ["sq.*.out", "sqw.*.out", "sq_powder.*.out", "sqw_powder.*.out",
                  "sqw_proj_powder.*.out", "sq_total.*.out", "sq_total_powder.*.out"],
    },
    "ensembles": {
        "atoms": 54,
        "restart": False,   # two ensembles start from the (tilted) momfile
        "overrides": {"ncell": "3 3 3", "Nstep": "200", "sc_step": "2", "sc_nstep": "100",
                      "Mensemble": "2", "Initmag": "3", "do_sc": "Q", "do_sc_proj": "Q",
                      "qpoints": "C", "sc_ensemble": "I", "sc_transform": "F", "do_sc_powder": "Y"},
        "file_overrides": {"momfile": "1 1 2.2 0.3 0.1 0.95\n2 1 1.5 -0.2 0.25 0.9\n"},
        "files": ["sqw.*.out", "sqw_proj.*.out", "sqw_powder.*.out", "sqw_proj_powder.*.out"],
    },
    "metatype3": {
        "atoms": 54,
        "overrides": {"ncell": "3 3 3", "Nstep": "200", "sc_step": "2", "sc_nstep": "100",
                      "do_sc": "Y", "sc_sep": "10", "do_sc_proj": "Y", "qpoints": "C",
                      "metatype": "3", "metatypefile": "./metatypefile", "do_sc_powder": "Y"},
        "file_overrides": {"metatypefile": "# isite imeta (sites swapped)\n1 2\n2 1\n"},
        "files": ["sq_proj.*.out", "sqw_proj.*.out", "sqw_proj_powder.*.out"],
    },
}


def visible_device() -> bool:
    for command in (("nvidia-smi", "-L"), ("rocminfo",)):
        executable = shutil.which(command[0])
        if not executable:
            continue
        result = subprocess.run([executable, *command[1:]], capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and (
                (command[0] == "nvidia-smi" and "GPU " in result.stdout) or
                (command[0] == "rocminfo" and "gfx" in result.stdout.lower())):
            return True
    return False


def prepare(name: str, spec: dict, gpu: bool, destination: Path) -> None:
    repeat = spec["atoms"] // len(MOMENTS)
    case = {
        "name": name, "fixture": "tests/sqw_powder",
        "steps": int(spec["overrides"]["Nstep"]),
        "file_overrides": spec.get("file_overrides", {}),
        "overrides": {"damping": "0.0", "timestep": "1.0e-16", "plotenergy": "0",
                      "do_avrg": "N", **spec["overrides"]},
        "gpu_overrides": {"do_gpu_correlations": "Y", "do_gpu_measurements": "N"},
    }
    if spec.get("restart", True):
        case.update({"restart_moments": MOMENTS, "restart_repeat": repeat})
    runner.prepare_run(case, {}, gpu, destination)


def execute(binary: Path, directory: Path) -> None:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "1")
    completed = subprocess.run([str(binary)], cwd=directory, env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (directory / "run.log").write_text(completed.stdout)
    if completed.returncode:
        raise RuntimeError(f"{directory.name} failed ({completed.returncode}); see {directory / 'run.log'}")


def outputs(directory: Path, pattern: str) -> list[Path]:
    files = sorted(directory.glob(pattern))
    if not files:
        raise AssertionError(f"{directory.name}: no output matching {pattern}")
    return files


def compare_tables(label: str, cpu_file: Path, gpu_file: Path, rtol: float, floor: float) -> str:
    """Element-wise comparison with an absolute floor scaled per column, so that
    near-zero intensities are judged relative to the column's magnitude."""
    left, right = runner.numeric_table(cpu_file), runner.numeric_table(gpu_file)
    if not left or len(left) != len(right):
        raise AssertionError(f"{label}: row count CPU={len(left)} GPU={len(right)}")
    ncol = len(left[0])
    scale = [max(abs(row[c]) for row in left) for c in range(ncol)]
    max_rel = 0.0
    for r, (a, b) in enumerate(zip(left, right)):
        if len(a) != len(b):
            raise AssertionError(f"{label} row {r}: column count differs")
        for c, (x, y) in enumerate(zip(a, b)):
            err = abs(x - y)
            if err > rtol * abs(x) + floor * scale[c]:
                raise AssertionError(f"{label} row {r} col {c}: CPU={x:.10e} GPU={y:.10e}")
            if scale[c] > 0.0:
                max_rel = max(max_rel, err / scale[c])
    return f"{len(left)} rows, max error/column-scale={max_rel:.2e}"


def check_nq(directory: Path, minimum: int) -> None:
    rows = runner.numeric_table(directory / "qpoints.out")
    if len(rows) < minimum:
        raise AssertionError(f"{directory.name}: {len(rows)} q-vectors, expected at least {minimum}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--cpu-only", action="store_true",
                        help="only run the CPU reference (checks the harness without a GPU)")
    parser.add_argument("--case", action="append", choices=sorted(CASES))
    parser.add_argument("--keep", action="store_true")
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    if not args.cpu_only and not visible_device():
        print("SKIP: no visible GPU")
        return SKIP

    precision = os.environ.get("UPPASD_PRECISION", "DOUBLE").upper()
    # Output files carry 8-9 significant digits; S(q,w) is a sum of many terms.
    rtol, floor = (5e-4, 1e-5) if precision == "SINGLE" else (2e-6, 1e-9)
    root = Path(tempfile.mkdtemp(prefix="uppasd-proj-sqw-parity-"))
    try:
        for name in args.case or sorted(CASES):
            spec = CASES[name]
            cpu_dir, gpu_dir = root / f"{name}-cpu", root / f"{name}-gpu"
            prepare(name, spec, False, cpu_dir)
            execute(binary, cpu_dir)
            if "min_nq" in spec:
                check_nq(cpu_dir, spec["min_nq"])
            if args.cpu_only:
                for pattern in spec["files"]:
                    files = outputs(cpu_dir, pattern)
                    print(f"CPU {name}: {len(files)} file(s) {pattern}")
                continue
            prepare(name, spec, True, gpu_dir)
            execute(binary, gpu_dir)
            for pattern in spec["files"]:
                for cpu_file in outputs(cpu_dir, pattern):
                    gpu_file = gpu_dir / cpu_file.name
                    if not gpu_file.exists():
                        raise AssertionError(f"{name}: GPU run did not write {cpu_file.name}")
                    summary = compare_tables(f"{name}:{cpu_file.name}", cpu_file, gpu_file, rtol, floor)
                    print(f"PASS {name}:{cpu_file.name}: {summary}")
    finally:
        if args.keep:
            print(f"kept {root}")
        else:
            shutil.rmtree(root, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
