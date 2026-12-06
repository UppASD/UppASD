#!/usr/bin/env python3
"""Check CPU macrocell dipole trajectories against direct dipoles."""
from __future__ import annotations

import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from run_cpu_fftw_layout import moments


HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "wp5_e2e"


def rows(path: Path) -> list[list[float]]:
    result = []
    for line in path.read_text().splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            result.append([float(x.replace("D", "E").replace("d", "e")) for x in line.split()])
    return result


def run(binary: Path, parent: Path, name: str, mode: int, nstep: int, dt: float) -> Path:
    case = parent / name
    shutil.copytree(FIXTURE, case)
    simid = name[:8]
    input_path = case / "inpsd.dat"
    text = input_path.read_text()
    updates = {
        "simid": simid, "ncell": "2 2 1", "BC": "0 0 0", "alat": "1.0d-10",
        "do_dip": str(mode), "do_gpu": "N", "do_gpu_measurements": "N",
        "do_gpu_correlations": "N", "do_gpu_convolution": "N", "gpu_dipole_mode": "OFF",
        "do_macro_cells": "Y", "block_size_x": "1", "block_size_y": "1", "block_size_z": "1",
        "Initmag": "4", "restartfile": "./startmom", "Nstep": str(nstep),
        "Mensemble": "1", "temp": "0.0", "damping": "0.0", "timestep": f"{dt:.17g}",
        "do_prn_beff": "Y", "beff_step": "1", "beff_buff": "1",
        "plotenergy": "1", "ene_step": "1", "ene_buff": "1", "do_tottraj": "Y",
        "tottraj_step": "1", "do_avrg": "N",
    }
    for key, value in updates.items():
        lines = text.splitlines()
        found = False
        for i, line in enumerate(lines):
            if line.split() and line.split()[0].lower() == key.lower():
                lines[i] = f"{key} {value}"
                found = True
                break
        if not found:
            lines.append(f"{key} {value}")
        text = "\n".join(lines) + "\n"
    input_path.write_text(text)
    (case / "startmom").write_text(moments(4, 481516))
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    proc = subprocess.run([str(binary)], cwd=case, env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (case / "run.log").write_text(proc.stdout)
    if proc.returncode:
        raise RuntimeError(f"{name} exited {proc.returncode}; see {case / 'run.log'}")
    return case


def trajectories(case: Path, simid: str) -> list[list[float]]:
    result: dict[int, list[float]] = {}
    for row in rows(case / f"moment.{simid}.out"):
        step, _ensemble, atom = map(int, row[:3])
        result.setdefault(step, []).extend(row[4:7])
    return [result[step] for step in sorted(result)]


def state_error(first: list[float], second: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(first, second)))


def main() -> int:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    binary = parser.parse_args().binary.resolve()
    with tempfile.TemporaryDirectory(prefix="uppasd-cpu-macro-trajectory-") as temporary:
        root = Path(temporary)
        direct = run(binary, root, "direct", 1, 16, 1.0e-13)
        macro = run(binary, root, "macro", 2, 16, 1.0e-13)
        direct_traj = trajectories(direct, "direct")
        macro_traj = trajectories(macro, "macro")
        if len(direct_traj) != len(macro_traj):
            raise AssertionError("direct and macrocell trajectories have different sample counts")
        parity = max(state_error(a, b) for a, b in zip(direct_traj, macro_traj))
        if parity > 2.0e-8:
            raise AssertionError(f"do_dip=1/2 trajectory mismatch: {parity:.3e}")

        coarse = macro_traj[-1]
        half = trajectories(run(binary, root, "half", 2, 32, 0.5e-13), "half")[-1]
        fine = trajectories(run(binary, root, "fine", 2, 64, 0.25e-13), "fine")[-1]
        error_coarse = state_error(coarse, fine)
        error_half = state_error(half, fine)
        ratio = error_coarse / max(error_half, 1.0e-30)
        # The moment writer rounds to eight significant digits, so the
        # measured ratio has a small floor from output quantisation.
        if not 3.0 <= ratio <= 6.0:
            raise AssertionError(f"expected second-order timestep convergence, got ratio {ratio:.3g}")

        energy_rows = rows(macro / "totenergy.macro.out")
        energies = [row[1] for row in energy_rows]
        drift = max(energies) - min(energies)
        scale = max(max(abs(value) for value in energies), 1.0e-30)
        if drift / scale > 1.0e-4:
            raise AssertionError(f"undamped macrocell energy drift is {drift / scale:.3e}")
        print(f"macro trajectory parity={parity:.3e}, timestep ratio={ratio:.3g}, energy drift={drift / scale:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
