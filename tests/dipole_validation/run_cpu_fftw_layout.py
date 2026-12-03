#!/usr/bin/env python3
"""Compare CPU FFTW dipole fields and energies to the direct dipole path."""
from __future__ import annotations

import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "wp5_e2e"
CASES = (
    ((8, 4, 1), 1),
    ((6, 4, 2), 1),
    ((4, 4, 6), 1),
    ((4, 6, 4), 1),
    ((3, 2, 2), 2),
    ((2, 3, 4), 2),
)


def set_record(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"(?mi)^(\s*{re.escape(key)})(?:\s+.*)?$")
    updated, count = pattern.subn(f"{key} {value}", text, count=1)
    return updated if count else text.rstrip() + f"\n{key} {value}\n"


def moments(natom: int, seed: int) -> str:
    rng = random.Random(seed)
    rows = ["# restart data", "# file type R", "# mode S", f"# atoms {natom}",
            "# ensembles 1", "# columns", "# iter ens atom magnitude mx my mz"]
    for atom in range(1, natom + 1):
        vector = [rng.gauss(0.0, 1.0) for _ in range(3)]
        norm = math.sqrt(sum(component * component for component in vector))
        direction = [component / norm for component in vector]
        magnitude = rng.uniform(0.5, 2.5)
        rows.append("0 1 {} {:.17g} {:.17g} {:.17g} {:.17g}".format(
            atom, magnitude, *direction))
    return "\n".join(rows) + "\n"


def write_case(root: Path, binary: Path, shape: tuple[int, int, int], basis: int,
               mode: int, seed: int, *, gpu_mode: str = "OFF", do_gpu: str = "N",
               gpu_measurements: str = "N",
               macro_block: tuple[int, int, int] | None = None) -> tuple[list[tuple[float, float, float]], float]:
    name = "{}x{}x{}_b{}_d{}".format(*shape, basis, mode)
    case = root / name
    shutil.copytree(FIXTURE, case)
    simid = f"dip{seed:05d}"[:8]
    text = (case / "inpsd.dat").read_text()
    updates = {
        "simid": simid,
        "ncell": "{} {} {}".format(*shape),
        "BC": "0 0 0",
        "alat": "1.0d-9",
        "do_dip": str(mode),
        "do_gpu": do_gpu,
        "do_gpu_measurements": gpu_measurements,
        "do_gpu_correlations": "N",
        "do_gpu_convolution": "N",
        "gpu_dipole_mode": gpu_mode,
        "Initmag": "4",
        "restartfile": "./startmom",
        "do_mom_legacy": "N",
        "Nstep": "1",
        "Mensemble": "1",
        "temp": "0.0",
        "damping": "0.0",
        "do_prn_beff": "Y",
        "beff_step": "1",
        "beff_buff": "1",
        "plotenergy": "1",
        "ene_step": "1",
        "ene_buff": "1",
        "do_avrg": "N",
    }
    for key, value in updates.items():
        text = set_record(text, key, value)
    if macro_block:
        text = set_record(text, "do_macro_cells", "Y")
        text = set_record(text, "block_size_x", str(macro_block[0]))
        text = set_record(text, "block_size_y", str(macro_block[1]))
        text = set_record(text, "block_size_z", str(macro_block[2]))
    (case / "inpsd.dat").write_text(text)
    if basis == 1:
        position_rows = ["1 1 0.0 0.0 0.0"]
        exchange_rows = ["1 1 0.0 0.0 0.0 0.0"]
    else:
        position_rows = ["1 1 0.0 0.0 0.0", "2 1 0.5 0.5 0.5"]
        exchange_rows = ["1 1 0.0 0.0 0.0 0.0", "2 1 0.0 0.0 0.0 0.0"]
    (case / "posfile").write_text("\n".join(position_rows) + "\n")
    (case / "jfile").write_text("\n".join(exchange_rows) + "\n")
    natom = math.prod(shape) * basis
    (case / "startmom").write_text(moments(natom, seed))

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    result = subprocess.run([str(binary)], cwd=case, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (case / "run.log").write_text(result.stdout)
    if result.returncode:
        raise RuntimeError(f"{name}: UppASD exited {result.returncode}; see {case / 'run.log'}")

    field_path = case / f"befftot.{simid}.out"
    blocks: dict[tuple[int, int], dict[int, tuple[float, float, float]]] = {}
    for line in field_path.read_text().splitlines():
        values = line.split()
        if len(values) != 7 or values[0].startswith("#"):
            continue
        iteration, atom, ensemble = map(int, values[:3])
        blocks.setdefault((iteration, ensemble), {})[atom] = tuple(map(float, values[3:6]))
    complete = [fields for fields in blocks.values() if len(fields) == natom]
    if not complete:
        raise AssertionError(f"{name}: no complete field sample in {field_path}")
    fields = [complete[0][atom] for atom in range(1, natom + 1)]

    energy_path = case / f"totenergy.{simid}.out"
    columns: list[str] | None = None
    dip_energy = None
    for line in energy_path.read_text().splitlines():
        if line.lstrip().startswith("#"):
            header = line.lstrip()[1:].split()
            if "Dip" in header:
                columns = header
        elif line.strip() and columns is not None:
            values = line.replace("D", "E").replace("d", "e").split()
            if len(values) == len(columns):
                dip_energy = float(values[columns.index("Dip")])
                break
    if dip_energy is None:
        raise AssertionError(f"{name}: no Dip energy value in {energy_path}")
    return fields, dip_energy


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")

    with tempfile.TemporaryDirectory(prefix="uppasd-cpu-fftw-layout-") as temporary:
        root = Path(temporary)
        for case_index, (shape, basis) in enumerate(CASES):
            direct_fields, direct_energy = write_case(root, binary, shape, basis, 1, 1200 + case_index)
            fft_fields, fft_energy = write_case(root, binary, shape, basis, 3, 1200 + case_index)
            field_scale = max(abs(value) for vector in direct_fields for value in vector)
            field_error = max(abs(a - b) for va, vb in zip(direct_fields, fft_fields)
                              for a, b in zip(va, vb)) / max(field_scale, 1.0e-300)
            energy_error = abs(direct_energy - fft_energy) / max(abs(direct_energy), 1.0e-300)
            if field_error >= 1.0e-7 or energy_error >= 1.0e-7:
                raise AssertionError(
                    f"{shape} basis={basis}: relative field error={field_error:.3e}, "
                    f"relative Dip-energy error={energy_error:.3e}")
            print(f"PASS {shape} basis={basis}: field {field_error:.2e}, energy {energy_error:.2e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
