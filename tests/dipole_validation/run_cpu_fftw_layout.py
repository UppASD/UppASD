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
import re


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


def block_uniform_moments(shape: tuple[int, int, int], block: tuple[int, int, int]) -> str:
    """Moments constant in each block, with alternating block directions."""
    rows = ["# restart data", "# file type R", "# mode S", f"# atoms {math.prod(shape)}",
            "# ensembles 1", "# columns", "# iter ens atom magnitude mx my mz"]
    atom = 0
    for z in range(shape[2]):
        for y in range(shape[1]):
            for x in range(shape[0]):
                atom += 1
                block_id = (x // block[0], y // block[1], z // block[2])
                sign = -1.0 if sum(block_id) % 2 else 1.0
                # Two non-collinear directions make axis/block mapping visible.
                direction = (sign * 0.6, 0.8, 0.0) if block_id[0] % 2 == 0 else (0.0, sign * 0.6, 0.8)
                norm = math.sqrt(sum(component * component for component in direction))
                rows.append("0 1 {} 1 {:.17g} {:.17g} {:.17g}".format(
                    atom, *(component / norm for component in direction)))
    return "\n".join(rows) + "\n"


def write_case(root: Path, binary: Path, shape: tuple[int, int, int], basis: int,
               mode: int, seed: int, *, gpu_mode: str = "OFF", do_gpu: str = "N",
               gpu_measurements: str = "N",
               macro_block: tuple[int, int, int] | None = None,
               uniform_blocks: bool = False, first_sample: bool = False) -> tuple[list[tuple[float, float, float]], float]:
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
    if uniform_blocks:
        if not macro_block:
            raise ValueError("uniform-block moments require macro_block")
        (case / "startmom").write_text(block_uniform_moments(shape, macro_block))
    else:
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
        block = blocks.setdefault((iteration, ensemble), {})
        if atom in block:
            raise AssertionError(
                f"{name}: duplicate atom {atom} in field block {(iteration, ensemble)}")
        block[atom] = tuple(map(float, values[3:6]))
    expected_atoms = set(range(1, natom + 1))
    incomplete = {key: sorted(expected_atoms - set(fields))
                  for key, fields in blocks.items() if set(fields) != expected_atoms}
    if incomplete:
        raise AssertionError(f"{name}: incomplete field blocks in {field_path}: {incomplete}")
    complete = [(iteration, ensemble, fields) for (iteration, ensemble), fields in blocks.items()]
    if not complete:
        raise AssertionError(f"{name}: no complete field sample in {field_path}")
    # GPU writers can enqueue the initial and final samples in either order.
    # A caller checking first-evaluation setup must select the initial sample;
    # other parity cases compare the same post-step latest sample.
    _, _, chosen_fields = (min if first_sample else max)(complete, key=lambda sample: sample[0])
    fields = [chosen_fields[atom] for atom in range(1, natom + 1)]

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


def gpu_available() -> bool:
    for tool, args in (("nvidia-smi", ["-L"]), ("rocminfo", [])):
        executable = shutil.which(tool)
        if executable:
            result = subprocess.run([executable, *args], capture_output=True, timeout=10, text=True)
            if result.returncode == 0:
                if tool == "nvidia-smi" and any(line.startswith("GPU ") for line in result.stdout.splitlines()):
                    return True
                if tool == "rocminfo" and re.search(r"\bName:\s*gfx[0-9a-f]+", result.stdout, re.IGNORECASE):
                    return True
    return False


def compare(name: str, expected_fields, expected_energy, actual_fields, actual_energy) -> tuple[float, float]:
    field_scale = max(abs(value) for vector in expected_fields for value in vector)
    field_abs_error = max(abs(a - b) for va, vb in zip(expected_fields, actual_fields)
                          for a, b in zip(va, vb))
    field_error = field_abs_error / max(field_scale, 1.0e-300)
    energy_error = abs(expected_energy - actual_energy) / max(abs(expected_energy), 1.0e-300)
    # befftot is printed with eight significant digits; this bound is just
    # above its worst-case relative quantization error.
    # fp32 GPU accumulation adds rounding beyond the befftot text precision.
    # Production field files use eight significant digits; weak components
    # can therefore exceed 5e-8 relative to the global field scale while
    # remaining within a few 1e-10 T of the CPU value.
    tolerance = 2.0e-5 if os.environ.get("UPPASD_PRECISION", "DOUBLE").upper() == "SINGLE" else 1.0e-7
    if field_error > tolerance or energy_error > tolerance:
        raise AssertionError(f"{name}: field relative error={field_error:.3e} (max abs={field_abs_error:.3e}, scale={field_scale:.3e}), energy relative error={energy_error:.3e}")
    print(f"PASS {name}: field {field_error:.2e} (max abs={field_abs_error:.2e}), energy {energy_error:.2e}")
    return field_error, energy_error


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--include-gpu", action="store_true",
                        help="also run production OPEN_FFT on the GPU")
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"missing executable: {binary}")
    if args.include_gpu and not gpu_available():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    with tempfile.TemporaryDirectory(prefix="uppasd-cpu-fftw-layout-") as temporary:
        root = Path(temporary)
        for case_index, (shape, basis) in enumerate(CASES):
            direct_fields, direct_energy = write_case(root, binary, shape, basis, 1, 1200 + case_index)
            fft_fields, fft_energy = write_case(root, binary, shape, basis, 3, 1200 + case_index)
            prefix = f"{shape} basis={basis}"
            if basis == 1:
                macro_fields, macro_energy = write_case(root, binary, shape, basis, 2, 1200 + case_index,
                                                         macro_block=(1, 1, 1))
                compare(f"{prefix} do_dip=2 block1", direct_fields, direct_energy, macro_fields, macro_energy)
            compare(f"{prefix} do_dip=3", direct_fields, direct_energy, fft_fields, fft_energy)
            if args.include_gpu:
                gpu_fields, _ = write_case(
                    root, binary, shape, basis, 0, 1200 + case_index,
                    gpu_mode="OPEN_FFT", do_gpu="Y", gpu_measurements="N",
                    macro_block=(1, 1, 1))
                energy_root = root / "gpu-energy"
                energy_root.mkdir(exist_ok=True)
                _, gpu_energy = write_case(
                    energy_root, binary, shape, basis, 0, 1200 + case_index,
                    gpu_mode="OPEN_FFT", do_gpu="Y", gpu_measurements="Y",
                    macro_block=(1, 1, 1))
                compare(f"{prefix} GPU OPEN_FFT", direct_fields, direct_energy, gpu_fields, gpu_energy)
                compare(f"{prefix} GPU OPEN_FFT vs CPU do_dip=3", fft_fields, fft_energy,
                        gpu_fields, gpu_energy)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
