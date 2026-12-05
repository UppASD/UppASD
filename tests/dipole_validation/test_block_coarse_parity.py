#!/usr/bin/env python3
"""Compare CPU macrocell and GPU OPEN_FFT dipoles for NA=1 block layouts."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import tempfile
import os

import run_cpu_fftw_layout as layout


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not layout.gpu_available():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    shape, basis, block = (4, 4, 2), 1, (2, 2, 1)
    tolerance = 2.0e-5 if os.environ.get("UPPASD_PRECISION", "DOUBLE").upper() == "SINGLE" else 1.0e-7
    with tempfile.TemporaryDirectory(prefix="uppasd-dipole-block-parity-") as temporary:
        root = Path(temporary)
        for case, uniform in (("random", False), ("uniform-block", True)):
            direct_root, macro_root, gpu_root = (root / f"{case}-{name}" for name in ("direct", "cpu-macro", "gpu-open"))
            direct_root.mkdir(); macro_root.mkdir(); gpu_root.mkdir()
            seed = 9601 if not uniform else 9602
            direct_fields, direct_energy = layout.write_case(
                direct_root, binary, shape, basis, 1, seed, macro_block=block, uniform_blocks=uniform,
                first_sample=True)
            cpu_fields, cpu_energy = layout.write_case(
                macro_root, binary, shape, basis, 2, seed, macro_block=block, uniform_blocks=uniform,
                first_sample=True)
            gpu_fields, gpu_energy = layout.write_case(
                gpu_root, binary, shape, basis, 0, seed, gpu_mode="OPEN_FFT", do_gpu="Y",
                gpu_measurements="Y", macro_block=block, uniform_blocks=uniform, first_sample=True)
            print(f"{case}: same N1/N2/N3={shape}, NA=1, macro block={block}; all moments use atom order x-fastest")
            block_members: dict[tuple[int, int, int], list[int]] = {}
            atom = 0
            for z in range(shape[2]):
                for y in range(shape[1]):
                    for x in range(shape[0]):
                        atom += 1
                        block_members.setdefault((x // block[0], y // block[1], z // block[2]), []).append(atom - 1)
            exact_block_fields = [tuple(sum(direct_fields[index][axis] for index in members) / len(members)
                                        for axis in range(3))
                                  for _, members in sorted(block_members.items())]
            def coarse_block_fields(fields):
                return [tuple(sum(fields[index][axis] for index in members) / len(members)
                              for axis in range(3)) for _, members in sorted(block_members.items())]
            if uniform:
                print(f"uniform energies: exact={direct_energy:.12e}, CPU do_dip=2={cpu_energy:.12e}, GPU OPEN_FFT={gpu_energy:.12e}")
                for block_id, exact_b, cpu_b, gpu_b in zip(sorted(block_members), exact_block_fields,
                                                            coarse_block_fields(cpu_fields),
                                                            coarse_block_fields(gpu_fields)):
                    print(f"block {block_id}: exact={exact_b}, CPU={cpu_b}, GPU={gpu_b}")
                for label, fields, energy in (("CPU do_dip=2", cpu_fields, cpu_energy),
                                              ("GPU OPEN_FFT", gpu_fields, gpu_energy)):
                    layout.compare(f"uniform-block {label} vs exact do_dip=1 block averages",
                                   exact_block_fields, direct_energy, coarse_block_fields(fields), energy)
            else:
                for label, expected_fields, expected_energy, actual_fields, actual_energy in (
                    ("CPU do_dip=2 vs exact", direct_fields, direct_energy, cpu_fields, cpu_energy),
                    ("GPU OPEN_FFT vs exact", direct_fields, direct_energy, gpu_fields, gpu_energy),
                    ("GPU OPEN_FFT vs CPU do_dip=2", cpu_fields, cpu_energy, gpu_fields, gpu_energy)):
                    if expected_fields is direct_fields:
                        expected_fields = exact_block_fields
                        actual_fields = coarse_block_fields(actual_fields)
                    elif expected_fields is cpu_fields:
                        expected_fields = coarse_block_fields(expected_fields)
                        actual_fields = coarse_block_fields(actual_fields)
                    scale = max(abs(x) for v in expected_fields for x in v)
                    field_error = max(abs(a - b) for va, vb in zip(expected_fields, actual_fields)
                                      for a, b in zip(va, vb)) / max(scale, 1.0e-300)
                    energy_error = abs(expected_energy - actual_energy) / max(abs(expected_energy), 1.0e-300)
                    print(f"random {label}: field_rel={field_error:.6e}, energy_rel={energy_error:.6e}")
                layout.compare("random GPU OPEN_FFT vs CPU do_dip=2", cpu_fields, cpu_energy,
                               gpu_fields, gpu_energy)
                # The random case is a cross-backend check: do_dip=2 is an
                # average-field approximation and is not expected to match
                # atom-resolved do_dip=1 when spins vary within a block.
    print("PASS uniform-block coarse fields match exact block averages; random CPU/GPU coarse results match")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
