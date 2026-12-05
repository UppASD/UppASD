#!/usr/bin/env python3
"""Compare CPU FFTW do_dip=3 with the production GPU OPEN_FFT operator."""
from __future__ import annotations

from pathlib import Path
import shutil
import subprocess
import tempfile
import re

import run_cpu_fftw_layout as layout


CASES = (((6, 4, 2), 2), ((4, 6, 4), 2))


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


def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--fp32", action="store_true",
                        help="use the tolerance for UPPASD_PRECISION=SINGLE")
    args = parser.parse_args()
    binary = args.binary.resolve()
    # The field and energy files carry fewer digits than the internal fp64
    # values. fp32 GPU accumulation adds a further, build-dependent rounding
    # term, so use a separate threshold rather than treating it as fp64.
    # Field output is rounded to eight decimal places, which contributes up to
    # O(1e-8) relative error for the weakest entries even in a DOUBLE build.
    tolerance = 2.0e-6 if args.fp32 else 1.0e-7
    if not gpu_available():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    with tempfile.TemporaryDirectory(prefix="uppasd-cpu-gpu-open-fft-parity-") as temporary:
        root = Path(temporary)
        for case_index, (shape, basis) in enumerate(CASES):
            seed = 6200 + case_index
            cpu_fields, cpu_energy = layout.write_case(root, binary, shape, basis, 1, seed)
            cpu_fft_fields, cpu_fft_energy = layout.write_case(root, binary, shape, basis, 3, seed)
            gpu_fields, _ = layout.write_case(
                root, binary, shape, basis, 0, seed,
                gpu_mode="OPEN_FFT", do_gpu="Y", gpu_measurements="N", macro_block=(1, 1, 1))
            energy_root = root / "gpu-energy"
            energy_root.mkdir(exist_ok=True)
            _, gpu_energy = layout.write_case(
                energy_root, binary, shape, basis, 0, seed,
                gpu_mode="OPEN_FFT", do_gpu="Y", gpu_measurements="Y", macro_block=(1, 1, 1))
            field_scale = max(abs(value) for vector in cpu_fields for value in vector)
            field_error = max(abs(a - b) for va, vb in zip(cpu_fields, gpu_fields)
                              for a, b in zip(va, vb)) / max(field_scale, 1.0e-300)
            energy_error = abs(cpu_energy - gpu_energy) / max(abs(cpu_energy), 1.0e-300)
            print(f"{shape} NA={basis}: field rel={field_error:.3e}, energy rel={energy_error:.3e}")
            if field_error >= tolerance or energy_error >= tolerance:
                raise AssertionError("CPU do_dip=1 and GPU OPEN_FFT disagree")
            fft_field_error = max(abs(a - b) for va, vb in zip(cpu_fft_fields, gpu_fields)
                                  for a, b in zip(va, vb)) / max(
                                      max(abs(value) for vector in cpu_fft_fields for value in vector), 1.0e-300)
            fft_energy_error = abs(cpu_fft_energy - gpu_energy) / max(abs(cpu_fft_energy), 1.0e-300)
            print(f"{shape} NA={basis}: CPU do_dip=3 vs GPU field rel={fft_field_error:.3e}, energy rel={fft_energy_error:.3e}")
            if fft_field_error >= tolerance or fft_energy_error >= tolerance:
                raise AssertionError("CPU do_dip=3 and GPU OPEN_FFT disagree")
    print("PASS CPU do_dip=3 vs GPU OPEN_FFT parity")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
