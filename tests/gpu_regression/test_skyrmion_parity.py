#!/usr/bin/env python3
"""Compare CPU and device skyrmion Q, running mean, and variance at |m|=2."""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def visible_device() -> bool:
    for tool, args in (("nvidia-smi", ["-L"]), ("rocminfo", [])):
        executable = shutil.which(tool)
        if executable:
            result = subprocess.run([executable, *args], capture_output=True, text=True, timeout=10)
            if result.returncode == 0 and ((tool == "nvidia-smi" and "GPU " in result.stdout)
                    or (tool == "rocminfo" and re.search(r"\bName:\s*gfx", result.stdout, re.I))):
                return True
    return False


def set_record(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"(?mi)^(\s*{re.escape(key)})(?:\s+.*)?$")
    text, count = pattern.subn(f"{key} {value}", text, count=1)
    return text if count else text.rstrip() + f"\n{key} {value}\n"


def run(binary: Path, root: Path, gpu: bool) -> dict[int, tuple[float, float, float]]:
    n = 32
    case = root / ("skgpu" if gpu else "skcpu")
    shutil.copytree(Path(__file__).parents[1] / "dipole_validation" / "wp5_e2e", case)
    simid = "skgpu" if gpu else "skcpu"
    text = (case / "inpsd.dat").read_text()
    overrides = {
        "simid": simid, "ncell": f"{n} {n} 1", "BC": "0 0 0", "alat": "1.0d-10",
        "gpu_dipole_mode": "OFF", "do_dip": "0", "do_gpu": "Y" if gpu else "N",
        "do_gpu_llg": "Y", "do_gpu_measurements": "Y" if gpu else "N",
        "do_gpu_correlations": "N", "do_gpu_convolution": "N", "mode": "S",
        "SDEalgh": "5", "Nstep": "4", "timestep": "1.0d-15", "temp": "0.0",
        "damping": "0.0", "plotenergy": "0", "do_prn_beff": "N", "skyno": "T",
        "skyno_step": "1", "skyno_buff": "1", "do_proj_skyno": "N",
        "do_skyno_den": "N", "do_tottraj": "N", "hfield": "0.0 0.0 0.0",
        "Initmag": "4", "restartfile": "./startmom",
    }
    for key, value in overrides.items():
        text = set_record(text, key, value)
    (case / "inpsd.dat").write_text(text)
    rows = ["# restart data", "# file type R", "# mode S", f"# atoms {n*n}",
            "# ensembles 1", "# columns", "# iter ens atom magnitude mx my mz"]
    radius = 10.0
    for atom in range(n*n):
        x, y = atom % n, atom // n
        dx, dy = x - (n-1)/2, y - (n-1)/2
        r = math.hypot(dx, dy)
        theta = math.pi * max(0.0, 1.0 - r / radius)
        phi = math.atan2(dy, dx)
        direction = (math.sin(theta)*math.cos(phi), math.sin(theta)*math.sin(phi), math.cos(theta))
        rows.append("0 1 {} 2 {:.17g} {:.17g} {:.17g}".format(atom+1, *direction))
    (case / "startmom").write_text("\n".join(rows) + "\n")
    result = subprocess.run([str(binary)], cwd=case,
                            env=dict(os.environ, OMP_NUM_THREADS="1"), text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (case / "run.log").write_text(result.stdout)
    if result.returncode:
        raise RuntimeError(f"{'GPU' if gpu else 'CPU'} run exited {result.returncode}: {case}")
    path = case / f"sknumber.{simid}.out"
    values = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 4 and not fields[0].startswith("#"):
            values[int(float(fields[0]))] = tuple(float(field.replace("D", "E")) for field in fields[1:4])
    if len(values) < 3:
        raise AssertionError(f"expected multiple Q samples in {path}, got {len(values)}")
    return values


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    if not visible_device():
        print("SKIP: no visible CUDA or HIP device")
        return 77
    with tempfile.TemporaryDirectory(prefix="uppasd-skyrmion-parity-") as temporary:
        root = Path(temporary)
        cpu = run(args.binary.resolve(), root, False)
        gpu = run(args.binary.resolve(), root, True)
    if not set(cpu).issubset(gpu):
        raise AssertionError(f"CPU/GPU sample steps differ: CPU={sorted(cpu)}, GPU={sorted(gpu)}")
    if abs(cpu[min(cpu)][0]) < 0.5:
        raise AssertionError(f"CPU fixture did not produce one skyrmion (Q={cpu[min(cpu)][0]:.6g})")
    error = max(abs(a-b) for step, left in cpu.items() for a, b in zip(left, gpu[step]))
    tolerance = 2.0e-6 if os.environ.get("UPPASD_PRECISION", "DOUBLE").upper() == "SINGLE" else 5.0e-8
    if error > tolerance:
        raise AssertionError(f"CPU/GPU Q, running mean, or variance mismatch: {error:.3e}")
    print(f"PASS CPU/GPU skyrmion Q/mean/variance: {len(cpu)} matched samples, max abs error={error:.2e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
