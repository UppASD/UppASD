#!/usr/bin/env python3
"""Check CPU and GPU SD equilibrium against the classical Langevin function."""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dipole_validation"))
import run_cpu_fftw_layout as layout


def langevin(x: float) -> float:
    return 1.0 / math.tanh(x) - 1.0 / x


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not layout.gpu_available():
        print("SKIP: no visible CUDA or HIP device")
        return 77

    ensembles = 1024
    temperature, field = 1.0, 4.0
    x = field / temperature  # aunits Y sets μB=kB=1
    expected = langevin(x)
    with tempfile.TemporaryDirectory(prefix="uppasd-langevin-equilibrium-") as temporary:
        root = Path(temporary)
        fixture = Path(__file__).resolve().parents[1] / "dipole_validation" / "wp5_e2e"
        for damping in (0.5, 1.0):
            for backend, do_gpu in (("cpu", "N"), ("gpu", "Y")):
                case = root / f"alpha{damping:g}-{backend}"
                shutil.copytree(fixture, case)
                # Set |mu|=1 so x=mu_B*H/(k_B*T)=H/T exactly in aunits.
                (case / "momfile").write_text("1 1 1.0 0.0 0.0 1.0\n")
                simid = f"lange{int(10*damping)}{backend[0]}"
                text = (case / "inpsd.dat").read_text()
                updates = {
                    "simid": simid, "ncell": "1 1 1", "BC": "0 0 0", "aunits": "Y",
                    "Initmag": "3", "mode": "S", "ip_mode": "N", "temp": str(temperature),
                    "damping": str(damping), "Nstep": "50000", "timestep": "1.0d-3",
                    "SDEalgh": "1",
                    "Mensemble": str(ensembles), "hfield": f"0.0 0.0 {field}",
                    "do_anisotropy": "N", "do_dip": "0", "do_gpu": do_gpu,
                    "do_gpu_llg": "Y", "do_gpu_measurements": "N", "do_gpu_correlations": "N",
                    "do_gpu_convolution": "N", "gpu_dipole_mode": "OFF", "do_avrg": "N",
                    "do_cumu": "N", "do_tottraj": "Y", "tottraj_step": "250",
                    "tottraj_buff": "1", "plotenergy": "0", "do_prn_beff": "N",
                    "tseed": "352645",
                }
                for key, value in updates.items():
                    text = layout.set_record(text, key, value)
                (case / "inpsd.dat").write_text(text)
                result = subprocess.run([str(binary)], cwd=case, text=True,
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        env={**os.environ, "OMP_NUM_THREADS": "1"},
                                        timeout=600)
                (case / "run.log").write_text(result.stdout)
                if result.returncode:
                    raise RuntimeError(f"{backend} alpha={damping} run failed; see {case / 'run.log'}")

                path = case / f"moment.{simid}.out"
                by_ensemble: dict[int, list[float]] = {}
                for line in path.read_text().splitlines():
                    values = line.split()
                    if len(values) != 7 or values[0].startswith("#"):
                        continue
                    iteration, ensemble = int(values[0]), int(values[1])
                    if iteration < 25000:
                        continue
                    by_ensemble.setdefault(ensemble, []).append(float(values[6]))
                if len(by_ensemble) != ensembles or any(not values for values in by_ensemble.values()):
                    raise AssertionError(f"{backend} alpha={damping}: incomplete trajectory samples in {path}")
                means = [sum(values) / len(values) for values in by_ensemble.values()]
                mean = sum(means) / len(means)
                variance = sum((value - mean) ** 2 for value in means) / (len(means) - 1)
                standard_error = math.sqrt(variance / len(means))
                limit = 4.0 * standard_error + 0.01
                print(f"{backend} alpha={damping:g}: mz={mean:.6f} ± {standard_error:.6f}, "
                      f"L({x:g})={expected:.6f}, acceptance={limit:.6f}")
                if abs(mean - expected) > limit:
                    raise AssertionError(f"{backend} alpha={damping}: equilibrium mean misses the Langevin value")
    print("PASS CPU and GPU finite-temperature SD equilibrium for alpha=0.5 and 1.0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
