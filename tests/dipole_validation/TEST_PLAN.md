# Dipole validation P0 tests

| Test | Coverage | Reference and acceptance |
|---|---|---|
| T1: shape matrix | `run_cpu_fftw_layout.py`; CPU `do_dip=1,2 (block 1),3` and GPU `OPEN_FFT`, including rectangular prisms and NA=2 basis cells | Direct CPU `do_dip=1` values; fields and Dip energy within `1e-7` relative in DOUBLE and `2e-5` in SINGLE. The DOUBLE field bound includes eight-significant-digit output quantization for weak components. Macrocell block 1 is compared where the legacy macrocell map is equivalent (NA=1). |
| T2: symmetry | Host open-kernel and periodic Ewald tests, GPU FFT convolution tests, and `test_periodic_ewald_reference.py` | Open cubic uniform-state mean energy is zero; field sign reversal, translation, reciprocity, and rigid symmetry follow tensor identities. Double precision: `1e-12` absolute/relative for host identities; GPU tests use precision-appropriate bounds. |
| T3: field-energy derivative | `test_open_fft_oracle.py`, `test_periodic_ewald_reference.py`, and host builder goldens | `B = -dE/dm` for central finite differences; relative error `1e-7` or better in the independent fp64 oracle. |
| T4: time-step order and energy drift | `run_p0_t4_dynamics.py` (CPU d1/d2/d3 with Heun and Depondt; GPU OPEN/EWALD with its Depondt integrator) | Fixed 1.6 ps final time, same initial moments, and 100/50/25 fs steps. Require Richardson ratio at least `3.5` where resolved. SINGLE GPU runs retain energy drift (`1e-5`) and moment-norm (`1e-5`) checks, and report a ratio below `3.5` as below the fp32 resolution floor. DOUBLE uses energy drift `1e-6` and norm tolerance `2e-7`. GPU energy is read from the test-only device reduction trace at initial and final states. |
| T5: analytic pair and single-spin cases | `run.py`/`check_fields.py` and GPU `run_wp5_e2e.py` | Axial pair: `B=2m/r^3`, `E=-2m^2/r^3`; transverse pair: `B=-m/r^3`, `E=+m^2/r^3`. Compare fields and energy at `5e-9` fp64 / `5e-6` fp32. |
| T6: physical limits and host construction | `test_host_open_dipole_kernel.cpp`, `test_host_periodic_ewald_kernel.cpp`, `test_open_kernel_goldens.py`, and `test_periodic_ewald_reference.py` | Tin-foil cubic uniform mode: `B=(4pi/3)M`; open simple-cubic cube: zero mean energy; monolayer square-lattice sum `9.033621...`. Host fp64 golden tolerance `1e-12`. |

CPU `do_dip=2` merges basis atoms into a legacy macrocell, while GPU blocks retain a
separate channel per basis atom. Therefore NA=2 block-1 fields are not a parity
reference to `do_dip=1`; those cases still exercise CPU FFT and GPU open-convolution
parity. CPU macrocell parity is asserted only for NA=1, where the discretizations
are identical.
