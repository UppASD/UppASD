# Powder-averaged S(|Q|,ω) and projected correlations on GPU

This note describes the `feature/sqw-powder` changes to the spin-correlation
(`do_sc`) workflow. It covers the |Q|-shell (powder) averaging, the
commensurate q-mesh generator and the output energy cutoff. It also records the
state of projected S(q,ω) on the GPU path and the actions that remain.

## 1. New input keywords

| Keyword | Values | Default | Meaning |
|---|---|---|---|
| `qpoints R` | | | Generate all q-vectors commensurate with the supercell, q = n₁/N₁ b₁ + n₂/N₂ b₂ + n₃/N₃ b₃, inside a spherical shell. Not restricted to the first Brillouin zone. |
| `sc_qmax` | real | — (required for `R`) | Outer radius of the shell, in Å⁻¹ if `alat` is given, otherwise in units of 2π/alat. |
| `sc_qmin` | real | 0 | Inner radius of the shell (same units). |
| `do_sc_powder` | `N`/`Y`/`O` | `N` | Bin S(q) and S(q,ω) in \|Q\| shells. `Y` writes the powder files in addition to the per-q files. `O` writes only the powder files and skips the large per-q `sqw*` files. |
| `sc_powder_dq` | real | grid resolution | Width of the \|Q\| bins (Å⁻¹ or 2π/alat). The default, min_i \|b_i\|/N_i, is the natural spacing of the commensurate mesh. |
| `sc_print_emax` | real (meV) | −1 (off) | Upper energy written to S(q,ω)-type files (per-q and powder). By default output runs up to the Nyquist frequency. Sampling and transforms are unchanged. |

`do_sc_powder` works with any `qpoints` mode, including q-vectors read from file.
It acts in the shared output routines (`print_gk`, `print_gkw`), so it works
for CPU runs and for `do_gpu_correlations Y` runs alike.

Example (also in `tests/sqw_powder`):

```
alat          2.87e-10
do_sc         Q
sc_step       10
sc_nstep      2000
qpoints       R
sc_qmax       3.0
do_sc_proj    Y          ! site/metatype resolved
do_sc_powder  O
sc_print_emax 150.0
```

## 2. Output files

| File | Content |
|---|---|
| `sqw_powder.<simid>.out` | Powder S(\|Q\|,E) |
| `sqw_proj_powder.<i>.<j>.<simid>.out` | Same, for the (i,j) site/metatype projection |
| `sqw_projch_powder.<i>.<j>.<simid>.out` | Same, for the chemical projection |
| `sq_powder.<simid>.out`, `sq_proj_powder.<i>.<j>.<simid>.out` | Static S(\|Q\|) |

Columns (dynamic): `|Q|  E(meV)  n_q  S_xx  S_yy  S_zz  Tr(S)  S_perp`.
The static files have the same columns without `E`. The header gives the |Q|
unit, the bin width and the number of q-vectors. A blank line separates |Q|
blocks, so `splot ... with pm3d` works directly in gnuplot.

* Bins are centred at i·ΔQ, i = 0, 1, …, so Q = 0 (uniform mode or Bragg
  peak) sits in its own bin. Empty bins are not written. `n_q` is the number
  of q-vectors averaged in a bin.
* `S_perp` is the unpolarized neutron intensity, apart from prefactors:
  S⊥ = Σ_αβ (δ_αβ − Q̂_α Q̂_β) Re S^{αβ}(q,ω). It uses the full tensor,
  including the off-diagonal terms that the diagonal-only shortcut
  Σ_α (1 − Q̂_α²) S^{αα} misses. The projection is applied per q, before
  binning. At q = 0 the orientational average (2/3)·Tr S is used.
* For projected files the real part of m_i^α · conj(m_j^β) is binned, so
  Σ_ij of the projected powder files equals the total. Files (i,j) and (j,i)
  are identical. Projected powder files are therefore the ingredients for
  applying type-dependent magnetic form factors afterwards:
  I(Q,E) ∝ Σ_ij F_i(Q) F_j(Q) S⊥,ij(Q,E).
* The normalization is that of `sqw.<simid>.out`. Averaging is
  per-intensity (incoherent): each q-vector's |m(q,ω)|² is formed first and
  then averaged over the shell. Amplitudes are never averaged.

With 5490 q-vectors the per-q `sqw` file was 14 MB and the powder file 92 kB.
The reduction factor is roughly nq / n_bins, multiplied by the energy-cutoff
factor.

### Why the binning is done on S(q,ω) and not on C(q,t)

UppASD does not form a per-q time correlation C(q,t). It Fourier transforms
the amplitudes m(q,t) → m(q,ω) and squares them (a windowed periodogram).
The intensity only exists after the time transform, so "bin C⊥(q,t) before
the time FFT" is not available. The binning is done on S⊥(q,ω), option B of
the design note. The time-transform cost is addressed separately in §4.

## 3. Relation to experiment and to other codes

* **Experiment.** Powder time-of-flight data (e.g. reduced with Mantid
  `SofQW`) are histograms in (|Q|, E), normally with ΔQ of a few 10⁻² Å⁻¹.
  The measured cross-section is
  d²σ/dΩdE ∝ (k_f/k_i) · F(Q)² · e^{−2W} · S⊥(Q,ω),
  further limited by the kinematic range of the detector banks and convolved
  with the instrument resolution. None of these factors are applied here, on
  purpose, because they belong to a particular instrument and sample.
  Classical spin dynamics also gives a classical S(Q,ω). Before comparing
  with low-temperature data, apply the detailed-balance / classical-to-quantum
  factor βħω/(1 − e^{−βħω}).
* **Linear spin-wave codes** (e.g. SpinW `powspec`) average over random or
  Fibonacci points on each |Q| sphere at arbitrary Q.
* **Classical-dynamics codes** (e.g. Sunny's sampled correlations) face the
  same constraint as UppASD: data exist only at q-vectors commensurate with
  the simulation cell. Other wave vectors are obtained by rounding or
  interpolation. Using the full commensurate mesh in a shell (`qpoints R`) is
  the natural, unbiased choice for a classical simulation. For small |Q|,
  shells contain few mesh points, so the lowest bins are coarse; larger
  supercells improve this.
* **Static diffuse scattering** (Spinvert-type analyses) often uses the
  real-space Blech–Averbach / Debye form. It gives an exact orientational
  average from pair correlations and is not limited to commensurate Q. This is
  a possible future alternative for `sq_powder` (see §4).

## 4. Projected S(q,ω) on the GPU path: findings and status

**Is S(q,ω) projected on the GPU?** Yes, not only S(q). Projected S(q,t) and
S(q,ω) are sampled and transformed on the device (`GPUSqProjSum`, then the time transform), for both
`do_sc_proj` (site types, or metatypes via `atype_meta`/`NT_meta` when
`metatype` is set) and `do_sc_projch` (chemical types). The results are
written by the same `print_gkw`. Several problems were found and fixed in
this branch:

1. The static projected samplers incremented `n_samples` as well, so with
   `do_sc C/Y` plus `do_sc_proj` (and/or `do_sc_projch`) `sc_nsamp` was 2–3×
   too large. The static S(q) and projected S(q) normalizations were
   therefore off by 4–9×.
2. The projected transform read `dt_cpu` (pinned, uninitialized) past the
   last sample.
3. Memory: the projected path kept the whole (3, nproj, nq, sc_max_nstep)
   series on the device plus a (3·blocks, nproj, nq, nw) scratch. For
   two types, nq = 10³, nw = 10³ and sc_max_nstep = 2000 the scratch alone
   was about 2.3 GB. It now uses the same 64-slice chunked scheme as the unprojected path:
   chunks are folded into S(q,ω) (`GPUSwChunkAccumFlat`) and streamed to host.
4. q-vectors were launched along grid y/z, which limits nq to 65535. A powder
   mesh exceeds this easily. Launches are now batched over q, and the per-q
   partial-sum blocks are capped for large nq.
5. Projection modes now follow the Fortran rules (static projections need
   `do_sc C/Y`, dynamic ones `do_sc Q/Y`). Dynamic host buffers are bound
   only when Fortran allocated them.
6. `do_sc_projch` without `do_ralloy` read an unallocated `achtype` (CPU
   dynamic path and GPU). It is now switched off with a warning.
7. After the time loop, the GPU SD and MC drivers took one more correlation
   sample at step Nstep+1. The CPU samples steps rstep+1 … rstep+nstep only;
   its final call just prints. When `Nstep` was a multiple of `sc_sep` this
   added a static sample, and sometimes an S(q,t) sample. Static and
   projected S(q) at q = G were off by up to 45% against the CPU. The extra
   sample is removed. `test_static_sq_parity.py` had pinned the old cadence;
   it could not see the error because its samples are identical
   (`timestep 0`).

CPU-side fixes made on the way:

* No S(q,ω) was written when `Nstep` was a multiple of `sc_step`.
* The tensor outputs `sqwtens*` and `sqwintensity` lacked the dynamic
  normalization used for `sqw`.
* Projected S(q,t)/S(q,ω) writers built large stack temporaries and crashed
  at a few thousand q-vectors.
* `calc_sqw_conv` was passed the wrong element count for chemical
  projections.

**Verification.** On the CPU, the per-q `sq`, `sqw`, `sqt`, `sr` and projected
outputs are byte-identical to the previous code (the `sqwtens*` and
`sqwintensity` scale changes by design) and the CPU test suite passes. The powder output was checked
independently against binned `sqw`, `sqwintensity` and `sq` files (agreement
to print precision), and against the projection sum rule. The GPU code builds
with CUDA (nvcc 12.6, sm_80). Running the CPU/GPU parity tests on a GPU found
item 7 above. To rerun them on a GPU machine:

```
ctest -R "gpu-(projected-sqw|static-sq)-parity" --output-on-failure
```

`test_projected_sqw_parity.py` compares CPU and GPU for projected S(q,ω)
across a chunk boundary, all powder files, and a 70 000 q-vector mesh, which
exercises q-batching.

## 5. Remaining actions (not in this branch)

1. **Ensembles are summed coherently.** On both CPU and GPU, m(q,t) is summed
   over the `Mensemble` ensembles before it is squared, so cross-ensemble
   terms remain in S. For a powder average with many ensembles the
   intensities should be added per ensemble, |m_l(q,ω)|². This needs either
   per-ensemble accumulators (memory × M) or an ensemble-outer loop.
2. **Time transform cost.** The DFT computes all nw = sc_nstep frequencies,
   O(nt·nw) per q and component. Half of them, above Nyquist, are never
   written, and with `sc_print_emax` usually more. Two options:
   * Restrict the accumulation to the written frequencies. This is a cheap
     win of 2× or more.
   * Move to batched FFTs (cuFFT/hipFFT/FFTW). This requires the full series,
     which conflicts with the chunked device scheme, unless it is done on the
     host-streamed m_kt.
3. **Host memory for large meshes.** The full m_kt (3·nq·sc_max_nstep) is
   still kept on the host: on the CPU for the final transform, and on the GPU
   path only for `sqt` output. Skip it on the GPU when `do_sc Q` (no S(q,t)
   output). On the CPU, accumulate S(q,ω) on the fly as the GPU does.
4. **GPU projected kernel efficiency.** `GPUSqProjSum` loops over all atoms
   once per projection type (nproj-fold redundant work). All types can be
   accumulated in one pass.
5. **Not supported on the GPU path:** `do_conv` convolutions,
   `do_sc_local_axis`, `sc_average`, and `do_sc T`, because the GPU path calls
   the printers directly.
6. **Optional powder extras:**
   * Per-shell random subsampling to cap nq for large supercells.
   * Magnetic form factors in the code, using ⟨j₀⟩ coefficients per type.
   * A Blech–Averbach real-space static powder S(Q).
7. Remove the `[FORTRAN-DEBUG]` prints in `print_gk` before merging.
