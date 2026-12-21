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
| `sc_print_emax` | real (meV) | −1 (off) | Upper energy written to S(q,ω)-type files (per-q and powder). By default output runs up to the Nyquist frequency. With the direct transform it also limits the frequencies that are computed (§6). |
| `sc_qhalf` | `Y`/`N` | `N` | `qpoints R` only: keep one q of each ±q pair (exact, see §6). |
| `sc_powder_nmax` | integer | 0 (off) | `qpoints R` only: keep at most this many q-vectors (full-sphere count) per \|Q\| bin, chosen at random. Writes `qshells.out`. |
| `sc_qseed` | integer | 12345 | Seed of the local generator used by `sc_powder_nmax` (the simulation RNG is not touched). |
| `sc_filter` | 0–4 | 0 (off) | Order K of the anti-aliasing filter applied before each dynamic sample (§6). |
| `sc_filter_correct` | `Y`/`N` | `Y` | Divide the filter's passband droop out of S(q,ω). |
| `sc_ensemble` | `C`/`I` | `C` | `C`: ensembles summed into one amplitude (previous behaviour). `I`: per-ensemble intensities averaged, so S is independent of `Mensemble` and ensembles reduce noise. |
| `sc_static_total` | `Y`/`N` | `N` | Also write the total equal-time S(q) = ⟨\|m(q)\|²⟩ (`sq_total.*`, `sq_total_powder.*`). |
| `sc_transform` | `D`/`F` | `D` | S(q,t)→S(q,ω): `D` direct sum, `F` FFT (built-in, any length). |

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
| `sq_total.<simid>.out`, `sq_total_powder.<simid>.out` | Total equal-time S(q) and its powder average (`sc_static_total Y`) |
| `qshells.out` | Per \|Q\| bin: full and kept q count (`sc_powder_nmax`) |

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
the design note. The time-transform cost is addressed separately in §6.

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
  a possible future alternative for `sq_powder` (see §7).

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

## 5. Static S(q): elastic versus total

`sq.<simid>.out` (and `sq_powder`) is |⟨m(q)⟩|²: the amplitude is averaged over
samples and ensembles before squaring. This is the elastic (Bragg) part only;
in a paramagnet it tends to zero and the diffuse scattering is not in it.
`sc_static_total Y` adds the total equal-time structure factor
⟨|m_l(q)|²⟩ (averaged over samples and ensembles l), which includes the
diffuse part and is what a powder diffraction pattern integrates over energy.

## 6. Cost and statistics options

The options below are independent and can be combined; all work on CPU and on
the GPU path (`do_gpu_correlations Y`).

**`sc_qhalf Y` (±q halving).** Spins are real, so m(−q,t) = conj m(q,t) and,
with a real window, Re S(−q,ω) = Re S(q,−ω). On the uniform frequency mesh −ω_j
is stored at index nw+2−j, which is computed anyway. The mesh keeps q = 0 and
one half-space; the powder average takes −q from the mirrored frequency. This
is exact (no symmetry assumption) and halves everything that scales with nq.
Non-reciprocal magnons (ħω(q) ≠ ħω(−q), e.g. from DMI) are consistent with
this: they mean S(q,ω) ≠ S(q,−ω), and the −q branch sits at the negative
frequencies of m(q,t), which the powder average uses. For a DM chain with
ħω(±0.1) = 56/11 meV the halved and full meshes give identical powder spectra.
Per-q files, S(r) and `swdos` list only the kept half; the per-q files only
contain ω ≥ 0, so use `sc_qhalf N` to see ±q dispersions per q.

**`sc_filter K` (anti-aliasing).** Snapshot sampling every `sc_step` steps
folds all precession above E_Nyquist back into the sampled range, so E_Nyquist
had to exceed the whole band. With K > 0 each dynamic sample is the moment
configuration averaged over the preceding K·(sc_step−1)+1 steps with box^K
weights (done on the real-space moments at O(Natom) per step). The response
|H(ω)|² = [sin(ωRΔt/2)/(R sin(ωΔt/2))]^(2K) (R = `sc_step`) has zeros at the
multiples of the sampling frequency, where the frequencies that would alias
onto low energies are. The passband droop is divided out. The run log prints the
droop and the worst alias leakage over the written range. Rule of thumb:
E_Nyquist ≈ 2.5× the highest energy of interest, K = 3. Static S(q) uses the
raw moments. Caveats: ∫S(q,ω)dω no longer equals the equal-time S(q) (the
high-energy weight is filtered out on purpose); the first sample comes after one
filter window; a constant time step is required and a moving local axis
(`sc_local_axis_mix` > 0) is refused.

**`sc_ensemble I` (incoherent ensembles).** With `C` the ensembles are summed
into one amplitude before squaring, so the inelastic S grows with `Mensemble`
and the elastic part with `Mensemble`² — extra ensembles add noise rather
than reduce it. With `I` each ensemble is its own series (stored as
consecutive 3-component blocks, memory × `Mensemble`) and the intensities are
averaged. For identical ensembles `I` equals the one-ensemble result and `C` is
`Mensemble`² times it.

**`sc_transform F` (FFT).** The direct transform costs O(sc_max_nstep·nw) per
element. Because exp(iω_j t) depends only on t mod nw, the windowed series is
folded to length nw and transformed with a built-in FFT (radix-2, Bluestein for
other lengths), in O(nw log nw). Results equal the direct sum to ~1e-13. On the
GPU path the device then skips its chunk transform and the host transforms the
streamed S(q,t). Falls back to the direct sum if the time step is not uniform.

**`sc_print_emax` with the direct transform.** Only the frequencies that are
read are computed: the written range, nw/2+1 for `do_sc_list`, and the mirrored
indices for `sc_qhalf`. Without `sc_print_emax`, or with `do_conv` or the FFT,
all frequencies are computed and the outputs are unchanged. With it, `swdos`
covers the written range.

**`sc_powder_nmax` (shell subsampling).** Keeps a uniform random subset of
each over-full |Q| bin (±q pairs together, q = 0 always), using a local
generator seeded by `sc_qseed`. The cap is per bin, not a total: the number of
q-vectors kept is Σ_bins min(n_bin, nmax), halved in the listing by
`sc_qhalf`. Unbiased for the shell average; it trades noise for cost in a
predictable way.

**Host memory.** One complex (3·nser, nq, nw) array is
U = 48·nser·nq·nw bytes; projections hold nproj (nproj² for the pair outputs)
such arrays. Without S(q,t) output (`do_sc Q`) and with `sc_transform F`, each
series is transformed in place, so S(q,t) and S(q,ω) never coexist, and the
projected pairs are formed one at a time. The host peak is then about
(1 + nproj)·U during the run plus U for the output, instead of
2(1 + nproj)·U plus (1 + nproj²)·U. On the GPU path the host views alias
the Fortran arrays (no pinned copies), and with `sc_transform F` the spectra
are not allocated until the run ends.

### LSWT powder spectra (`do_diamag Y`, `diamag_powder Y`)

At low temperature the magnons are sharp, and the ASD powder spectrum is a set
of lines from the few commensurate q-vectors of the supercell. Linear spin-wave
theory is not tied to the supercell: with `diamag_powder Y` the non-collinear
LSWT of `do_diamag Y` is evaluated on |Q| shells at i·`diamag_dq`
(`diamag_qmin` ≤ |Q| ≤ `diamag_qmax`, by default `sc_qmin`/`sc_qmax`), each with `diamag_ndir` directions on a
Fibonacci sphere, and S(q,E) is averaged per shell as it is formed. The result,
T = 0 and positive energies, is written to `ncsqw_powder.<simid>.out` with the
columns of the ASD powder files. The per-q `ncams`/`ncsqw` files are not written
in this mode.

| Keyword | Default | Meaning |
|---|---|---|
| `diamag_powder` | `N` | `Y`: powder average on \|Q\| shells instead of the `qpoints` list |
| `diamag_ndir` | 200 | Directions per shell |
| `diamag_qmin`, `diamag_qmax` | `sc_qmin`, `sc_qmax` | \|Q\| range of the shells (units of `sc_qmax`) |
| `diamag_dq` | grid spacing | Shell spacing (units of `sc_qmax`) |
| `diamag_nfreq` | 200 | Number of energies |
| `diamag_emax` | 1.1 × top of band | Upper energy (meV) |
| `diamag_sigma` | √5 ≈ 2.24 | Gaussian width σ of each mode (meV) |
| `diamag_proj` | `N` | `Y`: also resolve S(q,E) into pairs of metatype groups |

With `diamag_proj Y` each mode weight is split over the pairs (A, B) of
projection groups, diag(T†P_A S′ P_B T), where P_A keeps the sites of group A
(the metatypes, so `metatype 3` with `metatypefile` sets the groups; by default
the atom types). The pairs sum to the total; A ≠ B terms are interference
terms and can be negative, and (A,B) and (B,A) are equal in the powder files.
Files: `ncsqw_proj.A.B.<simid>.out` (per q, layout of `ncsqw`) and
`ncsqw_proj_powder.A.B.<simid>.out` (powder). As for the ASD projections,
type-dependent form factors can be applied afterwards,
I(Q,E) ∝ Σ_AB F_A(Q) F_B(Q) S⊥,AB(Q,E).

`diamag_nfreq`, `diamag_emax` and `diamag_sigma` also apply to the per-q
`ncsqw` output. LSWT expands around
the moments of the first cell at the start of the measurement phase, so use an
ordered (T = 0 or relaxed) configuration for it, e.g. a separate short run. Memory grows as
6·nq·(2·NA)²·9 complex numbers, with nq = shells × directions; for NA = 6 and
40 000 q-vectors this is about 5 GB, plus 6·nq·2·NA·9·nproj² for
`diamag_proj` (about 1.7 GB more for two groups). Example for the ASD powder figure above:

```
do_diamag     Y
diamag_powder Y
diamag_qmax   0.5
diamag_dq     0.005
diamag_ndir   400
diamag_emax   30
diamag_nfreq  600
diamag_sigma  0.1
```

### Choosing the sampling for quasi-elastic scattering

ΔE = h/(sc_nstep·sc_step·Δt) and E_Nyquist = h/(2·sc_step·Δt). Without the
filter, E_Nyquist must exceed the top of the magnon band; with `sc_filter 3`
it only needs to be about 2.5× the highest energy written. For example, with
Δt = 1e-16 s and ΔE ≈ 0.05 meV: unfiltered E_Nyquist = 275 meV gives
`sc_step 75`, `sc_nstep 11000`; filtered E_Nyquist = 75 meV gives
`sc_step 276`, `sc_nstep 3000`. Add `sc_transform F`, `sc_ensemble I` with
several ensembles, `qpoints R` with `sc_qhalf Y`, and `do_sc_powder O`.

### Comparing with QENS (`tools/qens_compare.py`)

The script reads one or more powder files (or the projected files combined
with ⟨j₀⟩ form factors per group), rebins them onto common |Q| bins weighted by
`n_q`, applies detailed balance (`--temp`) and the instrumental Gaussian
resolution (`--res-fwhm`), and fits I(Q)·[Lorentzian(Γ) ⊗ resolution] +
background per bin above the elastic line (`--mask`, default the resolution
FWHM). The sampling window of the simulation (about 1.44·ΔE FWHM for Hann) is
added to the resolution when the simulation is fitted. Experimental grids
(`Q E I [dI]` columns) are processed the same way. Output: a table of Γ(Q)
(HWHM) and I(Q) at the weighted mean |Q| of each bin with Γ = A·Q^z fits,
maps (E horizontal, Q vertical) and a Γ(Q) plot.

```
python tools/qens_compare.py --sim T1.1/sqw_powder.FeMnPSi0.out T1.25/sqw_powder.FeMnPSi0.out \
   --label "1.1 Tc" "1.25 Tc" --temp 401 456 --exp exp_401K.dat exp_456K.dat \
   --qbins 0.5 2.0 0.1 --emax 2.0 --res-fwhm 0.1 --out qens
```

The cost of a QENS run is set by the sampled time h/ΔE: the number of steps
is h/(ΔE·Δt), whatever the split between `sc_step` and `sc_nstep`. Match ΔE to
the instrument (a few times finer than its resolution) and use the largest
stable time step.

`tools/plot_powder.py` plots a single powder file the same way: the |Q| = 0
Bragg bin dropped, E < 1.5·ΔE masked (Hann leakage of the elastic line), a
square-root colour scale capped at the 99.5th percentile of the remaining
intensity, optional Gaussian smoothing (`--eres`, `--qres`, FWHM), detailed
balance (`--temp`) and per-atom per-meV units (`--natom`).

### Projection groups (metatype 3)

`do_sc_proj` projects on metatypes. `metatype 0` (default) uses the atom types
of the posfile; `metatype 1`/`2` split them by coordination number. With
`metatype 3` the groups are read per basis site from `metatypefile`
(default name `metatypefile`), one `isite imeta` line per posfile site:

```
metatype      3
metatypefile  ./metatypefile
do_sc_proj    Q
```
```
# isite imeta
1 1
2 1
3 1
4 2
5 2
6 2
```

Every site must be assigned; groups are numbered 1..NT_meta. Only the
projections change, not the Hamiltonian. This is used by the spin-dynamics
correlation paths on CPU and GPU; the CPU Monte Carlo and spin–lattice drivers
still project on the atom types.

## 7. Remaining actions

1. **Device FFT.** `sc_transform F` runs on the host. A batched cuFFT/hipFFT
   on the device would need the full series on the device.
2. **Host memory for large meshes.** The series m_kt (3·nq·sc_max_nstep) is
   still kept on the host for the final transform. Restricting the stored
   spectrum to the written frequencies would reduce it further.
3. **GPU projected kernel efficiency.** `GPUSqProjSum` loops over all atoms
   once per projection type (nproj-fold redundant work). All types can be
   accumulated in one pass.
4. **Not supported on the GPU path:** `do_conv` convolutions,
   `do_sc_local_axis`, `sc_average`, and `do_sc T`, because the GPU path calls
   the printers directly.
5. **Optional powder extras:**
   * Magnetic form factors in the code, using ⟨j₀⟩ coefficients per type.
   * A Blech–Averbach real-space static powder S(Q).
