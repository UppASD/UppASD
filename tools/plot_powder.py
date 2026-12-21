#!/usr/bin/env python3
"""Plot an UppASD powder S(|Q|,E) file (sqw_powder.*.out, ncsqw_powder.*.out, ...).

Defaults that keep the Bragg/elastic contrast from swamping the map:
  * the |Q| = 0 bin (the ferromagnetic Bragg peak, behind the beam stop in any
    experiment) is dropped and the map starts at the first filled bin (--qmin);
    bins without q-vectors (below the mesh spacing) and masked cells are drawn
    in the zero colour (--show-empty draws them white),
  * E < 1.5 dE is masked: the Hann window spreads an elastic signal over the
    E = 0 and E = dE bins (--emask, 0 to keep everything),
  * --fill N interpolates linearly in |Q| across interior gaps of up to N empty
    bins (display only; never from the Q = 0 row, no extrapolation),
  * square-root colour scale whose maximum is a high percentile of the
    remaining (inelastic) intensity, so the strongest pixels saturate (--gamma,
    --pct or --vmax; --log for a log scale).

Optional: Gaussian smoothing in E and |Q| given as FWHM (--eres, --qres),
detailed balance at --temp K (classical -> quantum, E > 0 = energy loss), and
units per magnetic atom per meV with --natom (number of atoms in the
simulation): S_atom(Q,E) = N * S_file / (1.5 dE) for the Hann window.
--temp and --natom are for the ASD files; the LSWT files (ncsqw_powder) already
carry T = 0 (quantum) weights in their own normalization.

Example
  python tools/plot_powder.py sqw_powder.FeMnPSi0.out --emax 12 --eres 0.1 --qres 0.012 --out map.png
"""
import argparse
import re

import numpy as np

KB_MEV = 0.08617333262
FWHM2SIG = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


def read_grid(fname, col):
    """Powder file -> |Q| bin centres (uniform, empty bins NaN), E, S[iQ, iE]."""
    rows = []
    with open(fname) as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith('#'):
                rows.append([float(x) for x in re.sub(r'(\d)([+-]\d{3})\b', r'\1E\2', line).split()])
    d = np.array(rows)
    qs = np.unique(d[:, 0])
    e = np.unique(d[:, 1])
    dq = np.min(np.diff(qs)) if len(qs) > 1 else 1.0
    q = np.arange(np.rint(qs[0] / dq), np.rint(qs[-1] / dq) + 1) * dq
    s = np.full((len(q), len(e)), np.nan)
    s[np.rint((d[:, 0] - q[0]) / dq).astype(int), np.searchsorted(e, d[:, 1])] = d[:, col - 1]
    return q, e, s


def fill_gaps(q, s, maxgap):
    """Linear interpolation in |Q| (per energy) across runs of at most maxgap empty
    bins that lie between two filled bins with Q > 0. For display only: the Q = 0
    (Bragg) row is never used as an anchor and nothing is extrapolated."""
    if maxgap <= 0:
        return s
    s = s.copy()
    filled = np.isfinite(s).any(axis=1) & (q > 1e-12)
    idx = np.flatnonzero(filled)
    for a, b in zip(idx[:-1], idx[1:]):
        if 1 < b - a <= maxgap + 1:
            t = ((q[a + 1:b] - q[a]) / (q[b] - q[a]))[:, None]
            s[a + 1:b] = (1.0 - t) * s[a] + t * s[b]
    return s


def smooth(s, fwhm, step, axis):
    """Gaussian smoothing along one axis that ignores (and keeps) NaN cells."""
    if fwhm <= 0:
        return s
    sig = fwhm * FWHM2SIG / step
    k = np.arange(-int(np.ceil(4 * sig)), int(np.ceil(4 * sig)) + 1)
    g = np.exp(-0.5 * (k / sig) ** 2)
    ok = np.isfinite(s)
    num = np.apply_along_axis(np.convolve, axis, np.where(ok, s, 0.0), g, mode='same')
    den = np.apply_along_axis(np.convolve, axis, ok.astype(float), g, mode='same')
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(ok, num / den, np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('file')
    ap.add_argument('--column', type=int, default=8, help='1-based column (8 = S_perp, 7 = Tr S)')
    ap.add_argument('--qmin', type=float, default=None, help='smallest |Q| shown (default: drop the Q = 0 bin)')
    ap.add_argument('--qmax', type=float, default=None)
    ap.add_argument('--emax', type=float, default=None, help='upper energy (meV)')
    ap.add_argument('--emask', type=float, default=-1.0, help='mask E < emask (meV); default 1.5 dE')
    ap.add_argument('--eres', type=float, default=0.0, help='Gaussian FWHM in E (meV)')
    ap.add_argument('--qres', type=float, default=0.0, help='Gaussian FWHM in |Q|')
    ap.add_argument('--fill', type=int, default=0, metavar='N',
                    help='interpolate linearly across interior runs of up to N empty |Q| bins (display only)')
    ap.add_argument('--temp', type=float, default=None, help='detailed balance at this temperature (K)')
    ap.add_argument('--natom', type=int, default=None, help='atoms in the simulation: per-atom per-meV units')
    ap.add_argument('--gamma', type=float, default=0.5, help='power-law colour exponent (0.5 = square root)')
    ap.add_argument('--log', action='store_true', help='log colour scale instead')
    ap.add_argument('--pct', type=float, default=99.5, help='colour maximum = this percentile of the shown data')
    ap.add_argument('--vmax', type=float, default=None, help='explicit colour maximum')
    ap.add_argument('--cmap', default='viridis')
    ap.add_argument('--show-empty', action='store_true', help='draw empty bins and masked cells white')
    ap.add_argument('--title', default=None)
    ap.add_argument('--out', default=None, help='output image (default: show)')
    args = ap.parse_args()

    q, e, s = read_grid(args.file, args.column)
    de = e[1] - e[0]
    if args.temp:
        x = e / (KB_MEV * args.temp)
        s = s * np.where(x > 1e-12, x / -np.expm1(-np.maximum(x, 1e-12)), 1.0)[None, :]
    unit = 'S (arb. units)'
    if args.natom:
        s = s * args.natom / (1.5 * de)
        unit = r'S ($\mu_B^2$ / atom / meV)'
    s = fill_gaps(q, s, args.fill)
    s = smooth(s, args.eres, de, 1)
    s = smooth(s, args.qres, q[1] - q[0] if len(q) > 1 else 1.0, 0)

    if args.qmin is not None:
        qmin = args.qmin
    else:
        filled = q[(q > 1e-12) & np.isfinite(s).any(axis=1)]
        qmin = filled[0] if len(filled) else 0.0
    selq = (q >= qmin) & (q <= (args.qmax if args.qmax is not None else np.inf))
    sele = e <= (args.emax if args.emax is not None else np.inf)
    q, e, s = q[selq], e[sele], s[np.ix_(selq, sele)]
    emask = args.emask if args.emask >= 0 else 1.5 * de
    s[:, e < emask] = np.nan

    import matplotlib
    if args.out:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, PowerNorm

    shown = s[np.isfinite(s) & (s > 0)]
    vmax = args.vmax if args.vmax is not None else np.percentile(shown, args.pct)
    norm = LogNorm(vmax * 1e-3, vmax) if args.log else PowerNorm(args.gamma, vmin=0.0, vmax=vmax)
    cmap = plt.get_cmap(args.cmap).copy()
    if not args.show_empty:
        cmap.set_bad(cmap(0.0))
    fig, ax = plt.subplots(figsize=(6, 4))
    m = ax.pcolormesh(q, e, np.clip(s, 0, None).T, shading='nearest', cmap=cmap, norm=norm)
    fig.colorbar(m, ax=ax, label=unit + (' (log)' if args.log else f' (power {args.gamma:g})'))
    ax.set_xlabel(r'$|Q|$ ($\AA^{-1}$)')
    ax.set_ylabel('E (meV)')
    ax.set_title(args.title or args.file.split('/')[-1], fontsize=9)
    fig.tight_layout()
    if args.out:
        fig.savefig(args.out, dpi=200)
        print(f'Wrote {args.out}')
    else:
        plt.show()


if __name__ == '__main__':
    main()
