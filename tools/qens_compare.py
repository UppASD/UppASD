#!/usr/bin/env python3
"""Compare UppASD powder S(|Q|,E) with quasi-elastic neutron scattering (QENS).

For each simulation (and, optionally, a matching experimental data set) the script
  1. reads the powder file (sqw_powder.<simid>.out, or the projected files
     combined with magnetic form factors),
  2. rebins it onto common |Q| bins (weighted by the number of q-vectors),
  3. optionally applies detailed balance and convolves it in energy with the
     instrumental resolution (a Gaussian),
  4. fits I(Q) * [Lorentzian(Gamma) (x) Gaussian] + background per |Q| bin over
     mask <= E <= emax, giving the quasi-elastic half width Gamma(Q) and I(Q),
  5. writes a table and plots the maps and Gamma(Q) (with Gamma ~ A Q^z fits).

The simulated spectra are classical (S(Q,E) = S(Q,-E)) and already broadened by
the sampling window (Hann: ~1.44 dE FWHM, dE = energy step of the file); that
width is added to the resolution when the simulation is fitted.

Experimental files: whitespace columns  Q(1/AA)  E(meV)  I  [dI], '#' comments,
on a regular (Q, E) grid. They are fitted with the instrumental resolution only.

Example
  python tools/qens_compare.py \\
      --sim T1.1/sqw_powder.FeMnPSi0.out T1.25/sqw_powder.FeMnPSi0.out \\
      --label "1.1 Tc" "1.25 Tc" --temp 401 456 \\
      --exp exp_401K.dat exp_456K.dat \\
      --qbins 0.5 2.0 0.1 --emax 2.0 --res-fwhm 0.1 --out qens
"""
import argparse
import re
import sys

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import voigt_profile

KB_MEV = 0.08617333262  # meV/K
FWHM2SIG = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


# ----------------------------------------------------------------------------- input
def read_table(fname):
    """Numeric rows of a UppASD output file (accepts exponents written as 1.0-102)."""
    rows = []
    with open(fname) as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            line = re.sub(r'(\d)([+-]\d{3})\b', r'\1E\2', line)
            rows.append([float(x) for x in line.split()])
    return np.array(rows)


def read_powder(fname, column):
    """Powder file -> (Q centres, n_q, E, S[iQ, iE]) for the chosen S column (0-based)."""
    with open(fname) as f:
        head = f.readline()
    if '1/AA' not in head:
        print(f'WARNING: {fname}: |Q| is not in 1/AA (set alat in inpsd.dat)', file=sys.stderr)
    d = read_table(fname)
    q = np.unique(d[:, 0])
    e = np.unique(d[:, 1])
    s = np.full((len(q), len(e)), np.nan)
    nq = np.zeros(len(q))
    iq = np.searchsorted(q, d[:, 0])
    ie = np.searchsorted(e, d[:, 1])
    s[iq, ie] = d[:, column]
    nq[iq] = d[:, 2]
    return q, nq, e, s


def j0(q, c):
    """Dipole form factor <j0>(Q) from the 7 tabulated coefficients A,a,B,b,C,c,D."""
    s2 = (q / (4.0 * np.pi)) ** 2
    A, a, B, b, C, cc, D = c
    return A * np.exp(-a * s2) + B * np.exp(-b * s2) + C * np.exp(-cc * s2) + D


def read_sim(fname, args):
    """Simulated powder S(|Q|,E), with form factors if requested."""
    col = args.column - 1
    if args.proj:
        if not args.j0:
            sys.exit('--proj needs --j0 coefficients for every group')
        ngrp = len(args.j0)
        tot = None
        for i in range(1, ngrp + 1):
            for j in range(1, ngrp + 1):
                q, nq, e, s = read_powder(args.proj.format(i=i, j=j, sim=fname), col)
                part = (j0(q, args.j0[i - 1]) * j0(q, args.j0[j - 1]))[:, None] * s
                tot = part if tot is None else tot + part
        return q, nq, e, tot
    q, nq, e, s = read_powder(fname, col)
    if args.j0:
        s = (j0(q, args.j0[0]) ** 2)[:, None] * s
    return q, nq, e, s


def read_exp(fname):
    """Experimental long-format grid -> (Q, E, I[iQ, iE], dI or None)."""
    d = read_table(fname)
    q = np.unique(d[:, 0])
    e = np.unique(d[:, 1])
    s = np.full((len(q), len(e)), np.nan)
    ds = None if d.shape[1] < 4 else np.full_like(s, np.nan)
    iq = np.searchsorted(q, d[:, 0])
    ie = np.searchsorted(e, d[:, 1])
    s[iq, ie] = d[:, 2]
    if ds is not None:
        ds[iq, ie] = d[:, 3]
    return q, e, s, ds


# ------------------------------------------------------------------------- processing
def rebin_q(q, w, s, edges):
    """Weighted average of the rows of s into |Q| bins with the given edges."""
    out = np.full((len(edges) - 1, s.shape[1]), np.nan)
    for k in range(len(edges) - 1):
        sel = (q >= edges[k]) & (q < edges[k + 1]) & (w > 0)
        if sel.any():
            out[k] = np.nansum(w[sel, None] * s[sel], 0) / w[sel].sum()
    return out


def mean_q(q, w, edges):
    """Weighted mean |Q| of each bin (nan for empty bins)."""
    out = np.full(len(edges) - 1, np.nan)
    for k in range(len(edges) - 1):
        sel = (q >= edges[k]) & (q < edges[k + 1]) & (w > 0)
        if sel.any():
            out[k] = np.sum(w[sel] * q[sel]) / w[sel].sum()
    return out


def rebin_err(q, ds, edges):
    """Standard error of the bin averages of rebin_q (unit weights)."""
    n = np.array([((q >= lo) & (q < hi)).sum() for lo, hi in zip(edges[:-1], edges[1:])])
    return np.sqrt(rebin_q(q, np.ones_like(q), ds ** 2, edges) / np.maximum(n, 1)[:, None])


def detailed_balance(e, temp):
    """Harmonic quantum correction of a classical spectrum, E > 0 = energy loss."""
    x = e / (KB_MEV * temp)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        f = np.where(np.abs(x) > 1e-12, x / -np.expm1(-x), 1.0)
    return f


def convolve_e(e, s, fwhm, temp):
    """Symmetric extension to E < 0, detailed balance, Gaussian convolution; E >= 0 kept."""
    de = e[1] - e[0]
    ef = np.concatenate([-e[:0:-1], e])
    sf = np.concatenate([s[:, :0:-1], s], axis=1)
    if temp:
        sf = sf * detailed_balance(ef, temp)[None, :]
    if fwhm > 0:
        sig = fwhm * FWHM2SIG / de
        k = np.arange(-int(np.ceil(5 * sig)), int(np.ceil(5 * sig)) + 1)
        g = np.exp(-0.5 * (k / sig) ** 2)
        g /= g.sum()
        sf = np.array([np.convolve(np.nan_to_num(row), g, mode='same') for row in sf])
    return sf[:, len(e) - 1:]


def fit_lorentzian(e, y, dy, sigma, emin, emax):
    """Fit A*Voigt(E; sigma, Gamma) + B on emin <= E <= emax; returns Gamma, dGamma, A."""
    sel = (e >= emin) & (e <= emax) & np.isfinite(y)
    if dy is not None:
        sel &= np.isfinite(dy) & (dy > 0)
    if sel.sum() < 5 or np.nanmax(y[sel]) <= 0:
        return np.nan, np.nan, np.nan
    x, yy = e[sel], y[sel]
    model = lambda E, A, G, B: A * voigt_profile(E, sigma, G) + B
    g0 = max(x[np.argmin(np.abs(yy - 0.5 * yy.max()))], 2 * (x[1] - x[0]))
    a0 = yy.max() * np.pi * g0
    try:
        p, c = curve_fit(model, x, yy, p0=[a0, g0, 0.0],
                         sigma=None if dy is None else dy[sel],
                         bounds=([0, 1e-6, -np.inf], [np.inf, 100 * emax, np.inf]), maxfev=20000)
    except (RuntimeError, ValueError):
        return np.nan, np.nan, np.nan
    return p[1], np.sqrt(c[1, 1]) if np.isfinite(c[1, 1]) else np.nan, p[0]


def power_law(q, g):
    """Gamma = A Q^z fitted in log-log; returns A, z (nan if too few points)."""
    ok = np.isfinite(g) & (g > 0)
    if ok.sum() < 3:
        return np.nan, np.nan
    z, la = np.polyfit(np.log(q[ok]), np.log(g[ok]), 1)
    return np.exp(la), z


# ------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sim', nargs='+', required=True, help='simulated powder files (or names for --proj)')
    ap.add_argument('--label', nargs='+', help='labels, one per --sim')
    ap.add_argument('--temp', nargs='+', type=float, help='temperatures (K) for detailed balance, one per --sim')
    ap.add_argument('--exp', nargs='+', help='experimental files, one per --sim (optional)')
    ap.add_argument('--column', type=int, default=8, help='S column of the powder file, 1-based (8 = S_perp)')
    ap.add_argument('--proj', help="projected file pattern, e.g. 'run/sqw_proj_powder.{i}.{j}.FeMnPSi0.out'; "
                                   "{sim} is replaced by the --sim entry")
    ap.add_argument('--j0', nargs='+', type=lambda t: [float(v) for v in t.split(',')],
                    help='<j0> coefficients A,a,B,b,C,c,D per group (one set: applied to the total)')
    ap.add_argument('--qbins', nargs=3, type=float, metavar=('QMIN', 'QMAX', 'DQ'), required=True)
    ap.add_argument('--emax', type=float, required=True, help='upper energy of the fit and plots (meV)')
    ap.add_argument('--res-fwhm', type=float, default=0.0, help='instrumental resolution FWHM (meV)')
    ap.add_argument('--window-fwhm', type=float, default=-1.0,
                    help='sampling-window FWHM of the simulation (meV); default 1.44 x energy step')
    ap.add_argument('--mask', type=float, default=-1.0,
                    help='fit only E >= mask (meV); default = resolution FWHM (the elastic line)')
    ap.add_argument('--out', default='qens', help='output prefix')
    ap.add_argument('--no-plot', action='store_true')
    args = ap.parse_args()

    nsim = len(args.sim)
    labels = args.label or [f'sim{k + 1}' for k in range(nsim)]
    temps = args.temp or [None] * nsim
    exps = args.exp or [None] * nsim
    if not (len(labels) == len(temps) == len(exps) == nsim):
        sys.exit('--label, --temp and --exp need one entry per --sim')
    j0_ok = args.j0 is None or all(len(c) == 7 for c in args.j0)
    if not j0_ok:
        sys.exit('--j0 needs 7 comma-separated coefficients per group')

    qmin, qmax, dq = args.qbins
    edges = np.arange(qmin, qmax + 0.5 * dq, dq)
    qc = 0.5 * (edges[1:] + edges[:-1])
    mask = args.mask if args.mask >= 0 else args.res_fwhm

    results = []
    for k in range(nsim):
        q, nq, e, s = read_sim(args.sim[k], args)
        sb = rebin_q(q, nq, s, edges)
        sb = convolve_e(e, sb, args.res_fwhm, temps[k])
        de = e[1] - e[0]
        wfw = args.window_fwhm if args.window_fwhm >= 0 else 1.44 * de
        sig_sim = np.hypot(args.res_fwhm, wfw) * FWHM2SIG
        res = {'label': labels[k], 'e': e, 's': sb, 'gs': [], 'is': [], 'qm': mean_q(q, nq, edges)}
        for row in sb:
            g, dg, a = fit_lorentzian(e, row, None, sig_sim, max(mask, de), args.emax)
            res['gs'].append((g, dg))
            res['is'].append(a)
        if exps[k]:
            xq, xe, xs, xds = read_exp(exps[k])
            w = np.ones_like(xq)
            res['xe'] = xe
            res['qmx'] = mean_q(xq, w, edges)
            res['xs'] = rebin_q(xq, w, xs, edges)
            res['xds'] = None if xds is None else rebin_err(xq, xds, edges)
            sig_exp = args.res_fwhm * FWHM2SIG
            res['gx'], res['ix'] = [], []
            for i, row in enumerate(res['xs']):
                g, dg, a = fit_lorentzian(xe, row, None if res['xds'] is None else res['xds'][i],
                                          max(sig_exp, 1e-9), max(mask, 1e-9), args.emax)
                res['gx'].append((g, dg))
                res['ix'].append(a)
        results.append(res)

    # Table
    with open(f'{args.out}_gamma.dat', 'w') as f:
        f.write('# Quasi-elastic Lorentzian fits: Gamma = HWHM (meV), I = integrated intensity\n')
        f.write(f'# resolution FWHM {args.res_fwhm} meV, fit range {mask} - {args.emax} meV\n')
        for r in results:
            gs = np.array([g for g, _ in r['gs']])
            A, z = power_law(r['qm'], gs)
            f.write(f'# {r["label"]}: simulation Gamma = {A:.4g} Q^{z:.3f}')
            if 'gx' in r:
                Ax, zx = power_law(r['qmx'], np.array([g for g, _ in r['gx']]))
                f.write(f';  experiment Gamma = {Ax:.4g} Q^{zx:.3f}')
            f.write('\n# Q_bin   <Q>_sim   Gamma_sim   dGamma_sim    I_sim')
            f.write('       <Q>_exp   Gamma_exp   dGamma_exp    I_exp\n' if 'gx' in r else '\n')
            for i, qv in enumerate(qc):
                (g, dg), a = r['gs'][i], r['is'][i]
                f.write(f'{qv:8.4f} {r["qm"][i]:8.4f} {g:12.5e} {dg:12.5e} {a:12.5e}')
                if 'gx' in r:
                    (gx, dgx), ax = r['gx'][i], r['ix'][i]
                    f.write(f' {r["qmx"][i]:8.4f} {gx:12.5e} {dgx:12.5e} {ax:12.5e}')
                f.write('\n')
            f.write('\n\n')
    print(f'Wrote {args.out}_gamma.dat')
    if args.no_plot:
        return

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    # Maps: E horizontal, Q vertical, as in the usual QENS figures
    ncol = 2 if any('xs' in r for r in results) else 1
    fig, axs = plt.subplots(nsim, ncol, figsize=(4.5 * ncol, 3.2 * nsim), squeeze=False)
    for k, r in enumerate(results):
        panels = [('sim', r['e'], r['s'])] + ([('exp', r['xe'], r['xs'])] if 'xs' in r else [])
        for c, (kind, e, s) in enumerate(panels):
            sel = e <= args.emax
            z = np.where(s[:, sel] > 0, s[:, sel], np.nan)
            ax = axs[k, c]
            m = ax.pcolormesh(e[sel], qc, z, shading='nearest', cmap='jet',
                              norm=LogNorm(np.nanpercentile(z, 2), np.nanmax(z)))
            fig.colorbar(m, ax=ax)
            ax.axvspan(0, mask, color='w', alpha=0.4, lw=0)
            ax.set_title(f'{r["label"]} ({kind})')
            ax.set_xlabel('E (meV)')
            ax.set_ylabel(r'$|Q|$ ($\AA^{-1}$)')
    fig.tight_layout()
    fig.savefig(f'{args.out}_maps.png', dpi=150)

    # Gamma(Q)
    fig, ax = plt.subplots(figsize=(5, 4))
    for k, r in enumerate(results):
        col = f'C{k}'
        g = np.array(r['gs'])
        ax.errorbar(r['qm'], g[:, 0], yerr=g[:, 1], fmt='o-', color=col, ms=3, label=f'{r["label"]} sim')
        if 'gx' in r:
            gx = np.array(r['gx'])
            ax.errorbar(r['qmx'], gx[:, 0], yerr=gx[:, 1], fmt='s', mfc='none', color=col, label=f'{r["label"]} exp')
    if not any(np.any(np.array(r['gs'])[:, 0] > 0) for r in results):
        print('WARNING: no successful Lorentzian fit (no quasi-elastic signal in the fit range?)', file=sys.stderr)
    else:
        ax.set_xscale('log')
        ax.set_yscale('log')
    ax.set_xlabel(r'$|Q|$ ($\AA^{-1}$)')
    ax.set_ylabel(r'$\Gamma$ (meV, HWHM)')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f'{args.out}_gamma.png', dpi=150)
    print(f'Wrote {args.out}_maps.png, {args.out}_gamma.png')


if __name__ == '__main__':
    main()
