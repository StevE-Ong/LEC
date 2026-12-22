#!/usr/bin/env python3
"""Draw the photon-energy grid of the spectrum table (docs figure
spectrum_grid.png).

Usage:
    lib/python/plot_spectrum_grid.py [--table TABLE/qed_table.dat]
                                     [-o docs/source/figures]

The cumulative spectra spec(m, n, k) of TABLE/qed_table.dat are stored at
the photon energy fractions xi_m with g(xi_m) = m/(ny - 1),
g(xi) = [xi^(1/3) + 1 - (1 - xi)^(1/3)]/2. The four panels show
(a) g(xi) and how the nodes xi_m follow from the uniform grid in g,
(b) the node spacing, (c) the cumulative photon number on the nodes for
three chi, (d) how radiation() (src/radiation.F90) fills one photon
energy bin from the nodes. xi_m is computed with the same bisection as
initialize_simulation (src/setup.F90).
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io
from lec_io import FIGURES, REPO


def read_spec(path):
    """spec[k, n, m] (C order) of the big-endian unformatted table."""
    raw = open(path, "rb").read()
    rec, i = [], 0
    while i < len(raw):
        n = int(np.frombuffer(raw[i:i + 4], ">i4")[0])
        rec.append(raw[i + 4:i + 4 + n])
        i += n + 8
    nchi, ny, _ = np.frombuffer(rec[0], ">i4")
    chi_min, chi_max = np.frombuffer(rec[1], ">f8")
    spec = np.frombuffer(rec[4], ">f8").reshape(4, nchi, ny)
    chi = chi_min * (chi_max / chi_min) ** (np.arange(nchi) / (nchi - 1))
    return chi, spec


def g(x):
    return 0.5 * (np.cbrt(x) + 1.0 - np.cbrt(1.0 - x))


def xi_nodes(ny):
    """xi with g(xi) = m/(ny - 1): bisection as in initialize_simulation."""
    gn = np.arange(ny) / (ny - 1)
    lo, hi = np.zeros(ny), np.ones(ny)
    # each pass halves [lo, hi] of the nodes not yet converged; a node stops
    # when hi - lo <= eps*hi (relative precision), as in LEC
    active = np.ones(ny, bool)
    active[[0, -1]] = False
    for _ in range(200):
        if not active.any():
            break
        mid = 0.5 * (lo + hi)
        below = g(mid) < gn
        lo = np.where(active & below, mid, lo)
        hi = np.where(active & ~below, mid, hi)
        active &= (hi - lo) > np.finfo(float).eps * hi
    x = 0.5 * (lo + hi)
    x[0], x[-1] = 0.0, 1.0
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--table", default=os.path.join(REPO, "TABLE", "qed_table.dat"))
    ap.add_argument("-o", "--outdir", default=FIGURES)
    args = ap.parse_args()

    chi, spec = read_spec(args.table)
    ny = spec.shape[2]
    xn = xi_nodes(ny)

    lec_io.use_style()
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.8))

    # (a) uniform grid in g -> nodes in xi, shown with 11 nodes
    a = ax[0, 0]
    xf = np.linspace(0.0, 1.0, 2001)
    a.plot(xf, g(xf), "k-", lw=1.2, label=r"$g(\xi)$")
    a.plot(xf, xf, ":", color="0.6", lw=0.8, label=r"$g = \xi$ (uniform $\xi$)")
    g11 = np.arange(11) / 10
    x11 = xi_nodes(11)
    for gi, xi in zip(g11, x11):
        a.plot([0, xi], [gi, gi], color="tab:blue", lw=0.5, ls="-")
        a.plot([xi, xi], [0, gi], color="tab:red", lw=0.5, ls="-")
    a.plot(np.zeros(11), g11, "o", color="tab:blue", ms=3, clip_on=False,
           label=r"$g_m = m/10$")
    a.plot(x11, np.zeros(11), "s", color="tab:red", ms=3, clip_on=False,
           label=r"nodes $\xi_m$")
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.set_xlabel(r"$\xi$")
    a.set_ylabel(r"$g$")
    a.set_title(r"(a) $\xi_m$ from a uniform grid in $g$ (11 nodes)", fontsize=7)
    a.legend(fontsize=5.5, loc=(0.42, 0.03))

    # (b) node spacing of the table
    a = ax[0, 1]
    a.semilogy(np.arange(ny - 1), np.diff(xn), "-", color="tab:red", lw=1,
               label=rf"$\xi_{{m+1}}-\xi_m$, {ny} nodes")
    a.axhline(1 / (ny - 1), color="tab:blue", ls="--", lw=1,
              label=rf"uniform $\xi$, {ny} nodes")
    a.set_xlim(0, ny - 1)
    a.set_xlabel(r"node $m$")
    a.set_ylabel(r"$\Delta\xi$")
    a.set_title(r"(b) node spacing: fine at $\xi\to 0$ and $\xi\to 1$", fontsize=7)
    a.legend(fontsize=5.5, loc="lower center")

    # (c) cumulative photon number on the nodes: ~ xi^(1/3) at small xi
    a = ax[1, 0]
    for c, col, ls in [(0.01, "tab:blue", "-"), (1.0, "tab:orange", "--"),
                       (100.0, "tab:green", "-.")]:
        n = int(np.argmin(abs(chi - c)))
        cn = spec[0, n] / spec[0, n, -1]
        a.loglog(xn[1:], cn[1:], color=col, ls=ls, lw=1, label=rf"$\chi_e={c:g}$")
        a.plot(xn[1::48], cn[1::48], "o", color=col, ms=2)
    xr = np.array([1e-9, 1e-4])
    a.loglog(xr, 0.5 * (xr / 1e-4) ** (1 / 3) * 0.11, "k:", lw=0.8,
             label=r"$\propto \xi^{1/3}$")
    a.set_xlim(1e-9, 1)
    a.set_ylim(1e-4, 1.5)
    a.set_xlabel(r"$\xi$")
    a.set_ylabel(r"$C_N(\xi)/C_N(1)$")
    a.set_title(r"(c) cumulative photon number (every 48th node marked)",
                fontsize=7)
    a.legend(fontsize=5.5, loc="lower right")

    # (d) one photon energy bin
    a = ax[1, 1]
    n = int(np.argmin(abs(chi - 1.0)))
    C = spec[1, n]
    sel = (xn > 0.296) & (xn < 0.318)
    a.plot(xn[sel], C[sel], "ko-", ms=3, lw=0.8,
           label=r"nodes, linear in $\xi$ between them")
    xa, xb = 0.3005, 0.3125
    ca, cb = np.interp([xa, xb], xn, C)
    for e, ce, lab in [(xa, ca, r"$\xi_a$"), (xb, cb, r"$\xi_b$")]:
        a.axvline(e, color="tab:red", ls="--", lw=0.8)
        a.plot(e, ce, "D", color="tab:red", ms=4)
        a.annotate(lab, (e, C[sel].min()), xytext=(3, 2),
                   textcoords="offset points", color="tab:red", fontsize=7)
    xr = 0.316
    a.hlines([ca, cb], [xa, xb], xr, color="tab:red", lw=0.5, ls=":")
    a.annotate("", xy=(xr, cb), xytext=(xr, ca),
               arrowprops=dict(arrowstyle="<->", color="tab:red", lw=1))
    a.text(xr + 0.0004, 0.5 * (ca + cb), "energy in\nthe bin\n"
           r"$C_E(\xi_b)-C_E(\xi_a)$", color="tab:red", fontsize=6, va="center")
    a.set_xlim(0.296, 0.327)
    a.set_xlabel(r"$\xi$")
    a.set_ylabel(r"$C_E(\xi)$, $\chi_e = 1$")
    a.set_title(r"(d) one bin $[\xi_a, \xi_b]$ of the photon spectrum", fontsize=7)
    a.legend(fontsize=5.5, loc="upper left")

    fig.tight_layout()
    lec_io.save(fig, args.outdir, "spectrum_grid.png", dpi=300)


if __name__ == "__main__":
    main()
