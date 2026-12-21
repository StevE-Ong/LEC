#!/usr/bin/env python3
"""Check TABLE/qed_table.dat and the way LEC interpolates it against the
exact synchrotron (locally constant field) rates.

Usage:
    lib/python/check_qed_tables.py [--table TABLE/qed_table.dat]
                                   [--every 10] [-o check_qed_tables.png]

Spectrum (ELI-NP/modifiedBessel), in units of alpha m c^2 / (sqrt(3) pi hbar gamma):

    f(xi,chi) = (1 - xi + 1/(1 - xi)) K_{2/3}(d) - int_d^inf K_{1/3}(s) ds,
    d = 2 xi / (3 chi (1 - xi));   W = int_0^1 f dxi,   P = int_0^1 xi f dxi.

The table (make_qed_table.py) is on chi_n = 1e-3 exp(we0 n), n = 0..199.
For chi on the grid and halfway between grid points this prints, against
scipy, the quantities LEC uses:

    W_lec/W         rate used by phemit (ln-chi interpolation of W)
    <xi>_lec/<xi>   mean photon energy fraction that qmemit samples
    P_lec/P         W_lec <xi>_lec / P: radiated power, Stochastic
    q_lec/q         q(chi) of the QED-assisted pushers (linear in ln chi)
    E(<x)/ex        energy below xi = x = min(chi, 0.5) in the spectrum
                    phtne (radiation in radiation.F90)
    N(<x)/ex        same for the number of photons
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, special

import lec_io

WE0 = np.log(1e6) / 199.0


def read_records(path):
    out = []
    with open(path, "rb") as f:
        while True:
            head = f.read(4)
            if not head:
                return out
            n = int(np.frombuffer(head, ">i4")[0])
            out.append(f.read(n))
            f.read(4)


def read_table(path):
    r = read_records(path)
    nchi, ny, nu = np.frombuffer(r[0], ">i4")
    return dict(chi_range=np.frombuffer(r[1], ">f8"),
                w=np.frombuffer(r[2], ">f8"),
                q=np.frombuffer(r[3], ">f8"),
                spec=np.frombuffer(r[4], ">f8").reshape(4, nchi, ny),
                s=np.frombuffer(r[5], ">f8").reshape(nchi, nu))


def k13(x):
    return integrate.quad(lambda s: special.kv(1/3, s), x, np.inf, limit=200)[0]


def f_qed(xi, chi):
    d = (2/3) * xi / ((1 - xi) * chi)
    return (1 - xi + 1/(1 - xi)) * special.kv(2/3, d) - k13(d)


BREAKS = [1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.9, 0.99]


def exact_int(chi, hi=1.0, weight=0):
    pts = [p for p in BREAKS if p < hi]
    return integrate.quad(lambda x: x**weight * f_qed(x, chi), 0, hi,
                          limit=500, points=pts)[0]


def exact_q(chi):
    """Independent formula for P/P_classical (Baier-Katkov)."""
    coef = 9 * np.sqrt(3) / (8 * np.pi)
    return coef * integrate.quad(
        lambda u: 2*u**2*special.kv(5/3, u)/(2 + 3*chi*u)**2
        + 36*chi**2*u**3*special.kv(2/3, u)/(2 + 3*chi*u)**4,
        0, np.inf, limit=300)[0]


def chi_index(chi, nmax=198):
    """n, frac with chi = 1e-3 exp(we0 (n + frac)), as chi_index in LEC."""
    a = min(max(np.log(chi * 1000.0) / WE0, 0.0), nmax + 1.0)
    n = min(int(a), nmax)
    return n, a - n


def lec_rate(t, chi):
    n, f = chi_index(chi)
    w = t["w"]
    return np.exp((1 - f) * np.log(w[n]) + f * np.log(w[n + 1]))


def lec_mean_xi(t, chi):
    """Mean xi of qmemit: u uniform, t = 1 - (1 - u)^(1/4), linear in t
    within a column, linear in ln chi between columns, xi = s^3."""
    s = t["s"]
    n, f = chi_index(chi)
    nu = s.shape[1]
    u = (np.arange(200000) + 0.5) / 200000        # midpoint rule in u
    tt = 1 - (1 - u)**0.25
    pos = tt * (nu - 1)
    m = np.minimum(pos.astype(int), nu - 2)
    g = pos - m
    col = lambda k: s[k, m] + g * (s[k, m + 1] - s[k, m])
    sv = (1 - f) * col(n) + f * col(n + 1)
    return np.mean(sv**3)


def lec_q(t, chi):
    n, f = chi_index(chi)
    return t["q"][n] + f * (t["q"][n + 1] - t["q"][n])


def xi_nodes(ny):
    """xi at the table nodes g(xi) = m/(ny-1), g = [xi^(1/3) + 1 -
    (1-xi)^(1/3)]/2, by bisection as in initialize_simulation."""
    g = np.arange(ny) / (ny - 1)

    def gmap(x):
        return 0.5 * (np.cbrt(x) + 1 - np.cbrt(1 - x))

    lo, hi = np.zeros(ny), np.ones(ny)
    # each pass halves [lo, hi] of the nodes not yet converged; a node stops
    # when hi - lo <= eps*hi (relative precision), as in LEC
    active = np.ones(ny, bool)
    active[[0, -1]] = False
    for _ in range(200):
        if not active.any():
            break
        mid = 0.5 * (lo + hi)
        below = gmap(mid) < g
        lo = np.where(active & below, mid, lo)
        hi = np.where(active & ~below, mid, hi)
        active &= (hi - lo) > np.finfo(float).eps * hi
    xn = 0.5 * (lo + hi)
    xn[0], xn[-1] = 0.0, 1.0
    return xn


def lec_spec(t, x, chi, k=0):
    """phtne of radiation.F90: (photons, energy) below x, per P, linear
    in xi between the table nodes."""
    spec = t["spec"]
    ny = spec.shape[2]
    if "xi_node" not in t:
        t["xi_node"] = xi_nodes(ny)
    xn = t["xi_node"]
    n, f = chi_index(chi)
    x = min(max(x, 0.0), 1.0)
    m = min(int(np.searchsorted(xn, x, side="right")) - 1, ny - 2)
    h = (x - xn[m]) / (xn[m + 1] - xn[m])
    val = []
    for kk in (k, k + 1):
        lo = spec[kk, n, m] + h * (spec[kk, n, m + 1] - spec[kk, n, m])
        hi = spec[kk, n + 1, m] + h * (spec[kk, n + 1, m + 1] - spec[kk, n + 1, m])
        val.append((1 - f) * lo + f * hi)
    return val


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--table", default=os.path.join(lec_io.REPO, "TABLE", "qed_table.dat"))
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("-o", "--output", default="check_qed_tables.png")
    args = ap.parse_args()
    t = read_table(args.table)

    print("     chi    W_lec/W  <xi>_lec/<xi>  P_lec/P   q_lec/q   E(<x)/ex   N(<x)/ex")
    rows = []
    for n in range(0, 199, args.every):
        for half in (0.0, 0.5):
            chi = 1e-3 * np.exp(WE0 * (n + half))
            W, P = exact_int(chi, weight=0), exact_int(chi, weight=1)
            x = min(chi, 0.5)
            nb, eb = lec_spec(t, x, chi)
            row = (chi, lec_rate(t, chi) / W, lec_mean_xi(t, chi) / (P / W),
                   lec_rate(t, chi) * lec_mean_xi(t, chi) / P,
                   lec_q(t, chi) / exact_q(chi),
                   eb / (exact_int(chi, x, 1) / P), nb / (exact_int(chi, x, 0) / P))
            rows.append(row)
            print("%10.3e %8.5f %13.5f %8.5f %9.5f %10.5f %10.5f" % row)

    rows = np.array(rows)
    lec_io.use_style()
    fig, ax = plt.subplots()
    labels = [r"$W_\mathrm{LEC}/W$", r"$\langle\xi\rangle_\mathrm{LEC}/\langle\xi\rangle$",
              r"$P_\mathrm{LEC}/P$", r"$q_\mathrm{LEC}/q$",
              r"$E(\xi<x)$, phtne", r"$N(\xi<x)$, phtne"]
    for col, label in zip(range(1, 7), labels):
        ax.plot(rows[:, 0], rows[:, col], ls="-", label=label)
    ax.axhline(1.0, color="gray", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_e$")
    ax.set_ylabel("LEC / exact")
    ax.legend(fontsize=5)
    fig.savefig(args.output, dpi=600, bbox_inches="tight")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
