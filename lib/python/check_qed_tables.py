#!/usr/bin/env python3
"""Check the QED tables and the way LEC interpolates them against the exact
synchrotron (constant-crossed-field) rates.

Usage:
    lib/python/check_qed_tables.py [--vac TABLE/vac11.dat]
                                   [--sampling TABLE/qed_sampling.dat]
                                   [--every 10] [-o check_qed_tables.png]

Spectrum (ELI-NP/modifiedBessel, modifiedBessel.ipynb), in units of
alpha m c^2 / (sqrt(3) pi hbar gamma):

    f(xi,chi) = (1 - xi + 1/(1 - xi)) K_{2/3}(d) - int_d^inf K_{1/3}(s) ds,
    d = 2 xi / (3 chi (1 - xi));   W = int_0^1 f dxi,   P = int_0^1 xi f dxi.

TABLE/vac11.dat: the differential arrays diffR(i,k) = f(xi_i, chi) with
xi_i = (i - 0.5)/3000 are on chi = 1e-3 exp(we0 (k - 1)); the totals
totalR (P), totalS (W), totalC (classical P), totalT (classical W) are on
chi = 1e-3 exp(we0 (k - 2)), k = 2..200 (k = 1 unused), we0 = ln(1e6)/199.

TABLE/qed_sampling.dat (make_qed_sampling_table.py): W and the inverse CDF
of xi on chi_n = 1e-3 exp(we0 n), n = 0..199.

For chi on the table grid and halfway between grid points this prints,
against scipy:
    totalS/W, totalR/P    vac11 totals (correct alignment)
    W_lec/W               rate used by phemit (ln-chi interpolation of the
                          sampling table)
    <xi>_lec/<xi>         mean photon energy fraction that qmemit samples
                          (same interpolation, over u in (0,1)), over P/W
    P_lec/P               W_lec <xi>_lec / P: radiated power, Stochastic
    g_lec/g               g(chi) of the QED-assisted pushers (linear
                          interpolation of totalR/totalC in ln chi)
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


def read_vac(path):
    r1, r2 = read_records(path)
    totalr, totalc, totals, totalt = np.frombuffer(r1, ">f8").reshape(4, 200)
    diffc, diffq, diffd, diffr = (a.T for a in np.frombuffer(r2, ">f8").reshape(4, 200, 3002))
    return dict(totalr=totalr, totalc=totalc, totals=totals, totalt=totalt, diffr=diffr)


def read_sampling(path):
    r0, r1, r2 = read_records(path)
    nchi, nu = np.frombuffer(r0, ">i4")
    w = np.frombuffer(r1, ">f8")
    s = np.frombuffer(r2, ">f8").reshape(nchi, nu)
    return w, s


def k13(x):
    return integrate.quad(lambda s: special.kv(1/3, s), x, np.inf, limit=200)[0]


def f_qed(xi, chi):
    d = (2/3) * xi / ((1 - xi) * chi)
    return (1 - xi + 1/(1 - xi)) * special.kv(2/3, d) - k13(d)


BREAKS = [1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.9, 0.99]


def exact_w_p(chi):
    w = integrate.quad(lambda x: f_qed(x, chi), 0, 1, limit=500, points=BREAKS)[0]
    p = integrate.quad(lambda x: x * f_qed(x, chi), 0, 1, limit=500, points=BREAKS)[0]
    return w, p


def exact_g(chi):
    coef = 9 * np.sqrt(3) / (8 * np.pi)
    return coef * integrate.quad(
        lambda u: 2*u**2*special.kv(5/3, u)/(2 + 3*chi*u)**2
        + 36*chi**2*u**3*special.kv(2/3, u)/(2 + 3*chi*u)**4,
        0, np.inf, limit=300)[0]


def chi_index(chi, nmax):
    """n, frac with chi = 1e-3 exp(we0 (n + frac)), as chi_index in LEC."""
    a = np.log(chi * 1000.0) / WE0
    n = min(int(a), nmax - 1)
    return n, a - n


def lec_rate(w, chi):
    n, f = chi_index(chi, len(w) - 1)
    return np.exp((1 - f) * np.log(w[n]) + f * np.log(w[n + 1]))


def lec_mean_xi(s, chi):
    """Mean xi of qmemit: u uniform, t = 1 - (1 - u)^(1/4), linear in t
    within a column, linear in ln chi between columns, xi = s^3."""
    n, f = chi_index(chi, s.shape[0] - 1)
    nu = s.shape[1]
    u = (np.arange(200000) + 0.5) / 200000        # midpoint rule in u
    t = 1 - (1 - u)**0.25
    pos = t * (nu - 1)
    m = np.minimum(pos.astype(int), nu - 2)
    g = pos - m
    col = lambda k: s[k, m] + g * (s[k, m + 1] - s[k, m])
    sv = (1 - f) * col(n) + f * col(n + 1)
    return np.mean(sv**3)


def lec_g(vac, chi):
    g = vac["totalr"] / np.where(vac["totalc"] > 0, vac["totalc"], 1)
    n, f = chi_index(chi, 198)          # totals: index n + 1 (0-based) <-> chi_n
    return g[n + 1] + f * (g[n + 2] - g[n + 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--vac", default=os.path.join(lec_io.REPO, "TABLE", "vac11.dat"))
    ap.add_argument("--sampling", default=os.path.join(lec_io.REPO, "TABLE", "qed_sampling.dat"))
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("-o", "--output", default="check_qed_tables.png")
    args = ap.parse_args()
    vac = read_vac(args.vac)
    w, s = read_sampling(args.sampling)

    print("     chi    totalS/W totalR/P  W_lec/W  <xi>_lec/<xi>  P_lec/P   g_lec/g")
    rows = []
    for n in range(1, 198, args.every):
        for half in (0.0, 0.5):
            chi = 1e-3 * np.exp(WE0 * (n + half))
            W, P = exact_w_p(chi)
            if half == 0.0:
                ts, tr = vac["totals"][n + 1] / W, vac["totalr"][n + 1] / P
            else:
                ts = tr = np.nan
            wl = lec_rate(w, chi)
            xl = lec_mean_xi(s, chi)
            row = (chi, ts, tr, wl / W, xl / (P / W), wl * xl / P, lec_g(vac, chi) / exact_g(chi))
            rows.append(row)
            print("%10.3e %8.5f %8.5f %8.5f %13.5f %8.5f %9.5f" % row)

    rows = np.array(rows)
    lec_io.use_style()
    fig, ax = plt.subplots()
    labels = [r"$W_\mathrm{LEC}/W$", r"$\langle\xi\rangle_\mathrm{LEC}/\langle\xi\rangle$",
              r"$P_\mathrm{LEC}/P$", r"$g_\mathrm{LEC}/g$"]
    for col, label in zip([3, 4, 5, 6], labels):
        ax.plot(rows[:, 0], rows[:, col], label=label)
    ax.axhline(1.0, color="gray", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_e$")
    ax.set_ylabel("LEC / exact")
    ax.legend()
    fig.savefig(args.output, dpi=600, bbox_inches="tight")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
