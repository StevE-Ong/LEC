#!/usr/bin/env python3
"""Build TABLE/qed_table.dat, the single QED table of LEC.

Usage:
    lib/python/make_qed_table.py [-o TABLE/qed_table.dat] [--ny 1024] [--nu 1024]

Photon emission of an electron in a locally constant field (nonlinear
Compton scattering), as in ELI-NP/modifiedBessel. In units of
alpha m c^2 / (sqrt(3) pi hbar gamma) the emission rate per unit energy
fraction xi = hbar omega / (gamma m c^2) is

    quantum:    f(xi,chi) = (1 - xi + 1/(1 - xi)) K_{2/3}(d) - int_d^inf K_{1/3}(s) ds,
                d = 2 xi / (3 chi (1 - xi)),           0 < xi < 1
    classical:  f_C(xi,chi) = 2 K_{2/3}(d_C) - int_{d_C}^inf K_{1/3}(s) ds,
                d_C = 2 xi / (3 chi),                  0 < xi < infinity

with W = int f dxi (photon rate) and P = int xi f dxi (radiated power).
The classical power is P_C = (9 chi^2/4) [2 G(2/3) G(4/3) - G(4/3) G(5/3)]
(G = Gamma function), over all xi.

Everything is tabulated on chi_n = 1e-3 exp(we0 n), n = 0..nchi-1,
we0 = ln(1e6)/199 (1e-3 <= chi <= 1e3):

    W(n)          quantum emission rate W(chi_n)        (Stochastic: emit if r < W dt)
    q(n)          P(chi_n)/P_C(chi_n), the quantum reduction of the radiated power
                  (QED-assisted Sokolov / Landau-Lifshitz)
    spec(m,n,k)   cumulative spectra for the photon spectrum phtne of the
                  deterministic pushers, at xi_m with grid coordinate
                  g(xi_m) = m/(ny - 1), g(xi) = [xi^(1/3) + 1 - (1 - xi)^(1/3)]/2
                  (dense near xi = 0 and near xi = 1):
                    k = 1  int_0^xi f   dxi / P       quantum, photons
                    k = 2  int_0^xi xi f dxi / P      quantum, energy (1 at xi = 1)
                    k = 3  int_0^xi f_C   dxi / P_C   classical, photons
                    k = 4  int_0^xi xi f_C dxi / P_C  classical, energy
                  The classical spectrum is cut at xi = 1, so k = 4 ends below 1
                  when chi is not small (classical photons above the electron
                  energy are dropped from phtne).
    s(m,n)        xi^(1/3) at cumulative probability u_m = 1 - (1 - t_m)^4,
                  t_m = m/(nu - 1): the inverse cumulative distribution of the
                  quantum spectrum (Stochastic photon energy, int_0^xi f = r' W)

File: big-endian Fortran sequential unformatted, read by
initialize_simulation (src/setup.F90):
    (nchi, ny, nu)          int32
    (chi_min, chi_max)      float64
    W(nchi)                 float64
    q(nchi)                 float64
    spec(ny, nchi, 4)       float64, Fortran order (m fastest)
    s(nu, nchi)             float64, Fortran order (m fastest)

Takes a few minutes.
"""
import argparse
import os

import numpy as np
from scipy import integrate, interpolate, special

import lec_io

NCHI = 200
CHI_MIN, CHI_MAX = 1e-3, 1e3
WE0 = np.log(CHI_MAX / CHI_MIN) / (NCHI - 1)
CHI = CHI_MIN * np.exp(WE0 * np.arange(NCHI))

# classical power over all xi, in the units above
PC_COEF = 2.25 * (2*special.gamma(2/3)*special.gamma(4/3)
                  - special.gamma(4/3)*special.gamma(5/3))


def k13_tail():
    """G(x) = int_x^inf K_{1/3}(s) ds as a spline in ln x (ln G)."""
    x = np.logspace(-12, np.log10(300.0), 4000)   # G(300) ~ 1e-131; beyond: 0
    g = np.array([integrate.quad(lambda s: special.kv(1/3, s), xi, np.inf,
                                 limit=200, epsabs=0, epsrel=1e-12)[0] for xi in x])
    spl = interpolate.CubicSpline(np.log(x), np.log(g))
    g0 = np.pi / np.sqrt(3.0)            # G(0)

    def G(d):
        d = np.asarray(d, dtype=float)
        out = np.empty_like(d)
        small, big = d < x[0], d > x[-1]
        mid = ~(small | big)
        out[mid] = np.exp(spl(np.log(d[mid])))
        out[small] = g0
        out[big] = 0.0
        return out
    return G


def spectrum(xi, chi, G):
    d = (2.0/3.0) * xi / (chi * (1.0 - xi))
    with np.errstate(over="ignore", under="ignore"):
        k23 = special.kv(2/3, d)
    return (1.0 - xi + 1.0/(1.0 - xi)) * k23 - G(d)


def spectrum_classical(xi, chi, G):
    d = (2.0/3.0) * xi / chi
    with np.errstate(over="ignore", under="ignore"):
        k23 = special.kv(2/3, d)
    return 2.0 * k23 - G(d)


def column(chi, G, ny=200001):
    """Cumulative distribution of xi for one chi, in y = xi^(1/3):
    int f dxi = int 3 y^2 f(y^3) dy, finite at y = 0. (Sampling table.)"""
    y = np.linspace(0.0, 1.0 - 1e-12, ny)
    xi = y**3
    h = np.zeros_like(y)
    pos = xi > 0
    h[pos] = 3.0 * y[pos]**2 * spectrum(xi[pos], chi, G)
    h[0] = h[1]                          # finite at y = 0: f ~ xi^(-2/3) = y^(-2)
    cdf = integrate.cumulative_trapezoid(h, y, initial=0.0)
    return y, cdf


def grid_coord(xi):
    """g(xi) = [xi^(1/3) + 1 - (1 - xi)^(1/3)]/2, as in radiation.F90."""
    return 0.5 * (np.cbrt(xi) + 1.0 - np.cbrt(1.0 - xi))


def fine_xi(n=200001):
    """xi points dense at both ends (uniform in xi^(1/3) and in (1-xi)^(1/3))."""
    a = np.linspace(0.0, 1.0, n)
    xi = np.unique(np.concatenate((a**3, 1.0 - a**3)))
    return xi[(xi > 0.0) & (xi < 1.0)]


def cumulative(f, xi):
    """int_0^xi f and int_0^xi xi f on the points xi (> 0, sorted). The first
    interval uses f ~ A xi^(-2/3) (soft-photon limit), the rest trapezoids."""
    a = f[0] * xi[0]**(2/3)
    n0, e0 = 3*a*xi[0]**(1/3), 0.75*a*xi[0]**(4/3)
    n = n0 + integrate.cumulative_trapezoid(f, xi, initial=0.0)
    e = e0 + integrate.cumulative_trapezoid(xi*f, xi, initial=0.0)
    return n, e


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-o", "--output",
                    default=os.path.join(lec_io.REPO, "TABLE", "qed_table.dat"))
    ap.add_argument("--ny", type=int, default=1024)
    ap.add_argument("--nu", type=int, default=1024)
    args = ap.parse_args()

    G = k13_tail()
    t = np.linspace(0.0, 1.0, args.nu)
    u = 1.0 - (1.0 - t)**4
    W = np.empty(NCHI)
    S = np.empty((NCHI, args.nu))
    Q = np.empty(NCHI)
    SPEC = np.empty((4, NCHI, args.ny))

    xf = fine_xi()
    gf = grid_coord(xf)
    # xi at the table nodes g = m/(ny-1); the end points are 0 and 1
    xg = np.interp(np.linspace(0.0, 1.0, args.ny), gf, xf)
    xg[0], xg[-1] = 0.0, 1.0

    def at_nodes(c, total):
        out = np.interp(xg, xf, c)
        out[0], out[-1] = 0.0, total
        return out

    for n, chi in enumerate(CHI):
        # sampling records
        y, cdf = column(chi, G)
        W[n] = cdf[-1]
        c = cdf / cdf[-1]
        keep = np.concatenate(([True], np.diff(c) > 0))
        S[n] = np.interp(u, c[keep], y[keep])
        S[n, 0] = 0.0

        # power and cumulative spectra
        nq, eq = cumulative(spectrum(xf, chi, G), xf)
        nc, ec = cumulative(spectrum_classical(xf, chi, G), xf)
        P = eq[-1]
        PC = PC_COEF * chi**2
        Q[n] = P / PC
        SPEC[0, n] = at_nodes(nq / P, nq[-1] / P)
        SPEC[1, n] = at_nodes(eq / P, 1.0)
        SPEC[2, n] = at_nodes(nc / PC, nc[-1] / PC)
        SPEC[3, n] = at_nodes(ec / PC, ec[-1] / PC)
        if n % 20 == 0:
            print(f"n = {n:3d}  chi = {chi:9.3e}  W = {W[n]:.6e}  q = {Q[n]:.6f}")

    with open(args.output, "wb") as f:
        def rec(a):
            b = np.ascontiguousarray(a).tobytes()
            m = np.array([len(b)], ">i4").tobytes()
            f.write(m + b + m)
        rec(np.array([NCHI, args.ny, args.nu], ">i4"))
        rec(np.array([CHI_MIN, CHI_MAX], ">f8"))
        rec(W.astype(">f8"))
        rec(Q.astype(">f8"))
        rec(SPEC.astype(">f8"))   # C order (k, n, m) = Fortran spec(m, n, k)
        rec(S.astype(">f8"))      # C order (n, m)    = Fortran s(m, n)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
