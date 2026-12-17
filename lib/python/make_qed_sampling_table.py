#!/usr/bin/env python3
"""Build TABLE/qed_sampling.dat, the photon-emission table of the Stochastic
pusher.

Usage:
    lib/python/make_qed_sampling_table.py [-o TABLE/qed_sampling.dat] [--nu 1024]

The Stochastic pusher follows Elkina et al., PRSTAB 14, 054401 (2011),
Sec. IV: a photon is emitted in a step when r < W(chi) dt, and its energy
fraction xi = hbar omega / (gamma m c^2) solves int_0^xi dW = r' W. The
spectrum is the one of ELI-NP/modifiedBessel (modifiedBessel.ipynb), in
units of alpha m c^2 / (sqrt(3) pi hbar gamma):

    dW/dxi = f(xi,chi) = (1 - xi + 1/(1 - xi)) K_{2/3}(d) - int_d^inf K_{1/3}(s) ds,
    d = 2 xi / (3 chi (1 - xi)),        W(chi) = int_0^1 f dxi.

The table holds, on the chi grid of TABLE/vac11.dat's differential
arrays, chi_n = 1e-3 exp(we0 n), n = 0..199, we0 = ln(1e6)/199:

    W(n)        the emission rate W(chi_n)
    s(m, n)     xi^(1/3) at cumulative probability u_m = 1 - (1 - t_m)^4,
                t_m = m/(nu - 1), m = 0..nu-1

xi^(1/3) is linear in u near u = 0 (dW/dxi ~ xi^(-2/3) for soft photons)
and the u grid is dense near u = 1 (the exponential hard tail), so linear
interpolation in t keeps the sampled spectrum accurate at every chi.

File: big-endian Fortran sequential unformatted, three records
    (nchi, nu)            int32
    W(nchi)               float64
    s(nu, nchi)           float64, Fortran order (m fastest)
read by initialize_simulation (setup.F90).
"""
import argparse
import os

import numpy as np
from scipy import integrate, interpolate, special

import lec_io

NCHI = 200
WE0 = np.log(1e6) / 199.0
CHI = 1e-3 * np.exp(WE0 * np.arange(NCHI))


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


def column(chi, G, ny=200001):
    """Cumulative distribution of xi for one chi, in y = xi^(1/3):
    int f dxi = int 3 y^2 f(y^3) dy, finite at y = 0."""
    # y up to 1 - tiny; the integrand vanishes at xi -> 1 for small chi and
    # stays finite for large chi
    y = np.linspace(0.0, 1.0 - 1e-12, ny)
    xi = y**3
    h = np.zeros_like(y)
    pos = xi > 0
    h[pos] = 3.0 * y[pos]**2 * spectrum(xi[pos], chi, G)
    h[0] = h[1]                          # finite at y = 0: f ~ xi^(-2/3) = y^(-2)
    cdf = integrate.cumulative_trapezoid(h, y, initial=0.0)
    return y, cdf


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-o", "--output",
                    default=os.path.join(lec_io.REPO, "TABLE", "qed_sampling.dat"))
    ap.add_argument("--nu", type=int, default=1024)
    args = ap.parse_args()

    G = k13_tail()
    t = np.linspace(0.0, 1.0, args.nu)
    u = 1.0 - (1.0 - t)**4
    W = np.empty(NCHI)
    S = np.empty((NCHI, args.nu))
    for n, chi in enumerate(CHI):
        y, cdf = column(chi, G)
        W[n] = cdf[-1]
        c = cdf / cdf[-1]
        # strictly increasing for np.interp: drop flat stretches (f = 0)
        keep = np.concatenate(([True], np.diff(c) > 0))
        S[n] = np.interp(u, c[keep], y[keep])
        S[n, 0] = 0.0
        if n % 20 == 0:
            print(f"n = {n:3d}  chi = {chi:9.3e}  W = {W[n]:.6e}")

    with open(args.output, "wb") as f:
        def rec(a):
            b = np.ascontiguousarray(a).tobytes()
            n = np.array([len(b)], ">i4").tobytes()
            f.write(n + b + n)
        rec(np.array([NCHI, args.nu], ">i4"))
        rec(W.astype(">f8"))
        rec(S.astype(">f8"))      # row n = column n in Fortran s(nu, nchi)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
