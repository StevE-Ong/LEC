#!/usr/bin/env python3
"""Plot the Gaunt factor q(chi_e) and the radiated power against chi_e.

Usage:
    lib/python/plot_qfactor.py [--table TABLE/qed_table.dat] [-o docs/source/figures]

q(chi_e) is read from the QED table (the values the Sokolov / Landau-Lifshitz
kernels interpolate). The radiated powers are
    P_C = (2/3) alpha (m c^2)^2 / hbar chi^2    (classical)
    P_Q = q(chi) P_C                            (quantum)
The two asymptotic forms of q are drawn for comparison:
    q(chi_e << 1) ~ 1 - (55/16) sqrt(3) chi + 48 chi^2
    q(chi_e >> 1) ~ (48/243) Gamma(2/3) 3^(2/3) chi^(-4/3)
                    [1 - 81/(16 Gamma(2/3)) (3 chi)^(-2/3)]
Writes qchi.png.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma

import lec_io
from check_qed_tables import read_table
from lec_io import FIGURES

ALPHA = 1 / 137.035999084       # CODATA 2018, as alpha_inv in LEC
MC2_J = 8.1871057769e-14        # m c^2 [J]
HBAR = 1.054571817e-34          # [J s]


def q_small(x):
    return 1 - (55/16)*np.sqrt(3)*x + 48*x**2


def q_large(y):
    g = gamma(2/3)
    return (48/243)*g*3**(2/3)*y**(-4/3)*(1 - 81/(16*g)*(3*y)**(-2/3))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--table", default=os.path.join(lec_io.REPO, "TABLE", "qed_table.dat"))
    ap.add_argument("-o", "--outdir", default=FIGURES)
    args = ap.parse_args()

    lec_io.use_style()

    t = read_table(args.table)
    q = t["q"]
    chi = 1e-3*np.exp(np.log(1e6)/(len(q) - 1)*np.arange(len(q)))
    pc = (2/3)*ALPHA*MC2_J**2/HBAR*chi**2
    pq = q*pc

    x = np.arange(0.001, 10, 0.001)
    y = np.arange(0.1, 100, 0.001)

    fig, ax = plt.subplots()
    ax.plot(x, q_small(x), "b", ls="--")
    ax.plot(y, q_large(y), "g", ls="-.")
    ax.plot(chi, q, color="black")
    ax.set_xlim(0.001, 100)
    ax.set_ylim(0.001, 3)
    ax.set_yscale("log")
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_e$")
    ax.set_ylabel(r"$q(\chi_e)$")

    ax2 = ax.twinx()
    ax2.plot(chi, pq, "-", color="red", label="$P_Q$")
    ax2.plot(chi, pc, "--", color="red", label="$P_C$")
    ax2.set_ylim(1, 1e7)
    ax2.set_yscale("log")
    ax2.set_ylabel(r"$P_\mathrm{rad}$ (W)", color="red")
    ax2.tick_params(axis="y", labelcolor="red")
    ax2.tick_params(which="major", color="red")
    ax2.tick_params(which="minor", color="red")
    ax2.spines["right"].set_color("red")

    lec_io.save(fig, args.outdir, "qchi.png")


if __name__ == "__main__":
    main()
