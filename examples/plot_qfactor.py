#!/usr/bin/env python3
"""Plot the Gaunt factor q(chi_e) and the radiated power against chi_e.

Usage:
    examples/plot_qfactor.py [-i examples/P_rad.dat] [-o docs/source/figures]

P_rad.dat columns: chi_e, P_Q [W], P_C [W], q(chi_e). The two asymptotic
forms are drawn for comparison:
    q(chi_e << 1) ~ 1 - (55/16) sqrt(3) chi + 48 chi^2
    q(chi_e >> 1) ~ (48/243) Gamma(2/3) chi^(-4/3)
                    [1 - 81/(16 Gamma(2/3)) (3 chi)^(-2/3)]
Writes qchi.png.
"""
import argparse
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import figformat

HERE = os.path.dirname(os.path.abspath(__file__))


def q_small(x):
    return 1 - (55/16)*np.sqrt(3)*x + 48*x**2


def q_large(y):
    return (48/243)*1.354*2.08*y**(-4/3)*(1 - (81/16)*0.73855*(3*y)**(-2/3))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-i", "--input", default=os.path.join(HERE, "P_rad.dat"))
    ap.add_argument("-o", "--outdir",
                    default=os.path.join(HERE, "..", "docs", "source", "figures"))
    args = ap.parse_args()

    fig_width, fig_height, params = figformat.figure_format(fig_width=3.4, fig_height=3.4)
    mpl.rcParams.update(params)

    x = np.arange(0.001, 10, 0.001)
    y = np.arange(0.1, 100, 0.001)
    xi, prad, pc, g = np.loadtxt(args.input, unpack=True, usecols=[0, 1, 2, 3])

    fig, ax = plt.subplots()
    ax.plot(x, q_small(x), "b", ls="--")
    ax.plot(y, q_large(y), "g", ls="-.")
    ax.plot(xi, g, color="black")
    ax.set_xlim(0.001, 100)
    ax.set_ylim(0.001, 3)
    ax.set_yscale("log")
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_e$")
    ax.set_ylabel(r"$q(\chi_e)$")
    ax.minorticks_on()

    ax2 = ax.twinx()
    ax2.plot(xi, prad, "-", color="red", label="$P_Q$")
    ax2.plot(xi, pc, "--", color="red", label="$P_C$")
    ax2.set_ylim(1, 1e7)
    ax2.set_yscale("log")
    ax2.set_ylabel(r"$P_\mathrm{rad}$ (W)", color="red")
    ax2.minorticks_on()
    ax2.tick_params(axis="y", labelcolor="red")
    ax2.tick_params(which="major", color="red")
    ax2.tick_params(which="minor", color="red")
    ax2.spines["right"].set_color("red")

    fig.set_size_inches(fig_width, fig_width/1.618)
    fig.tight_layout()
    out = os.path.join(args.outdir, "qchi.png")
    fig.savefig(out, format="png", dpi=600, transparent=True, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
