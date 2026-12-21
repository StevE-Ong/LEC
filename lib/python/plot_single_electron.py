#!/usr/bin/env python3
"""Plot the single-electron Lorentz vs Sokolov example (docs figures).

Usage:
    lib/python/plot_single_electron.py [--lorentz DIR] [--sokolov DIR]
                                     [-o docs/source/figures]

Reads trajectory1/data.<node> and phtne<job>.dat from the two run
directories (defaults: examples/Data_single_electron_{lorentz,sokolov}) and
writes trajectories.png, energies.png, photonnumber.png and spectra.png.

angular_dist.png (from phtnTe<job>.dat) is not regenerated: angdis, which
writes phtnTe, is never called.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io
from lec_io import EXAMPLES, FIGURES, find, load_orbit, save


def phtne(run, col):
    f = find(run, "phtne")
    if f is None:
        raise SystemExit(f"no phtne*.dat in {run}")
    e, n = np.loadtxt(f, unpack=True, usecols=[0, col])
    return e*1e-6, n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lorentz", default=os.path.join(EXAMPLES, "Data_single_electron_lorentz"))
    ap.add_argument("--sokolov", default=os.path.join(EXAMPLES, "Data_single_electron_sokolov"))
    ap.add_argument("-o", "--outdir",
                    default=FIGURES)
    args = ap.parse_args()

    lec_io.use_style()

    t1, z1, x1, e1 = load_orbit(args.lorentz)
    t2, z2, x2, e2 = load_orbit(args.sokolov)

    # trajectories
    fig, ax = plt.subplots()
    ax.plot(z2*1e6, x2*1e6, color="red", label="Sokolov")
    ax.plot(z1*1e6, x1*1e6, color="blue", label="Lorentz")
    ax.set_xlabel(r"$z (\mu \mathrm{m})$")
    ax.set_ylabel(r"$x (\mu \mathrm{m})$")
    ax.legend()
    fig.set_size_inches(6.6, 2.0)
    save(fig, args.outdir, "trajectories.png")

    # time evolution of the electron energy
    fig, ax = plt.subplots()
    ax.plot(t1*1e15, e1*1e-6, color="blue", label="Lorentz")
    ax.plot(t2*1e15, e2*1e-6, color="red", label="Sokolov")
    ax.set_ylabel("Energy (MeV)")
    ax.set_xlabel("time (fs)")
    ax.legend()
    save(fig, args.outdir, "energies.png")

    # photon number distribution
    fig, ax = plt.subplots()
    ene1, num1 = phtne(args.lorentz, 1)
    ene2, num2 = phtne(args.sokolov, 1)
    ax.plot(ene2, num2, color="red", label="Sokolov")
    ax.plot(ene1, num1, color="blue", label="Lorentz")
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$\mathrm{photon~number}$")
    ax.set_yscale("log")
    ax.set_xlim(xmin=0.01, xmax=100)
    ax.set_ylim(ymin=1e-10)
    ax.legend()
    save(fig, args.outdir, "photonnumber.png")

    # photon spectra
    fig, ax = plt.subplots()
    ene1, num1 = phtne(args.lorentz, 2)
    ene2, num2 = phtne(args.sokolov, 2)
    # skip the first bin [0, dE] on the log energy axis: it holds the
    # integrated xi^(-2/3) soft-photon divergence (mean ~3x the edge value)
    ax.plot(ene1[1:], num1[1:], color="blue", label="Lorentz")
    ax.plot(ene2[1:], num2[1:], color="red", label="Sokolov")
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$\mathrm{photon~number \times energy~(normalized)}$")
    ax.set_xscale("log")
    ax.set_xlim(xmin=0.01, xmax=100)
    ax.legend()
    save(fig, args.outdir, "spectra.png")


if __name__ == "__main__":
    main()
