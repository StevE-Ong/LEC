#!/usr/bin/env python3
"""Plot a beam loaded from load_particle.dat (docs figure load_beam.png).

Usage:
    lib/python/plot_load_beam.py RUN_DIR [-o docs/source/figures] [--bins 100]

RUN_DIR is a run with load_particle_profile = distribution; only its first particles_<step>/
snapshot is needed. Its load_particle.dat (kinetic energy [eV],
distribution) is drawn as a line over the weighted energy distribution of
the loaded electrons (outlined histogram); --final adds the last snapshot.
All are normalised to unit area, dN/dE in 1/MeV, over 0 .. the largest
energy in the file.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run", help="run directory with load_particle_profile = distribution")
    ap.add_argument("--bins", type=int, default=100,
                    help="number of energy bins (default 100)")
    ap.add_argument("--final", action="store_true",
                    help="also draw the last particles_<step>/ snapshot")
    ap.add_argument("-o", "--outdir", default=lec_io.FIGURES)
    args = ap.parse_args()
    lec_io.use_style()

    load_file = os.path.join(args.run, "load_particle.dat")
    if not os.path.exists(load_file):
        raise SystemExit(f"no load_particle.dat in {args.run}")
    ef, ff = np.loadtxt(load_file, unpack=True, usecols=[0, 1])
    ef = ef * 1e-6
    ff = ff / np.trapezoid(ff, ef)
    emax = ef.max()

    steps = lec_io.particle_steps(args.run)
    fig, ax = plt.subplots()
    edges = np.linspace(0.0, emax, args.bins + 1)
    snaps = [(steps[0], "tab:blue", "Loaded electrons")]
    if args.final and len(steps) > 1:
        snaps[0] = (steps[0], "tab:green", "Initial")
        snaps.append((steps[-1], "tab:blue", "Final"))
    for step, color, label in snaps:
        _, n = lec_io.energy_histogram(args.run, step, bins=args.bins,
                                       emax=emax * 1e6)
        n = n / (n.sum() * (edges[1] - edges[0]))
        ax.stairs(n, edges, color=color, label=label)
    ax.plot(ef, ff, color="tab:red", lw=0.6, label="load_particle.dat")
    ax.set_xlim(0, emax)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel("dN/dE (1/MeV)")
    ax.set_yscale("log")
    ax.legend()
    lec_io.save(fig, args.outdir, "load_beam.png")


if __name__ == "__main__":
    main()
