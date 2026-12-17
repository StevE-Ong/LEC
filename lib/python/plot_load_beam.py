#!/usr/bin/env python3
"""Plot a beam loaded from load_particle.dat (docs figure load_beam.png).

Usage:
    lib/python/plot_load_beam.py RUN_DIR [-o docs/source/figures] [--scale 1e2]

RUN_DIR is a run with load_particles = true. Its load_particle.dat (energy
[eV], distribution) is drawn as a line, scaled by --scale, over the
electron energy distribution of the first and last particles_<step>/
snapshot (bars).
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run", help="run directory with load_particles = true")
    ap.add_argument("--scale", type=float, default=1e2,
                    help="factor applied to load_particle.dat (default 1e2)")
    ap.add_argument("-o", "--outdir", default=lec_io.FIGURES)
    args = ap.parse_args()
    lec_io.use_style()

    load_file = os.path.join(args.run, "load_particle.dat")
    if not os.path.exists(load_file):
        raise SystemExit(f"no load_particle.dat in {args.run}")
    steps = lec_io.particle_steps(args.run)
    e0, f0 = lec_io.energy_histogram(args.run, steps[0])
    e1, f1 = lec_io.energy_histogram(args.run, steps[-1])
    e2, f2 = np.loadtxt(load_file, unpack=True, usecols=[0, 1])

    fig, ax = plt.subplots()
    width = (e0[1] - e0[0])*1e-6
    ax.bar(e0*1e-6, f0, width=width, color="green", label="Initial")
    ax.bar(e1*1e-6, f1, width=width, color="blue", label="Final")
    ax.plot(e2*1e-6, f2*args.scale, color="red", ls="-", label="PIC")
    ax.set_xlim(left=0)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel("dN/dE (a.u.)")
    ax.set_yscale("log")
    ax.legend()
    lec_io.save(fig, args.outdir, "load_beam.png")


if __name__ == "__main__":
    main()
