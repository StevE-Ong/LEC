#!/usr/bin/env python3
"""Histograms of an LEC run from its particle and photon dumps.

Usage:
    lib/python/plot_particles.py RUN_DIR [-o OUTDIR] [--steps S1 S2 ...]

Replaces the Fortran avgene / histogram / histogram2d / photon_his
diagnostics. From particles_<step>/data.<rank> it writes

    energy_evolution.png   weighted mean electron energy vs time, with the
                           mean positive / negative deviation as a band
                           (the old AveEne<job>.dat)
    energy_histogram.png   electron kinetic-energy distribution at the first
                           and last snapshot, or at --steps (old dist_fn)
    momentum_2d.png        (py, pz) distribution at the last snapshot
                           (old dist_fn2d)

and, for the Stochastic pusher, from photons/data.<rank>

    photon_spectrum.png    dN/dE of the emitted photons (old dist_ph)

OUTDIR defaults to RUN_DIR.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run")
    ap.add_argument("-o", "--outdir", default=None)
    ap.add_argument("--steps", type=int, nargs="+", default=None,
                    help="snapshots for the energy histogram (default: first and last)")
    args = ap.parse_args()
    outdir = args.outdir or args.run
    lec_io.use_style()

    steps = lec_io.particle_steps(args.run)

    t, mean, hi, lo = lec_io.mean_energy_evolution(args.run)
    fig, ax = plt.subplots()
    # sampled electrons at the trajectory output period: these resolve the
    # individual photon recoils (steps) of the Stochastic pusher, which the
    # snapshot mean (every diagnostic_period steps) averages over
    single = lec_io.load_particles(args.run, steps[0])[1].shape[0] == 1
    seen = set()
    for tt, ee in lec_io.load_trajectories(args.run):
        key = (tt.size, round(float(ee[-1]), 3))   # skip duplicates (1 electron)
        if key in seen:
            continue
        seen.add(key)
        if single:                   # the electron itself, every output step
            ax.plot(tt * 1e15, ee * 1e-6, color="C0", ls="-", lw=0.8,
                    zorder=3, label="electron (trajectory output)")
            break
        ax.plot(tt * 1e15, ee * 1e-6, color="0.6", ls="-", lw=0.4, zorder=1,
                label="sampled electrons" if len(seen) == 1 else None)
        if len(seen) == 20:          # enough to show the spread of a beam
            break
    if single:
        ax.plot(t * 1e15, mean * 1e-6, ls="none", marker="o", ms=2,
                color="C1", zorder=4, label="particle snapshots")
    else:
        ax.plot(t * 1e15, mean * 1e-6, color="C0", ls="-", marker="o", ms=1.5,
                lw=0.8, zorder=3, label="mean of snapshots")
    ax.fill_between(t * 1e15, hi * 1e-6, lo * 1e-6, alpha=0.3, lw=0, zorder=2)
    ax.legend()
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel("Energy (MeV)")
    lec_io.save(fig, outdir, "energy_evolution.png")

    fig, ax = plt.subplots()
    for step in (args.steps or [steps[0], steps[-1]]):
        e, n = lec_io.energy_histogram(args.run, step)
        ax.step(e * 1e-6, n, where="mid", label=f"step {step}")
    ax.set_xlabel("Kinetic energy (MeV)")
    ax.set_ylabel("Electrons per bin")
    ax.set_xlim(left=0)
    ax.legend()
    lec_io.save(fig, outdir, "energy_histogram.png")

    h, ey, ez = lec_io.momentum_histogram2d(args.run, steps[-1])
    fig, ax = plt.subplots()
    m = ax.pcolormesh(ey, ez, h.T, shading="flat", cmap="viridis")
    fig.colorbar(m, ax=ax, label="Electrons per bin")
    ax.set_xlabel(r"$p_y$ ($\gamma\beta$)")
    ax.set_ylabel(r"$p_z$ ($\gamma\beta$)")
    lec_io.save(fig, outdir, "momentum_2d.png")

    spec = lec_io.photon_spectrum(args.run)
    if spec is not None:
        e, dnde = spec
        keep = dnde > 0
        fig, ax = plt.subplots()
        if keep.any():
            ax.bar(e[keep] * 1e-6, dnde[keep], width=(e[1] - e[0]) * 1e-6)
            ax.set_yscale("log")
        ax.set_xlabel("Photon energy (MeV)")
        ax.set_ylabel(r"$dN_\gamma/dE$ (MeV$^{-1}$)")
        ax.set_xlim(left=0)
        lec_io.save(fig, outdir, "photon_spectrum.png")


if __name__ == "__main__":
    main()
