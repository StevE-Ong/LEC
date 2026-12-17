#!/usr/bin/env python3
"""Plot the 600 MeV electron-beam examples (docs figures).

Usage:
    lib/python/plot_beam.py [--classical DIR] [--qed DIR] [--stochastic DIR[+DIR...]]
                            [--pairs-classical DIR] [--pairs-stochastic DIR]
                            [-o docs/source/figures]

Defaults are examples/Data_beam_sokolov (Classical), Data_beam_sokolov_qed
(QED-assisted), Data_beam_stochastic_qed (Stochastic), and
Data_beam_sokolov_pairs / Data_beam_stochastic_qed_pairs for the positrons.
Stochastic directories joined with "+" (several qed_seed runs) are averaged.

Writes energies_beam.png (mean energy from particles_<step>/),
dist_function.png (first and last particles_<step>/ snapshot),
photonnumber_beam.png (phtne<job>.dat; photons/ for Stochastic, --photon-bin MeV bins) and
pair_beam.png (pairTT<job>.dat).
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io
from lec_io import EXAMPLES, FIGURES


def load(run, prefix, cols):
    f = lec_io.find(run, prefix)
    if f is None:
        raise SystemExit(f"no {prefix}*.dat in {run}")
    return np.loadtxt(f, unpack=True, usecols=cols)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--classical", default=os.path.join(EXAMPLES, "Data_beam_sokolov"))
    ap.add_argument("--qed", default=os.path.join(EXAMPLES, "Data_beam_sokolov_qed"))
    ap.add_argument("--stochastic", default=os.path.join(EXAMPLES, "Data_beam_stochastic_qed"))
    ap.add_argument("--pairs-classical",
                    default=os.path.join(EXAMPLES, "Data_beam_sokolov_pairs"))
    ap.add_argument("--pairs-stochastic",
                    default=os.path.join(EXAMPLES, "Data_beam_stochastic_qed_pairs"))
    ap.add_argument("--photon-bin", type=float, default=10.0,
                    help="Stochastic photon histogram bin [MeV] (default 10)")
    ap.add_argument("-o", "--outdir", default=FIGURES)
    args = ap.parse_args()
    lec_io.use_style()

    stochastic = args.stochastic.split("+")[0]
    runs = [(args.classical, "blue", "Classical"),
            (args.qed, "red", "QED-assisted"),
            (stochastic, "green", "Stochastic")]

    # time evolution of the bunch energy (mean and spread)
    fig, ax = plt.subplots()
    for run, color, label in runs:
        t, e, hi, lo = lec_io.mean_energy_evolution(run)
        t = t*1e15 + 11
        ax.plot(t, e*1e-6, color=color, ls="-")
        ax.fill_between(t, hi*1e-6, lo*1e-6, color=color, alpha=0.2, lw=0, label=label)
    ax.set_xlim(0, 20)
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel("Energy (MeV)")
    ax.legend(loc=3)
    lec_io.save(fig, args.outdir, "energies_beam.png")

    # electron energy distribution, initial vs final
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.2), sharey=True)
    for i, ((run, _, label), ax) in enumerate(zip(runs, axes)):
        steps = lec_io.particle_steps(run)
        e0, f0 = lec_io.energy_histogram(run, steps[0])
        e1, f1 = lec_io.energy_histogram(run, steps[-1])
        ax.plot(e0*1e-6, f0/f0.max(), color="black", ls="-", label="Initial")
        ax.plot(e1*1e-6, f1/f0.max(), color="blue", ls="-", label="Final")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Energy (MeV)")
        if i == 0:
            ax.set_ylabel("dN/dE (normalized)")
            ax.legend()
        ax.set_title(label)
    lec_io.save(fig, args.outdir, "dist_function.png")

    # photon number distribution
    fig, ax = plt.subplots()
    de = args.photon_bin*1e6
    spec = lec_io.photon_spectrum(args.stochastic, de=de)
    if spec is not None:
        e3, n3 = spec
        ax.bar(e3*1e-6, n3, width=de*1e-6, color="green", label="Stochastic")
        # a bin holding a single macro-photon is drawn at weight/bin width:
        # bars at this level are one photon, their height is not a spectrum
        w = np.mean(lec_io.load_photons(stochastic)[:, 9])
        ax.axhline(w/(de*1e-6), color="green", ls=":", lw=0.8,
                   label="one photon per bin")
    for run, color, label in runs[:2]:
        ene, num = load(run, "phtne", [0, 1])
        ax.plot(ene*1e-6, num, color=color, ls="-", label=label)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$dN_\gamma/dE$ (MeV$^{-1}$)")
    ax.set_yscale("log")
    ax.set_xlim(0, 600)
    ax.set_ylim(1, 1e10)
    ax.legend(loc=1)
    lec_io.save(fig, args.outdir, "photonnumber_beam.png")

    # positron spectrum (only when both pair runs exist)
    pair_runs = [(args.pairs_classical, "blue", "Classical"),
                 (args.pairs_stochastic, "red", "Stochastic")]
    if not all(lec_io.find(run, "pairTT") for run, _, _ in pair_runs):
        print("no pairTT*.dat in the pair runs: pair_beam.png not written")
        return
    fig, ax = plt.subplots()
    for run, color, label in pair_runs:
        ene, num = load(run, "pairTT", [0, 1])
        ax.plot(ene*1e-6, num, color=color, ls="-", label=label)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$dN_{e^+}/dE$ (MeV$^{-1}$)")
    ax.set_yscale("log")
    ax.set_xlim(0, 600)
    ax.set_ylim(1e0, 1e6)
    ax.legend()
    lec_io.save(fig, args.outdir, "pair_beam.png")


if __name__ == "__main__":
    main()
