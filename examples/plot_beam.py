#!/usr/bin/env python3
"""Plot the 600 MeV electron-beam examples (docs figures).

Usage:
    examples/plot_beam.py [--classical DIR] [--qed DIR] [--stochastic DIR[+DIR...]]
                          [--pairs-classical DIR] [--pairs-stochastic DIR]
                          [-o docs/source/figures]

Defaults are examples/Data_beam_sokolov (Classical), Data_beam_sokolov_qed
(QED-assisted), Data_beam_stochastic_qed (Stochastic), and
Data_beam_sokolov_pairs / Data_beam_stochastic_qed_pairs for the positrons.
Stochastic directories joined with "+" (several qed_seed runs) are averaged.

Writes energies_beam.png (AveEne<job>.dat), dist_function.png (first and
last dist_fn<kstep/100000><job>.dat), photonnumber_beam.png (phtne<job>.dat,
dist_ph<job>.dat for Stochastic) and pair_beam.png (pairTT<job>.dat).
"""
import argparse
import glob
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import figformat
from plot_lec_run import find

HERE = os.path.dirname(os.path.abspath(__file__))


def load(run, prefix, cols):
    f = find(run, prefix)
    if f is None:
        raise SystemExit(f"no {prefix}*.dat in {run}")
    return np.loadtxt(f, unpack=True, usecols=cols)


def dist_fn(run):
    """Initial and final electron energy distribution: E [MeV], dN/dE."""
    # dist_fn<kstep/100000:4><job:4>.dat; the pattern excludes dist_fn2d*
    files = sorted(glob.glob(os.path.join(run, "dist_fn" + "[0-9]"*8 + ".dat")))
    if len(files) < 2:
        raise SystemExit(f"need two dist_fn*.dat snapshots in {run}")
    e0, f0 = np.loadtxt(files[0], unpack=True, usecols=[0, 1])
    e1, f1 = np.loadtxt(files[-1], unpack=True, usecols=[0, 1])
    return e0*1e-6, f0, e1*1e-6, f1


def dist_ph(runs):
    """Stochastic photon number per bin, averaged over the '+'-joined runs.
    Bin 1 is dropped: photon_his bins every step of every particle, so it
    holds all the steps without an emission."""
    ns = []
    for run in runs.split("+"):
        e, n = load(run, "dist_ph", [0, 1])
        ns.append(n)
    return e[1:]*1e-6, np.mean(ns, axis=0)[1:]


def save(fig, outdir, name):
    out = os.path.join(outdir, name)
    fig.savefig(out, format="png", dpi=600, transparent=True, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--classical", default=os.path.join(HERE, "Data_beam_sokolov"))
    ap.add_argument("--qed", default=os.path.join(HERE, "Data_beam_sokolov_qed"))
    ap.add_argument("--stochastic", default=os.path.join(HERE, "Data_beam_stochastic_qed"))
    ap.add_argument("--pairs-classical", default=os.path.join(HERE, "Data_beam_sokolov_pairs"))
    ap.add_argument("--pairs-stochastic",
                    default=os.path.join(HERE, "Data_beam_stochastic_qed_pairs"))
    ap.add_argument("-o", "--outdir",
                    default=os.path.join(HERE, "..", "docs", "source", "figures"))
    args = ap.parse_args()

    fig_width, fig_height, params = figformat.figure_format(fig_width=3.4, fig_height=2)
    mpl.rcParams.update(params)

    stochastic = args.stochastic.split("+")[0]
    runs = [(args.classical, "blue", "Classical"),
            (args.qed, "red", "QED-assisted"),
            (stochastic, "green", "Stochastic")]

    # time evolution of the bunch energy (mean and spread)
    fig, ax = plt.subplots()
    for run, color, label in runs:
        t, e, sig_max, sig_min = load(run, "AveEne", [0, 1, 2, 3])
        t = t*1e15 + 11
        ax.plot(t, e*1e-6, color=color)
        ax.fill_between(t, sig_max*1e-6, sig_min*1e-6, color=color, alpha=0.2, label=label)
    ax.set_xlim(xmin=0, xmax=20)
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel("Energy (MeV)")
    ax.minorticks_on()
    ax.legend(loc=3, fontsize=8)
    fig.set_size_inches(fig_width, fig_width/1.618)
    fig.tight_layout()
    save(fig, args.outdir, "energies_beam.png")

    # electron energy distribution, initial vs final
    fig, axes = plt.subplots(1, 3)
    for i, ((run, _, label), ax) in enumerate(zip(runs, axes)):
        e0, f0, e1, f1 = dist_fn(run)
        ax.plot(e0, f0/f0.max(), color="black", label="Initial")
        ax.plot(e1, f1/f0.max(), color="blue", label="Final")
        ax.set_xlim(xmin=0)
        ax.set_ylim(ymin=0)
        ax.set_xlabel("Energy (MeV)")
        if i == 0:
            ax.set_ylabel("dN/dE (normalized)")
            ax.legend()
        ax.minorticks_on()
        ax.set_title(label)
    fig.set_size_inches(fig_width*2, fig_width/1.618)
    fig.tight_layout()
    save(fig, args.outdir, "dist_function.png")

    # photon number distribution
    fig, ax = plt.subplots()
    ene3, num3 = dist_ph(args.stochastic)
    ax.bar(ene3, num3, width=ene3[1] - ene3[0], color="green", label="Stochastic")
    for run, color, label in runs[:2]:
        ene, num = load(run, "phtne", [0, 1])
        ax.plot(ene*1e-6, num, color=color, label=label)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$\mathrm{photon~number}$")
    ax.set_yscale("log")
    ax.set_xlim(xmin=0, xmax=600)
    ax.set_ylim(ymin=1, ymax=1e10)
    ax.minorticks_on()
    ax.legend(loc=1)
    fig.set_size_inches(fig_width*1.5, fig_width*1.5/1.618)
    fig.tight_layout()
    save(fig, args.outdir, "photonnumber_beam.png")

    # positron spectrum
    fig, ax = plt.subplots()
    for run, color, label in [(args.pairs_classical, "blue", "Classical"),
                              (args.pairs_stochastic, "red", "Stochastic")]:
        ene, num = load(run, "pairTT", [0, 1])
        ax.plot(ene*1e-6, num, color=color, label=label)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel(r"$\mathrm{dN_{e^+}/dE~(MeV^{-1})}$")
    ax.set_yscale("log")
    ax.set_xlim(xmin=0, xmax=600)
    ax.set_ylim(ymin=1e0, ymax=1e6)
    ax.minorticks_on()
    ax.legend()
    fig.set_size_inches(fig_width, fig_width/1.618)
    fig.tight_layout()
    save(fig, args.outdir, "pair_beam.png")


if __name__ == "__main__":
    main()
