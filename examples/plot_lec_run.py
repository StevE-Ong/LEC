#!/usr/bin/env python3
"""Plot electron trajectory, electron energy and photon spectrum of LEC runs.

Usage:
    examples/plot_lec_run.py RUN_DIR[+RUN_DIR...][:LABEL] ... [-o out.png]

Run directories joined with "+" are summed into one spectrum, which is how
several seeds of the Stochastic pusher are combined.

Each run directory must contain trajectory1/data.<rank> (runs from before the
postPIC layout: orbt1q<job>.dat) and, for the spectrum, phtne<job>.dat, or
dist_ph<job>.dat for the Stochastic pusher. Several runs are overlaid in one
figure.

trajectory<i>/data.<rank> columns: t [s], x, y, z [m], px, py [gamma*beta],
electron energy [eV], Xi. Decks from before the z column was added have
7 columns (no z); both are handled.
phtne<job>.dat columns: photon energy [eV], photon number per bin,
photon number x energy (normalised); dist_ph<job>.dat: photon energy [eV],
photon number. The two carry different normalisations, so the spectra are
drawn normalised to unit sum unless --absolute is given.
"""
import argparse
import glob
import os

import matplotlib.pyplot as plt
import numpy as np

# categorical slots, fixed order (blue, orange, aqua)
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def find(run, prefix):
    files = sorted(glob.glob(os.path.join(run, prefix + "*.dat")))
    return files[0] if files else None


def load_orbit(run):
    run = run.split("+")[0]
    ranks = glob.glob(os.path.join(run, "trajectory1", "data.*"))
    # lowest rank present
    f = min(ranks, key=lambda r: int(r.rsplit(".", 1)[1])) if ranks else find(run, "orbt1q")
    if f is None:
        raise SystemExit(f"no trajectory1/data.* or orbt1q*.dat in {run}")
    d = np.loadtxt(f)
    if d.shape[1] == 8:
        t, x, y, z, px, py, ene, xi = d.T
    else:
        t, x, y, px, py, ene, xi = d.T
    return t, x, y, ene


def load_spectrum(run):
    """Photon energy [eV] and number per bin, with a flag for the discrete
    (histogram) spectrum of the Stochastic pusher.

    phtne<job>.dat is the continuous spectrum of the deterministic pushers.
    dist_ph<job>.dat counts discrete emissions, so it is drawn as a
    histogram; its first bin is dropped because photon_his bins every step
    of every particle, which piles all the steps without an emission into
    bin 1."""
    runs = run.split("+")            # "a+b+c": sum the spectra (more seeds)
    f = find(runs[0], "phtne")
    hist = f is None
    if hist:
        f = find(runs[0], "dist_ph")
    if f is None:
        return None
    d = np.loadtxt(f)
    e, n = d[:, 0], d[:, 1]
    for extra in runs[1:]:
        g = find(extra, "phtne") or find(extra, "dist_ph")
        if g is None:
            raise SystemExit(f"no spectrum in {extra}")
        d2 = np.loadtxt(g)
        if d2.shape[0] != d.shape[0] or not np.allclose(d2[:, 0], e):
            raise SystemExit(f"{extra}: different energy grid, cannot sum")
        n = n + d2[:, 1]
    width = e[1] - e[0]
    if hist:
        e, n = e[1:], n[1:]
    keep = n > 0
    if not keep.any():   # no emission (e.g. the run ended before the laser)
        return None
    return e[keep], n[keep], width, hist


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="+")
    ap.add_argument("-o", "--output", default="lec_run.png")
    ap.add_argument("--title", default=None)
    ap.add_argument("--emax", type=float, default=None,
                    help="upper photon energy [MeV] of the spectrum axes")
    ap.add_argument("--rebin", type=int, default=0,
                    help="combine this many bins of the Stochastic histogram "
                         "for display (default: auto, ~30 bars across the "
                         "populated range; 1 keeps the raw bins)")
    ap.add_argument("--spectra", action="store_true",
                    help="only the photon spectra (number and radiated "
                         "energy), log-log, overlaid")
    ap.add_argument("--absolute", action="store_true",
                    help="plot the spectra as written instead of normalised "
                         "to unit sum (phtne and dist_ph are normalised "
                         "differently, so only shapes compare across pushers)")
    args = ap.parse_args()

    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb",
    })
    if args.spectra:
        fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), constrained_layout=True)
        ax_n, ax_ne = axs
        ax_xy = ax_e = None
    else:
        fig, axs = plt.subplots(2, 2, figsize=(9, 6.4), constrained_layout=True)
        (ax_xy, ax_e), (ax_n, ax_ne) = axs

    xlo, xhi = np.inf, -np.inf
    nmax = nemax = emax = 0.0
    for k, spec in enumerate(args.runs):
        run, _, label = spec.partition(":")
        label = label or os.path.basename(os.path.normpath(run))
        c = COLORS[k % len(COLORS)]
        # later runs dashed on top, so identical curves stay visible
        ls = "-" if k == 0 else (0, (3, 2))
        if ax_xy is not None:
            t, x, y, ene = load_orbit(run)
            ax_xy.plot(x * 1e6, y * 1e6, color=c, lw=1.2, label=label,
                       ls=ls, zorder=2 + k)
            inside = np.abs(y) > 0.02 * np.abs(y).max() if np.abs(y).max() > 0 else None
            if inside is not None and inside.any():
                xs = x[inside] * 1e6
                xlo, xhi = min(xlo, xs.min()), max(xhi, xs.max())
            ax_e.plot(t * 1e15, ene * 1e-6, color=c, lw=2, label=label)
            ax_e.annotate(f"{ene[-1]*1e-6:.1f} MeV", (t[-1] * 1e15, ene[-1] * 1e-6),
                          xytext=(-4, 6), textcoords="offset points", ha="right",
                          color=INK2, fontsize=8)
        spec_data = load_spectrum(run)
        if spec_data is not None:
            e, n, width, hist = spec_data
            if hist and args.rebin != 1:    # sparse counts: widen the bins
                if args.rebin > 1:
                    f = args.rebin
                else:                       # auto: ~30 bars across the data
                    span = e[n > 0].max() - e[n > 0].min()
                    f = max(1, int(round(span / 30 / width)))
                cut = (n.size // f) * f
                e = e[:cut].reshape(-1, f).mean(axis=1)
                n = n[:cut].reshape(-1, f).sum(axis=1)
                width = width * f
                keep = n > 0
                e, n = e[keep], n[keep]
            ne = e * n                      # energy radiated per bin
            if not args.absolute:
                n = n / n.sum()
                ne = ne / ne.sum()
            for ax, y in ((ax_n, n), (ax_ne, ne)):
                if hist and args.spectra:
                    # discrete emissions: bars, as in the LEC papers. Only on
                    # the linear axes of --spectra; bars on a log energy axis
                    # would misrepresent the bin widths.
                    ax.bar(e * 1e-6, y, width=width * 1e-6, color=c,
                           label=label, zorder=1, align="center")
                elif hist:
                    ax.step(e * 1e-6, y, where="mid", color=c, lw=1.5,
                            label=label, zorder=2 + k)
                else:
                    ax.plot(e * 1e-6, y, color=c, lw=1.5, label=label, ls=ls,
                            zorder=2 + k)
            nmax = max(nmax, n.max())
            nemax = max(nemax, ne.max())
            # ignore the empty tail of the spectrum grid: stop where the
            # series has fallen to 1e-5 of its peak
            sig = e[n > n.max() * 1e-5]
            if sig.size:
                emax = max(emax, sig.max() * 1e-6)

    if ax_xy is not None:
        if np.isfinite(xlo):
            pad = 0.1 * (xhi - xlo)
            ax_xy.set_xlim(xlo - pad, xhi + pad)
        ax_xy.set(xlabel=r"$x$ (µm)", ylabel=r"$y$ (µm)",
                  title="Electron trajectory (interaction region)")
        ax_e.set(xlabel="time (fs)", ylabel="electron energy (MeV)",
                 title="Electron energy")
    if nmax > 0:   # hide the numerical-noise floor
        ax_n.set_ylim(nmax * (1e-8 if args.spectra else 1e-15), nmax * 10)

    unit = "per bin" if args.absolute else "per bin (norm.)"
    ax_n.set(xlabel="photon energy (MeV)", ylabel=f"photons {unit}",
             yscale="log", title="Photon number spectrum")
    ax_ne.set(xlabel="photon energy (MeV)",
              ylabel=f"photon energy × number {unit}",
              title="Radiated energy spectrum")
    if args.spectra:
        # linear energy axis, like the published LEC spectra, so the
        # histogram bars keep their width
        ax_ne.set_yscale("log")
        if nemax > 0:
            ax_ne.set_ylim(nemax * 1e-8, nemax * 10)
        hi = args.emax if args.emax else emax * 1.05
        if hi > 0:
            ax_n.set_xlim(0, hi)
            ax_ne.set_xlim(0, hi)
    else:
        ax_ne.set_xscale("log")
    for ax in np.atleast_1d(axs).flat:
        ax.title.set_color(INK)
        ax.title.set_fontsize(10)
        if len(args.runs) > 1 and ax.lines:
            ax.legend(frameon=False, fontsize=8)
    if args.title:
        fig.suptitle(args.title, color=INK, fontsize=11)
    fig.savefig(args.output, dpi=150)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
