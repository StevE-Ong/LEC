#!/usr/bin/env python3
"""Plot electron trajectory, electron energy and photon spectrum of LEC runs.

Usage:
    lib/python/plot_lec_run.py RUN_DIR[+RUN_DIR...][:LABEL] ... [-o out.png]

Run directories joined with "+" are summed into one spectrum, which is how
several seeds of the Stochastic pusher are combined.

Each run directory must contain trajectory1/data.<node> (or the single-file
orbt1q<job>.dat) and, for the spectrum, phtne<job>.dat, or
photons/data.<node> for the Stochastic pusher. Several runs are overlaid in
one figure.

trajectory<i>/data.<node> columns: global rank, t [s], x, y, z [m], px,
py, pz [gamma*beta], electron energy [eV], Xi (one row per rank of the node). The trajectory panel shows z (beam
axis) against x (polarisation). Files in the laser frame (8 or 7 columns)
are converted by lec_io.load_orbit.
phtne<job>.dat columns: photon energy [eV] (grid of electron_energy/6000),
dN/dE [photons per energy_bin of the deck, per shot], and the radiated
energy spectrum [mc^2 per energy_bin]; the energy integral of column 2
equals the radiated energy in LEC.log. The Stochastic photons are binned
by lec_io.photon_spectrum into dN/dE [1/MeV].

The spectra are drawn in absolute units, averaged over the '+'-joined
runs: dN/dE [photons/MeV] and E dN/dE [MeV/MeV]. A histogram of the
Stochastic photons cannot show less than one photon in a bin, i.e.
1/(runs x bin width) photons/MeV; that level is drawn as a dotted line in
the histogram's colour. --normalise draws unit-integral shapes instead.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

import lec_io
from lec_io import find, load_orbit

# categorical slots, fixed order (blue, orange, aqua)
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, INK2 = "#0b0b0b", "#52514e"


def load_spectrum(run):
    """Photon energy [eV], dN/dE [photons/MeV] averaged over the
    '+'-joined runs, the bin width [eV], the number of runs, and a flag for
    the discrete (histogram) spectrum of the Stochastic pusher.

    phtne<job>.dat is the continuous spectrum of the deterministic pushers.
    The Stochastic pusher writes each photon to photons/data.<node>; they
    are binned here and drawn as a histogram."""
    runs = run.split("+")            # "a+b+c": average the spectra (seeds)
    f = find(runs[0], "phtne")
    if f is None:
        spec = lec_io.photon_spectrum(run)    # already averaged over runs
        if spec is None:
            return None
        e, dnde = spec
        hist = True
    else:
        d = np.loadtxt(f)
        e, n = d[:, 0], d[:, 1]
        for extra in runs[1:]:
            g = find(extra, "phtne")
            if g is None:
                raise SystemExit(f"no spectrum in {extra}")
            d2 = np.loadtxt(g)
            if d2.shape[0] != d.shape[0] or not np.allclose(d2[:, 0], e):
                raise SystemExit(f"{extra}: different energy grid, cannot sum")
            n = n + d2[:, 1]
        # column 2 is per energy_bin of the deck: convert to per MeV
        dnde = n / len(runs) / (lec_io.input_float(runs[0], "energy_bin", 1e6) * 1e-6)
        hist = False
    width = e[1] - e[0]
    keep = dnde > 0
    if not keep.any():   # no emission (e.g. the run ended before the laser)
        return None
    if hist:   # keep empty bins (drawn as gaps), drop only the empty tail
        keep = np.arange(e.size) <= np.nonzero(keep)[0].max()
    return e[keep], dnde[keep], width, len(runs), hist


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
    ap.add_argument("--normalise", action="store_true",
                    help="draw unit-integral shapes instead of absolute "
                         "photons/MeV (per electron and run)")
    args = ap.parse_args()

    lec_io.use_style()
    if args.spectra:
        fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), constrained_layout=True)
        ax_n, ax_ne = axs
        ax_xy = ax_e = None
    else:
        fig, axs = plt.subplots(2, 2, figsize=(9, 6.4), constrained_layout=True)
        (ax_xy, ax_e), (ax_n, ax_ne) = axs

    xlo, xhi = np.inf, -np.inf
    nmax = nemax = emax = 0.0
    ymin_hist = np.inf      # smallest non-empty histogram value
    # log energy axis for the radiated-energy panel only if a continuous
    # (phtne) spectrum is drawn; 1 MeV histogram bins read better linear
    log_ne = not args.spectra and any(
        find(spec.partition(":")[0].split("+")[0], "phtne") for spec in args.runs)
    for k, spec in enumerate(args.runs):
        run, _, label = spec.partition(":")
        label = label or os.path.basename(os.path.normpath(run))
        c = COLORS[k % len(COLORS)]
        # later runs dashed on top, so identical curves stay visible
        ls = "-" if k == 0 else (0, (3, 2))
        if ax_xy is not None:
            t, x, y, ene = load_orbit(run)   # x: beam axis z, y: polarisation x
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
            e, n, width, nruns, hist = spec_data
            if hist and args.rebin != 1:    # sparse counts: widen the bins
                if args.rebin > 1:
                    f = args.rebin
                else:                       # auto: ~30 bars across the data
                    span = e[n > 0].max() - e[n > 0].min()
                    f = max(1, int(round(span / 30 / width)))
                # bins are on a regular grid with empty bins dropped:
                # put them back before merging
                idx = np.rint((e - e[0]) / width).astype(int)
                full = np.zeros(idx.max() + 1)
                full[idx] = n
                ec = e[0] + width * np.arange(full.size)
                cut = (full.size // f) * f
                if cut == 0:
                    cut, f = full.size, full.size
                e = ec[:cut].reshape(-1, f).mean(axis=1)
                n = full[:cut].reshape(-1, f).mean(axis=1)   # density: mean
                width = width * f
                last = np.nonzero(n > 0)[0].max()
                e, n = e[:last + 1], n[:last + 1]
            ne = e * 1e-6 * n               # E dN/dE [MeV/MeV]
            if hist and not args.normalise:
                # one photon in one bin, averaged over the runs
                floor = 1.0 / (nruns * width * 1e-6)
                for ax, y in ((ax_n, floor), (ax_ne, None)):
                    if y is not None:
                        ax.axhline(y, color=c, lw=0.8, ls=":", zorder=1,
                                   label=f"1 photon per bin ({nruns} run"
                                         + ("s" if nruns > 1 else "") + ")")
            if args.normalise:
                # unit integral: probability densities [1/MeV], so spectra
                # binned differently (phtne vs the photon histogram) compare
                n = n / (n.sum() * width * 1e-6)
                ne = ne / (ne.sum() * width * 1e-6)
            for ax, y in ((ax_n, n), (ax_ne, ne)):
                if hist and args.spectra:
                    # discrete emissions: bars, as in the LEC papers. Only on
                    # the linear axes of --spectra; bars on a log energy axis
                    # would misrepresent the bin widths.
                    ax.bar(e * 1e-6, y, width=width * 1e-6, color=c,
                           label=label, zorder=1, align="center")
                elif hist:
                    # explicit bin edges, so empty bins stay empty instead
                    # of being bridged by the line
                    edges = np.append(e - width / 2, e[-1] + width / 2) * 1e-6
                    if ax is ax_ne and log_ne:   # log axis: no edge at 0
                        edges[0] = max(edges[0], 0.5 * e[0] * 1e-6)
                    ax.stairs(np.where(y > 0, y, np.nan), edges, color=c,
                              lw=1.5, label=label, zorder=2 + k, baseline=None)
                    ymin_hist = min(ymin_hist, y[y > 0].min())
                else:
                    # the first phtne bin [0, dE] holds the integrated
                    # xi^(-2/3) soft-photon divergence: its mean is ~3x the
                    # value at dE and it has no place on a log energy axis
                    s0 = 1 if (ax is ax_ne and log_ne) else 0
                    ax.plot(e[s0:] * 1e-6, y[s0:], color=c, lw=1.5, label=label,
                            ls=ls, zorder=2 + k)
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
        ax_xy.set(xlabel=r"$z$ ($\mu$m)", ylabel=r"$x$ ($\mu$m)",
                  title="Electron trajectory (interaction region)")
        ax_e.set(xlabel="time (fs)", ylabel="electron energy (MeV)",
                 title="Electron energy")
    if nmax > 0:   # hide the numerical-noise floor
        lo = nmax * (1e-8 if args.spectra else 1e-15)
        if not log_ne and not args.spectra and np.isfinite(ymin_hist):
            lo = ymin_hist / 10   # histograms only: start just below them
        ax_n.set_ylim(lo, nmax * 10)

    if args.normalise:
        ax_n.set(ylabel=r"$dN/dE$ (MeV$^{-1}$, unit integral)")
        ax_ne.set(ylabel=r"$E\,dN/dE$ (unit integral)")
    else:
        ax_n.set(ylabel=r"$dN/dE$ (photons/MeV per electron)")
        ax_ne.set(ylabel=r"$E\,dN/dE$ (MeV/MeV per electron)")
    ax_n.set(xlabel="photon energy (MeV)", yscale="log",
             title="Photon number spectrum")
    ax_ne.set(xlabel="photon energy (MeV)", title="Radiated energy spectrum")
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
    elif log_ne:
        ax_ne.set_xscale("log")
    for ax in np.atleast_1d(axs).flat:
        ax.title.set_color(INK)
        ax.title.set_fontsize(10)
        if len(args.runs) > 1 and ax.lines:
            ax.legend(frameon=False, fontsize=8)
    if args.title:
        fig.suptitle(args.title, color=INK, fontsize=11)
    fig.savefig(args.output, dpi=300, bbox_inches="tight")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
