#!/usr/bin/env python3
"""End-to-end checks of Stochastic runs.

Usage:
    lib/python/check_stochastic.py STOCH_RUN[+STOCH_RUN...] [--reference QED_RUN]

For the Stochastic run(s) (several qed_seed runs joined with "+" are
pooled) it reports, from particles_<step>/ and photons/:

  energy bookkeeping   sum of the photon energies against the electron
                       energy lost between the first and the last snapshot
                       (weighted). Once the electrons have left the pulse
                       the net work of the field is small, so the two
                       should agree; a mismatch points at the recoil.
  photons              number of emissions, weighted mean photon energy,
                       chi range at emission
  final energy         weighted mean final electron energy, against the
                       deterministic QED-assisted run given by --reference
                       (Sokolov / Landau-Lifshitz with enable_qed = true),
                       which uses the same rates averaged over emissions.
"""
import argparse

import numpy as np

import lec_io


def final_and_initial(run):
    steps = lec_io.particle_steps(run)
    _, p0 = lec_io.load_particles(run, steps[0])
    _, p1 = lec_io.load_particles(run, steps[-1])
    e0 = np.sum(lec_io.gamma(p0) * p0[:, 6]) * lec_io.MC2_EV
    e1 = np.sum(lec_io.gamma(p1) * p1[:, 6]) * lec_io.MC2_EV
    return e0, e1, p1[:, 6].sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs")
    ap.add_argument("--reference", default=None)
    args = ap.parse_args()

    e0 = e1 = nel = erad = 0.0
    ph_all = []
    for run in args.runs.split("+"):
        a, b, n = final_and_initial(run)
        e0, e1, nel = e0 + a, e1 + b, nel + n
        ph = lec_io.load_photons(run)
        if ph is None:
            raise SystemExit(f"no photons/ in {run} (not a Stochastic run?)")
        ph_all.append(ph)
        erad += np.sum(ph[:, 4] * ph[:, 9])
    ph = np.vstack(ph_all)

    lost = e0 - e1
    print(f"runs                     : {len(ph_all)}")
    print(f"electrons (weight)       : {nel:.4e}")
    print(f"emissions (macro)        : {ph.shape[0]}")
    if ph.shape[0]:
        print(f"mean photon energy  [MeV]: {np.average(ph[:, 4], weights=ph[:, 9])*1e-6:.4f}")
        print(f"chi at emission          : {ph[:, 8].min():.3e} .. {ph[:, 8].max():.3e}"
              f" (weighted mean {np.average(ph[:, 8], weights=ph[:, 9]):.3e})")
    print(f"electron energy lost [J] : {lost*1.602e-19:.5e}")
    print(f"photon energy        [J] : {erad*1.602e-19:.5e}")
    if lost != 0:
        print(f"photon / lost            : {erad/lost:.4f}")
    print(f"mean final energy  [MeV] : {e1/nel*1e-6:.4f}  (initial {e0/nel*1e-6:.4f})")

    if args.reference:
        r0, r1, rn = final_and_initial(args.reference)
        print(f"reference final    [MeV] : {r1/rn*1e-6:.4f}  ({args.reference})")
        print(f"energy loss stoch/ref    : {(e0/nel - e1/nel)/(r0/rn - r1/rn):.4f}")


if __name__ == "__main__":
    main()
