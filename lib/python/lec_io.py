"""Readers and shared helpers for LEC run directories.

Layout of a run directory written by bin/LEC:

    input.dat                 key = value deck
    trajectory<i>/data.<rank> sampled orbits: t [s], x, y, z [m], px, py
                              [gamma*beta], electron energy [eV], Xi
    particles_<step>/data.<rank>
                              all particles at step 0, every
                              diagnostic_period steps and the last step:
                              x, y, z [m], px, py, pz [gamma*beta],
                              weight [electrons]; header '# step = N  t [s] = T'
    photons/data.<rank>       Stochastic pusher, one row per emitted photon:
                              t [s], x, y, z [m], E_photon [eV], px, py, pz
                              of the emitting electron after the emission
                              [gamma*beta], chi, weight [electrons]
    phtne<job>.dat            spectrum of the deterministic pushers

All plots use the SciencePlots 'science' + 'ieee' styles (use_style).
"""
import glob
import os
import re
import shutil

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
EXAMPLES = os.path.join(REPO, "examples")
FIGURES = os.path.join(REPO, "docs", "source", "figures")

MC2_EV = 0.511e6   # the electron rest energy LEC uses for its outputs [eV]


def use_style():
    """SciencePlots 'science' + 'ieee'. Without a LaTeX installation the
    'no-latex' style is added so the plots still render."""
    import scienceplots  # noqa: F401  (registers the styles)
    styles = ["science", "ieee"]
    if shutil.which("latex") is None:
        styles.append("no-latex")
    plt.style.use(styles)


def save(fig, outdir, name, dpi=600):
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, name)
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")
    return out


def find(run, prefix):
    """First <prefix>*.dat in run (e.g. phtne001.dat), or None."""
    files = sorted(glob.glob(os.path.join(run, prefix + "*.dat")))
    return files[0] if files else None


def read_input(run):
    """input.dat as a dict of lowercase keys to strings (comments removed)."""
    deck = {}
    path = os.path.join(run, "input.dat")
    if not os.path.exists(path):
        return deck
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0]
            if "=" in line:
                k, v = line.split("=", 1)
                deck[k.strip().lower()] = v.strip()
    return deck


def input_float(run, key, default):
    """A numeric input.dat value; Fortran 'd' exponents are accepted."""
    v = read_input(run).get(key)
    if v is None:
        return default
    return float(v.lower().replace("d", "e"))


def load_orbit(run):
    """Orbit of sampled particle 1 (lowest rank): t, x, y, energy [eV]."""
    run = run.split("+")[0]
    ranks = glob.glob(os.path.join(run, "trajectory1", "data.*"))
    f = (min(ranks, key=lambda r: int(r.rsplit(".", 1)[1])) if ranks
         else find(run, "orbt1q"))   # orbt1q<job>.dat: before the postPIC layout
    if f is None:
        raise SystemExit(f"no trajectory1/data.* or orbt1q*.dat in {run}")
    d = np.loadtxt(f)
    if d.shape[1] == 8:
        t, x, y, z, px, py, ene, xi = d.T
    else:                            # decks from before the z column
        t, x, y, px, py, ene, xi = d.T
    return t, x, y, ene


def load_trajectories(run):
    """Energy histories of all sampled particles: list of (t [s],
    total energy [eV]) from trajectory<i>/data.<rank>, written every
    output_period steps (much finer than the particles_<step>/ snapshots).
    Empty list if the run has none."""
    out = []
    for f in sorted(glob.glob(os.path.join(run, "trajectory*", "data.*"))):
        d = np.loadtxt(f, ndmin=2)
        if d.size:
            out.append((d[:, 0], d[:, 6] if d.shape[1] == 8 else d[:, 5]))
    return out


def particle_steps(run):
    """Sorted steps that have a particles_<step>/ snapshot."""
    steps = []
    for d in glob.glob(os.path.join(run, "particles_*")):
        m = re.fullmatch(r"particles_(\d+)", os.path.basename(d))
        if m:
            steps.append(int(m.group(1)))
    if not steps:
        raise SystemExit(f"no particles_<step>/ snapshots in {run}")
    return sorted(steps)


def load_particles(run, step):
    """All ranks of one snapshot: (t [s], array N x 7 of x, y, z [m],
    px, py, pz [gamma*beta], weight [electrons])."""
    files = sorted(glob.glob(os.path.join(run, f"particles_{step}", "data.*")))
    if not files:
        raise SystemExit(f"no particles_{step}/data.* in {run}")
    t = None
    parts = []
    for f in files:
        with open(f) as fh:
            m = re.search(r"t \[s\] =\s*(\S+)", fh.readline())
        if m and t is None:
            t = float(m.group(1))
        d = np.loadtxt(f, ndmin=2)
        if d.size:
            parts.append(d)
    return t, np.vstack(parts)


def gamma(p):
    return np.sqrt(1.0 + p[:, 3]**2 + p[:, 4]**2 + p[:, 5]**2)


def mean_energy_evolution(run):
    """Weighted mean total electron energy [eV] per snapshot, with the
    mean positive and mean negative deviation from it (the band of the old
    AveEne<job>.dat): t [s], mean, mean + dev_plus, mean - dev_minus."""
    rows = []
    for step in particle_steps(run):
        t, p = load_particles(run, step)
        e, w = gamma(p) * MC2_EV, p[:, 6]
        mean = np.average(e, weights=w)
        hi, lo = e >= mean, e < mean
        up = np.average(e[hi] - mean, weights=w[hi]) if hi.any() else 0.0
        dn = np.average(mean - e[lo], weights=w[lo]) if lo.any() else 0.0
        rows.append((t, mean, mean + up, mean - dn))
    return np.array(rows).T


def energy_histogram(run, step, bins=256, emax=None):
    """Kinetic-energy distribution of one snapshot: bin centres [eV] and
    electrons per bin. Default range 0..1.5 electron_energy (the old
    dist_fn files stopped at electron_energy and piled everything above
    into the last bin), 256 bins."""
    _, p = load_particles(run, step)
    ek = (gamma(p) - 1.0) * MC2_EV
    if emax is None:
        emax = 1.5 * input_float(run, "electron_energy", 100e6)
    n, edges = np.histogram(ek, bins=bins, range=(0.0, emax), weights=p[:, 6])
    return 0.5 * (edges[1:] + edges[:-1]), n


def momentum_histogram2d(run, step, bins=64, span=0.15):
    """Transverse momentum distribution (py, pz) [gamma*beta] of one
    snapshot over +-span * p0, as the old dist_fn2d files (py is taken in
    the frame rotated by incident_angle)."""
    _, p = load_particles(run, step)
    ev = input_float(run, "electron_energy", 100e6)
    ang = np.radians(input_float(run, "incident_angle", 0.0))
    p0 = np.sqrt((ev / MC2_EV + 1.0)**2 - 1.0)
    py = -p[:, 3] * np.sin(ang) + p[:, 4] * np.cos(ang)
    lim = span * p0
    h, ey, ez = np.histogram2d(py, p[:, 5], bins=bins,
                               range=[[-lim, lim], [-lim, lim]], weights=p[:, 6])
    return h, ey, ez


def load_photons(run):
    """All ranks of photons/data.*: array N x 10 (t, x, y, z, E [eV],
    px, py, pz, chi, weight), possibly empty."""
    files = sorted(glob.glob(os.path.join(run, "photons", "data.*")))
    if not files:
        return None
    parts = [np.loadtxt(f, ndmin=2) for f in files]
    parts = [d for d in parts if d.size]
    return np.vstack(parts) if parts else np.zeros((0, 10))


def photon_spectrum(runs, de=None, emax=None):
    """Stochastic photon spectrum: bin centres [eV] and dN/dE [1/MeV],
    averaged over the '+'-joined runs (several qed_seed runs). Default bin
    energy_bin of the deck (1 MeV) up to electron_energy. None if the
    runs have no photons/ directory."""
    runs = runs.split("+")
    first = runs[0]
    if de is None:
        de = input_float(first, "energy_bin", 1e6)
    if emax is None:
        emax = input_float(first, "electron_energy", 100e6)
    edges = np.arange(0.0, emax + de, de)
    total = np.zeros(edges.size - 1)
    for run in runs:
        ph = load_photons(run)
        if ph is None:
            return None
        n, _ = np.histogram(ph[:, 4], bins=edges, weights=ph[:, 9])
        total += n
    return 0.5 * (edges[1:] + edges[:-1]), total / len(runs) / (de * 1e-6)
