"""Readers and shared helpers for LEC run directories.

Layout of a run directory written by bin/LEC:

    input.dat                 key = value deck
    trajectory<i>/data.<node> sampled orbits of the ranks of one compute
                              node: global rank, t [s], x, y, z [m], px, py,
                              pz [gamma*beta], electron energy [eV], Xi
                              (one row per rank at every output step)

Frame: the electrons move along +z, the laser along -z, and linear
polarisation has E along x. Files are one per compute node (data.<node>),
written by the node's first rank for all its ranks. Older trajectory files
have one file per rank and no rank column (9 columns); with 8 (or 7)
columns, without pz, they are in the laser frame (laser along +x, E along y, electrons along -x);
load_orbit converts them.
    particles_<step>/data.<node>
                              all particles at step 0, every
                              diagnostic_period steps and the last step:
                              x, y, z [m], px, py, pz [gamma*beta],
                              weight [electrons]; header '# step = N  t [s] = T'
    photons/data.<node>       Stochastic pusher, one row per emitted photon:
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


def _split_ranks(d):
    """Rows of a trajectory file per rank: {rank: 9-column array}. Files
    with a leading rank column (10 columns) are split; older one-file-per-
    rank files (9, 8 or 7 columns) are returned as rank -1."""
    if d.shape[1] == 10:
        r = d[:, 0].astype(int)
        return {k: d[r == k, 1:] for k in np.unique(r)}
    return {-1: d}


def _orbit_columns(d):
    """t, x, z (lab frame) and energy of a 9/8/7-column orbit."""
    if d.shape[1] == 9:              # t x y z px py pz energy chi
        return d[:, 0], d[:, 1], d[:, 3], d[:, 7]
    if d.shape[1] == 8:              # laser frame: t x y z px py energy chi
        return d[:, 0], d[:, 2], -d[:, 1], d[:, 6]
    return d[:, 0], d[:, 2], -d[:, 1], d[:, 5]   # laser frame, no pz


def load_orbit(run):
    """Orbit of sampled particle 1 of rank 0 (the lowest rank) in the lab
    frame: t, z (beam axis), x (polarisation direction) [m], energy [eV].
    Files in the laser frame (laser along +x, 8 or 7 columns) are
    converted: z = -x', x = y'."""
    run = run.split("+")[0]
    files = glob.glob(os.path.join(run, "trajectory1", "data.*"))
    f = (min(files, key=lambda r: int(r.rsplit(".", 1)[1])) if files
         else find(run, "orbt1q"))   # orbt1q<job>.dat: single-file layout
    if f is None:
        raise SystemExit(f"no trajectory1/data.* or orbt1q*.dat in {run}")
    per_rank = _split_ranks(np.loadtxt(f, ndmin=2))
    t, x, z, ene = _orbit_columns(per_rank[min(per_rank)])
    return t, z, x, ene


def load_trajectories(run):
    """Energy histories of all sampled particles of all ranks: list of
    (t [s], total energy [eV]) from trajectory<i>/data.<node>, written every
    output_period steps (much finer than the particles_<step>/ snapshots).
    Empty list if the run has none."""
    out = []
    for f in sorted(glob.glob(os.path.join(run, "trajectory*", "data.*"))):
        d = np.loadtxt(f, ndmin=2)
        if d.size:
            for orbit in _split_ranks(d).values():
                t, _, _, ene = _orbit_columns(orbit)
                out.append((t, ene))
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
    mean positive and mean negative deviation from it: t [s], mean,
    mean + dev_plus, mean - dev_minus."""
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
    electrons per bin. Default range 0..1.5 electron_energy, 256 bins."""
    _, p = load_particles(run, step)
    ek = (gamma(p) - 1.0) * MC2_EV
    if emax is None:
        emax = 1.5 * input_float(run, "electron_energy", 100e6)
    n, edges = np.histogram(ek, bins=bins, range=(0.0, emax), weights=p[:, 6])
    return 0.5 * (edges[1:] + edges[:-1]), n


def momentum_histogram2d(run, step, bins=64, span=0.15):
    """Transverse momentum distribution (px, py) [gamma*beta] of one
    snapshot over +-span * p0 (px is taken perpendicular to the beam direction tilted by incident_angle in the
    z-x plane)."""
    _, p = load_particles(run, step)
    ev = input_float(run, "electron_energy", 100e6)
    ang = np.radians(input_float(run, "incident_angle", 0.0))
    p0 = np.sqrt((ev / MC2_EV + 1.0)**2 - 1.0)
    px = p[:, 3] * np.cos(ang) + p[:, 5] * np.sin(ang)
    lim = span * p0
    h, ex, ey = np.histogram2d(px, p[:, 4], bins=bins,
                               range=[[-lim, lim], [-lim, lim]], weights=p[:, 6])
    return h, ex, ey


def load_photons(run):
    """All nodes of photons/data.*: array N x 10 (t, x, y, z, E [eV],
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
