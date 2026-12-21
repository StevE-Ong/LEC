#!/usr/bin/env python3
"""Draw the simulation set-up (docs figure setup.png).

Usage:
    lib/python/plot_setup.py [-o docs/source/figures]

A schematic in oblique projection, with the axes of the code: the laser
pulse propagates along -z with its electric field along x (linear
polarisation), the electrons move along +z, drawn as a Gaussian bunch of
equally weighted macro-particles (load_particle_profile = gaussian, rms
beam_size w_b in x, y and z), and the two meet at z = 0 at t = 0. Distances
are not to scale.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, FancyArrowPatch

import lec_io
from lec_io import FIGURES

# oblique projection: z recedes up and to the right
ZX, ZY = 0.6*np.cos(np.radians(30)), 0.6*np.sin(np.radians(30))


def proj(x, y, z):
    return x + ZX*z, y + ZY*z


def arrow(ax, p0, p1, both=False, color="black", lw=0.8, ms=7):
    style = "<|-|>" if both else "-|>"
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms,
                                 color=color, lw=lw, shrinkA=0, shrinkB=0))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-o", "--outdir", default=FIGURES)
    args = ap.parse_args()
    lec_io.use_style()

    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    ax.set_aspect("equal")
    ax.axis("off")

    L = 1.6          # pulse length (field 1/e half-width), drawing units
    # horizontal: z (beam axis), vertical: x (polarisation), depth: y
    x_e = -4.2       # bunch centre: z = -initial_position * L
    x_l = -x_e       # pulse centre at the start
    w0 = 1.25        # laser waist
    wb = 0.45        # rms bunch size (drawn enlarged)

    # axes through the collision point
    arrow(ax, proj(-7.0, 0, 0), proj(7.3, 0, 0), lw=0.6)
    ax.text(*proj(7.45, 0, 0), r"$z$", va="center")
    arrow(ax, proj(0, 0, 0), proj(0, 2.3, 0), lw=0.6)
    ax.text(*proj(0, 2.45, 0), r"$x$", ha="center")
    arrow(ax, proj(0, 0, 0), proj(0, 0, 2.6), lw=0.6)
    ax.text(*proj(0.1, 0.05, 2.75), r"$y$")
    # z axis shorter than the projection limits

    ax.plot(*proj(0, 0, 0), "k+", ms=6, mew=0.8)
    ax.text(*proj(0.12, -0.42, 0), r"$z=0,\ t=0$", ha="left", va="top")

    # laser pulse: alternating half-cycles of E_x under a Gaussian envelope
    lam = 0.55
    for k in range(-7, 8):
        xc = x_l + k*lam/2
        env = np.exp(-((xc - x_l)/L)**2)
        if env < 0.08:
            continue
        cx, cy = proj(xc, 0, 0)
        color = "tab:red" if k % 2 == 0 else "tab:blue"
        ax.add_patch(Ellipse((cx, cy), 0.42*lam, 2*w0*np.sqrt(env),
                             angle=0, fc=color, ec="none", alpha=0.35 + 0.45*env,
                             zorder=2))
    arrow(ax, proj(x_l + 1.0, -1.85, 0), proj(x_l - 1.0, -1.85, 0))
    ax.text(*proj(x_l, -2.05, 0), "laser pulse, $-z$", ha="center", va="top")
    # field direction and waist
    arrow(ax, proj(x_l - 2.3, 0.15, 0), proj(x_l - 2.3, 0.95, 0), both=True,
          color="tab:red", lw=0.7, ms=5)
    ax.text(*proj(x_l - 2.45, 0.55, 0), r"$E_x$", ha="right", va="center",
            color="tab:red")
    arrow(ax, proj(x_l + 2.2, 0, 0), proj(x_l + 2.2, w0, 0), both=True,
          lw=0.6, ms=5)
    ax.text(*proj(x_l + 2.35, 0.5*w0, 0), r"$w_0$", ha="left", va="center")
    # pulse length L, field 1/e half-width
    y_l = 1.75
    ax.plot(*zip(proj(x_l, 1.3, 0), proj(x_l, y_l + 0.1, 0)), "k:", lw=0.5)
    ax.plot(*zip(proj(x_l - L, 0.3, 0), proj(x_l - L, y_l + 0.1, 0)), "k:", lw=0.5)
    arrow(ax, proj(x_l, y_l, 0), proj(x_l - L, y_l, 0), both=True, lw=0.6, ms=5)
    ax.text(*proj(x_l - L/2, y_l + 0.12, 0), r"$L$", ha="center", va="bottom")

    # Gaussian bunch: equally weighted macro-particles, rms wb in x, y, z
    rng = np.random.default_rng(3)
    xs, ys, zs = rng.normal(0.0, wb, (3, 500))
    order = np.argsort(-zs)                      # far (large depth) first
    px, py = proj(x_e + zs[order], xs[order], ys[order])
    ax.scatter(px, py, s=1.2, color="tab:blue", alpha=0.8, lw=0, zorder=3)
    edge = 3*wb
    # rms size along x
    arrow(ax, proj(x_e - edge, 0, 0), proj(x_e - edge, wb, 0), both=True,
          lw=0.6, ms=5)
    ax.plot(*zip(proj(x_e - edge - 0.1, 0, 0), proj(x_e - 0.3, 0, 0)), "k:", lw=0.4)
    ax.text(*proj(x_e - edge - 0.12, 0.5*wb, 0), r"$w_b$", ha="right",
            va="center")
    ax.text(*proj(x_e - 0.7, -edge - 0.15, 0), "equally weighted\nmacro-electrons",
            ha="right", va="top")
    arrow(ax, proj(x_e + 0.6, 2.2, 0), proj(x_e + 2.6, 2.2, 0))
    ax.text(*proj(x_e + 1.6, 2.35, 0), "electrons, $+z$", ha="center", va="bottom")

    # initial distance
    y_d = -2.0
    ax.plot(*zip(proj(x_e, -edge - 0.2, 0), proj(x_e, y_d - 0.1, 0)), "k:", lw=0.5)
    arrow(ax, proj(0, y_d, 0), proj(x_e, y_d, 0), both=True, lw=0.6, ms=5)
    ax.text(*proj(x_e/2, y_d - 0.1, 0), r"initial position $\times L$",
            ha="center", va="top")

    lo = proj(-7.2, -2.55, 0)
    hi = proj(7.6, 2.7, 0)
    hi = (hi[0] + 0.3, hi[1] + 0.2)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    lec_io.save(fig, args.outdir, "setup.png")


if __name__ == "__main__":
    main()
