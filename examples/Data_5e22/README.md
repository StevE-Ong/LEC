# 5×10²² W/cm² — three radiation models

A 100 MeV electron counter-propagating into a 1 µm wavelength pulse of
98.12 fs FWHM duration and 2.355 µm FWHM spot (L ≈ 25 µm, w0 ≈ 2 µm) at
5×10²² W/cm². The three decks differ only in how the radiation is
treated:

| directory    | `pusher`     | `enable_qed` | model                                |
|--------------|--------------|--------------|--------------------------------------|
| `classical`  | `Sokolov`    | `false`      | classical radiation reaction          |
| `qed`        | `Sokolov`    | `true`       | QED-assisted radiation reaction       |
| `stochastic` | `Stochastic` | `true`       | stochastic QED emission (per photon)  |

Everything else matches `examples/Data_baseline_full/input.dat` apart from
`laser_intensity` and `max_steps`. The pulse duration and spot size are rounded
to four digits here, which changes L and w0 by less than 0.01 %.

## Why `max_steps = 3e7`

The step size follows the Larmor radius at c, `Rm = 17/B_L`, so it shrinks as
1/√I. At 5×10²² it is about 7× smaller than at the 10²¹ baseline. With the
baseline's 10⁷ steps the run stops at t = +23 fs, with the electron still
inside the pulse and its energy swinging between 50 and 221 MeV. 3×10⁷ steps
carry it to t = +237 fs, well clear of the pulse, where the energy is flat.
A run takes about 35 s (Sokolov) or 12 s (Stochastic) on one core.

## Running

```bash
export LEC_TABLE_DIR=$PWD/TABLE
for c in classical qed stochastic; do
    echo examples/Data_5e22/$c | mpirun -np 1 ./bin/LEC
done
```

A single electron emits too few photons for a smooth stochastic histogram, so
the figure sums eight runs that differ only in `qed_seed`
(17919, 25838, 33757, 41676, 49595, 57514, 65433, 73352 — i.e. 10000 + i·7919
for i = 1..8):

```bash
for i in 1 2 3 4 5 6 7 8; do
    d=examples/Data_5e22/seeds/st$i; mkdir -p $d
    sed "s/^qed_seed .*/qed_seed         = $((10000+i*7919))/" \
        examples/Data_5e22/stochastic/input.dat > $d/input.dat
    echo $d | mpirun -np 1 ./bin/LEC
done
```

`seeds/` is gitignored, like the other run outputs in this repository. The
decks there differ from `stochastic/input.dat` only in `qed_seed`. The figure
is then

```bash
seeds=$(ls -d examples/Data_5e22/seeds/st? | paste -sd+)
python3 lib/python/plot_lec_run.py \
    "examples/Data_5e22/classical:Classical" \
    "examples/Data_5e22/qed:QED-assisted" \
    "$seeds:Stochastic (8 seeds)" \
    --spectra -o examples/Data_5e22/spectra_5e22.png \
    --title 'Photon spectra at 5$\times$10$^{22}$ W/cm$^2$ (100 MeV electron)'
```

## What the figure shows

`spectra_5e22.png` shows the continuous spectra (`phtne###.dat`) as lines and the
stochastic photons (`photons/data.*`, 1 MeV bins, averaged over the 8 seeds)
as a histogram. All are in absolute units, dN/dE in photons per MeV per
electron. The dotted line is one photon in one bin of the 8 runs
(1/8 photon/MeV), the lowest non-zero value the histogram can take.

The stochastic histogram ends near 10 MeV because a single electron emits only
about 100 photons in this pulse, and most are soft. The QED-assisted model gives
133 photons and the stochastic one about 100, since the trajectory differs (see
below). Integrating the
QED-assisted curve gives 3.4 photons above 5 MeV per electron, 0.41 above
10 MeV, 0.06 above 15 MeV and 0.008 above 20 MeV. The curve falls below one
photon per MeV at 5.9 MeV. With one run (`overview_5e22.png`, dotted line at
1 photon/MeV) a photon above ~6 MeV is a matter of luck. With 8 runs about
3 photons above 10 MeV are expected (3 seen above 9 MeV, highest 9.7 MeV).
The tail is still there in the physics. Resolving it to 20 MeV needs
hundreds of seeds or a beam of many electrons (as in
`docs/source/figures/photonnumber_beam.png`, where the stochastic histogram
follows the QED-assisted curve to ~300 MeV and its sparse tail reaches ~450 MeV). Figures made before 2026-12-16
showed the stochastic histogram a decade above the curves with a sharp cut
at 9 MeV. The causes were the stale-photon bug (each photon counted again on every
later step) and a normalisation per bin across different bin widths.

`overview_5e22.png` shows the same three runs as trajectory, electron energy and
spectra (`plot_lec_run.py` without `--spectra`, one stochastic seed, same
absolute units). It shows the expulsion described below.

## Caveat: the electron does not pass through the focus

At this intensity the laser strength parameter is a₀ ≈ 190, about equal to the
electron's γ ≈ 197, so the pulse expels the electron instead of letting it
cross the focus:

| run        | final energy | max \|x\| | final z  |
|------------|--------------|-----------|----------|
| classical  | 85.7 MeV     | 98 µm     | −103 µm  |
| qed        | 96.9 MeV     | 96 µm     | −105 µm  |
| stochastic (8 seeds) | 47–56 MeV | 132–148 µm | −15…+62 µm |

(Numbers from 2026-12-17, in the postPIC frame. Electrons start at negative z
and move along +z, the laser moves along −z with E along x. Classical and QED-assisted
are the 2026-12-16 values rotated. The stochastic seeds were rerun with the
Mersenne Twister generator, so individual runs differ from the KISS ones.)
The classical and QED-assisted electrons are turned around (they end back
at negative z, on the side they came from). The stochastic ones stop near
the focus.
So part of the difference between the models here is a difference in
trajectory, not only in emission. At the 10²¹ baseline (a₀ ≈ 27) the electron
stays on axis and the three models agree within a few MeV. For a comparison of
emission at a common trajectory, use a higher electron energy so that γ ≫ a₀,
as in `docs/source/figures/photonnumber_beam.png` (600 MeV, 10²²).
