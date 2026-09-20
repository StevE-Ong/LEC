# 5×10²² W/cm² — three radiation models

A 100 MeV electron counter-propagating into a 1 µm, 25 µm long, 2 µm waist
pulse at 5×10²² W/cm². The three decks differ only in how the radiation is
treated:

| directory    | `pusher`     | `enable_qed` | model                                |
|--------------|--------------|--------------|--------------------------------------|
| `classical`  | `Sokolov`    | `false`      | classical radiation reaction          |
| `qed`        | `Sokolov`    | `true`       | QED-assisted radiation reaction       |
| `stochastic` | `Stochastic` | `true`       | stochastic QED emission (per photon)  |

Everything else matches `examples/Data_baseline_full/input.dat` apart from
`laser_intensity` and `max_steps`.

## Why `max_steps = 3e7`

The step size follows the Larmor radius at c, `Rm = 17/B_L`, so it shrinks as
1/√I: at 5×10²² it is about 7× smaller than at the 10²¹ baseline. With the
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

`seeds/` is gitignored, like the other run outputs in this repository; the
decks there differ from `stochastic/input.dat` only in `qed_seed`. The figure
is then

```bash
seeds=$(ls -d examples/Data_5e22/seeds/st? | paste -sd+)
python3 examples/plot_lec_run.py \
    "examples/Data_5e22/classical:Classical" \
    "examples/Data_5e22/qed:QED-assisted" \
    "$seeds:Stochastic (8 seeds)" \
    --spectra -o examples/Data_5e22/spectra_5e22.png \
    --title 'Photon spectra at 5×10$^{22}$ W/cm$^2$ (100 MeV electron)'
```

## What the figure shows

`spectra_5e22.png`: the continuous spectra (`phtne###.dat`) as lines and the
stochastic one (`dist_ph###.dat`) as a histogram, both normalised to unit sum
because the two files carry different constants. The stochastic spectrum lies
above both curves below ~7 MeV and cuts off near 9 MeV, while the continuous
ones run past 20 MeV; classical and QED-assisted separate above ~7 MeV, with
the QED-assisted spectrum lower.

`overview_5e22.png`: the same three runs as trajectory, electron energy and
spectra (`plot_lec_run.py` without `--spectra`, one stochastic seed). It shows
the expulsion described below.

## Caveat: the electron does not pass through the focus

At this intensity the laser strength parameter is a₀ ≈ 190, about equal to the
electron's γ ≈ 197, so the pulse expels the electron instead of letting it
cross the focus:

| run        | final energy | max \|y\| | final x  |
|------------|--------------|-----------|----------|
| classical  | 90.9 MeV     | 96 µm     | +105 µm  |
| qed        | 96.8 MeV     | 96 µm     | +104 µm  |
| stochastic | 52–53 MeV    | 142 µm    | −16…−35 µm |

The classical and QED-assisted electrons are turned around (they end at
positive x, travelling back the way they came); the stochastic ones are not.
So part of the difference between the models here is a difference in
trajectory, not only in emission. At the 10²¹ baseline (a₀ ≈ 27) the electron
stays on axis and the three models agree within a few MeV. For a comparison of
emission at a common trajectory, use a higher electron energy so that γ ≫ a₀,
as in `docs/source/figures/photonnumber_beam.png` (600 MeV, 10²²).
