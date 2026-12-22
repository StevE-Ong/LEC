# Changelog

All notable changes to LEC are recorded in this file. The changes are listed
relative to the previous release.

## [3.0.0] - 2026-12-22

This release restructures the code, corrects the QED emission, and changes the
input format, the coordinate frame and the output files. Results of runs with
radiation differ from 2.0.0, and old input decks must be converted.

### Upgrading from 2.0.0

1. Build with `make` instead of `./LEC.cmp`.
2. Convert each NAMELIST deck with
   `etc/convert_namelist_input.py old_input.dat input.dat`.
3. For an electron bunch, set `particle_sample` and check `beam_size`. The
   bunch is now sampled randomly instead of being placed on a weighted grid.
4. Update your analysis scripts to the new files and axes (see the tables
   below). `lib/python/lec_io.py` reads the new outputs and the old
   trajectory files.

### Changed: input

- `input.dat` has one `key = value` per line with `#` comments. The six
  NAMELIST groups are no longer read. All keys are optional.
- Options are given by name instead of integer codes, for example
  `pusher = Sokolov`, `laser_pulse = wavepacket` and `polarization = linear`.
  On/off switches take `true` or `false`.
- The laser pulse is given by `pulse_duration`, the FWHM duration of the
  intensity [s]. It replaces the pulse length `pp` [m].
- The laser spot is given by `spot_fwhm`, the FWHM diameter of the intensity
  [m]. It replaces the waist radius `sp` [m].
- An unknown key, an invalid value, a malformed number or a line without `=`
  stops the run with an error message.

### Changed: coordinate frame

| | 2.0.0 | 3.0.0 |
|---|---|---|
| Laser propagation | +x | -z |
| Electron motion | -x | +z |
| Electric field (linear polarisation) | y | x |

### Changed: output files

| 2.0.0 | 3.0.0 |
|---|---|
| `orbt<i>q<job>.dat` | `trajectory<i>/data.<node>` |
| `output<job>.dat` | `LEC.log` |
| `AveEne`, `dist_fn` | `particles_<step>/data.<node>` snapshots, histograms made in Python |
| `dist_ph` | `photons/data.<node>`, one line per emitted photon (Stochastic) |
| `phtne<job>.dat` | unchanged name, corrected spectrum |

- The trajectory, particle and photon files are written once per compute node
  instead of once per MPI rank. Trajectory files have a header line and the MPI
  rank in the first column.

### Changed: physics and numerics

- One QED table, `TABLE/qed_table.dat`, replaces the `vac*.dat` tables. It is
  built by `lib/python/make_qed_table.py` and checked against the exact rates by
  `lib/python/check_qed_tables.py`. The interpolated rates agree to better than
  0.1 %.
- The Stochastic pusher samples the photon energy from the inverse cumulative
  distribution. It also emits below chi = 1e-3, where 2.0.0 had no emission.
- The radiation-reaction time is 6.266e-24 s (was 6.2e-24 s) and the
  fine-structure constant is 1/137.036 (was 1/137).
- Electron bunches are sampled as equally weighted macro-particles.
- The random numbers come from the Mersenne Twister MT19937 instead of KISS.
  The same seed therefore gives a different run than in 2.0.0.

### Added

- Laser model `gaussian_beam`, a focused Gaussian beam with Rayleigh length,
  wavefront curvature, Gouy phase and longitudinal fields.
- Beam profiles `single`, `gaussian`, `uniform`, `maxwellian` and
  `distribution`, selected with `load_particle_profile`.
- Input keys `particle_sample`, `sample_per_proc`, `diagnostic_period` and
  `temperature`.
- Single-precision build with `make PRECISION=single`. Double precision remains
  the default and is recommended.
- OpenMP threading of the Lorentz, Sokolov and Landau-Lifshitz pushers, with
  results independent of the number of threads.
- Progress lines every 5 % of the run and a performance summary in `LEC.log`.
- Search for the QED table in `$LEC_TABLE_DIR`, the run directory and the
  current directory, so LEC can run from any location.
- `run_full_simulation.sh` to build, run and plot in one step, and
  `etc/multirun.sh` for a series of runs.
- Python tools in `lib/python` for reading, plotting and checking runs.
- Example decks for single electrons, electron bunches and a comparison of three
  radiation models at 5e22 W/cm2.
- Regression tests with `etc/compare_outputs.sh` and two baseline decks.
- Rewritten documentation with pages on the input, the outputs, the physics
  models and the examples.

### Fixed

- The lookup of the QED table was up to 1.5 grid columns off in chi. The
  radiated power was up to 10 % too high at large chi, and the spectrum in
  `phtne` held about 14 % more energy than the electrons radiated. The two
  energies now agree to 0.1 %.
- The seeds of the random number generator were rounded to single precision, so
  nearby seeds could give identical runs.
- Run directories with long paths no longer crash the code.
- An error on one MPI rank now stops all ranks instead of leaving them hanging.

### Removed

- Bethe-Heitler pair production (`OutPairs`).
- The static background field (`background`).
- Input in NAMELIST format, the build script `LEC.cmp` and `LEC_multirun.jcf`.
- The Jupyter notebooks, replaced by the scripts in `lib/python`.

### Internal

- The fixed-form sources (`src/*.f`) are now free-form Fortran 90 with one
  module per file, and `make` compiles them separately.

## [2.0.0] - 2020-07-21

Previous release. No changelog was kept for this and earlier versions.
