# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this project is

**LEC** (Laser Electron Collision, v-2.0.0) is a Fortran 90 particle code, parallelised with MPI + OpenMP, for simulating an electron (or electron bunch) colliding with an intense laser pulse. Laser fields are analytic functions (Gaussian or 5th-order beyond-paraxial); Maxwell's equations are not solved. It supports radiation reaction (Lorentz, Sokolov, reduced Landau-Lifshitz, stochastic QED emission), photon spectra and angular distributions, and Bethe-Heitler pair production. User docs live in `docs/` (Sphinx, published at lec.readthedocs.io).

The layout and build follow the conventions of the sibling project postPIC (`/home/ong/postPIC`).

## Repository layout

```
LEC/
├── src/            Free-form Fortran 90 sources (one module per file)
├── Data/           Default run directory: input.dat template, load_particle.dat
├── TABLE/          QED tables, big-endian unformatted: vac11.dat (spectra, g(chi)),
│                   qed_sampling.dat (Stochastic rate + inverse CDF, make_qed_sampling_table.py)
├── etc/            Environment and helper scripts
│   ├── lec.profile               bash environment setup (sets LEC_TABLE_DIR)
│   ├── compare_outputs.sh        bitwise regression compare of two run dirs
│   ├── convert_namelist_input.py convert old NAMELIST decks to key = value
│   └── multirun.sh               run a numbered series Data1..DataN
├── examples/       Example decks/outputs (no Python here)
│   ├── Data_baseline_{short,full}/  golden regression inputs (+ MD5SUMS)
│   ├── Data_5e22/  5e22 W/cm2 three-model comparison (README + figures)
│   ├── Data_single_electron_{lorentz,sokolov,stochastic_qed}/  100 MeV electron, 1e22 W/cm2
│   ├── Data_beam_{sokolov,sokolov_qed,stochastic_qed}/  600 MeV beam, 1e22 W/cm2
│   ├── Data_beam_{sokolov_pairs,stochastic_qed_pairs}/  same beam with output_pairs
│   └── P_rad.dat        input of plot_qfactor.py
├── lib/python/     All Python (postPIC layout), SciencePlots 'science'+'ieee' style
│   ├── lec_io.py        readers (trajectory, particles_<step>/, photons/, input.dat),
│   │                    histograms, use_style(), save()
│   ├── plot_particles.py  per-run mean energy / energy & (py,pz) histograms / photon spectrum
│   ├── plot_lec_run.py  trajectory/energy/spectrum figures for run dirs
│   ├── plot_single_electron.py, plot_beam.py, plot_load_beam.py, plot_qfactor.py  docs/source/figures/*.png
│   ├── make_qed_sampling_table.py  builds TABLE/qed_sampling.dat (scipy)
│   ├── check_qed_tables.py  TABLE/*.dat + LEC's interpolation vs exact rates (scipy)
│   └── check_stochastic.py  energy bookkeeping of Stochastic runs vs a QED-assisted run
├── docs/           Sphinx documentation
├── LECenv/        environment.yml only: conda env for the Python tools and docs
                  (users run `conda env create -f LECenv/environment.yml`; never
                  install packages into the repo). No Jupyter notebooks: analysis
                  and figures are Python scripts (*.ipynb is gitignored).
├── bin/, obj/      Build output (generated)
├── Makefile
└── run_full_simulation.sh
```

## Build

```bash
source etc/lec.profile   # optional
make                     # CPU build -> bin/LEC
make DIR=/path           # obj/ and bin/ inside /path
make clean
```

Flags: `mpif90 -O3 -fopenmp -fopt-info -mcmodel=medium -g -fbacktrace -fbounds-check`.

GPU flavor (NVIDIA HPC SDK, OpenMP target offload):

```bash
source etc/lec.profile gpu
make gpu-nvidia                   # -> bin/LEC-gpu-nvidia, -gpu=cc70,cc80,cc90
make gpu-nvidia NVIDIA_CC=cc80    # narrow the target list
```

This is a one-shot whole-program compile, like postPIC's, because separate compilation breaks module-level `declare target` scoping. nvfortran offload requires compute capability >= 7.0. The local workstation GPU (Quadro P4000, cc61) cannot run it: it aborts with "Could not find symbol ... on the device / Rebuild with -gpu=cc61". The GPU binary has only been verified with `OMP_TARGET_OFFLOAD=DISABLED` (host execution of the target regions, numerically equal to the CPU build). **Device execution is still unvalidated**; do that on a cc70+ GPU against the CPU build before trusting GPU results.

- No `-fconvert=big-endian`: the table OPEN in `initialize_simulation` uses `convert='big_endian'`. Do not add unformatted I/O that silently relies on the global flag.
- No `-fallow-argument-mismatch`: MPI is used via `USE mpi` (not `mpif.h`), so MPI calls are type-checked. Keep it that way; nvfortran has no equivalent flag.
- Compile order is the explicit `SRC_FILES` list. Each object depends on the previous one, so editing a file rebuilds everything after it. Without that chain, a stale `.o` built against an old `.mod` links fine but misbehaves at runtime. Do not use `make -j`.

## Running

```bash
echo Data | mpirun -np <N> ./bin/LEC          # run dir from stdin
echo /path/to/run > USE_DATA_DIRECTORY        # or from this file in the CWD
./run_full_simulation.sh -o /path/to/run -n 4 # copy template, build into run dir, run, plot (-p: no plot)
```

The run log is `<run dir>/LEC.log` (one per run, like postPIC's `posPIC.log`). Only rank 0 writes it: `log_unit` opens `log_file_unit` on `/dev/null` for the other ranks, so rank-dependent values (seeds, particle ranges) are logged by rank 0 as rules. `job_number` still numbers the other outputs (`phtne###.dat`, ...).

The QED tables are found by `locate_table` (`setup.F90`) via `$LEC_TABLE_DIR`, then `<run dir>/TABLE/`, then `./TABLE/`; the code aborts with a clear message if one is missing. `qed_sampling.dat` is read only by the stochastic pusher.

## Input (`input.dat`)

`key = value` per line, `#` comments, all keys optional (defaults in `set_default_parameters` reproduce `Data/input.dat`). Parsed by `read_input_parameters` / `parse_input_line` / `assign_parameter` in `src/IO.F90`, same pattern as postPIC. Keys and text values are case-insensitive (values such as `pusher` are lowercased on read). Old NAMELIST short names (`ksmax`, `SL`, `iconR`, ...) are accepted as aliases; `iconR`/`pusher_model` integers map to pusher names. The on/off switches `enable_qed`, `calculate_radiation`, `output_pairs`, `load_particles` are logicals read by `parse_logical`, which accepts only true/false (also `.true.`/`t`); 0/1 or any other value aborts with an error. The converter's `LOGICALS` set rewrites the NAMELIST 0/1 values to `true`/`false`. `check_parameters` aborts on an unknown pusher. A deck that still starts with `&PARAM` aborts; convert with `etc/convert_namelist_input.py`. When adding a parameter, update `set_default_parameters`, `assign_parameter`, `echo_parameters`, the converter's `KEYMAP` if it has an old name, `Data/input.dat`, and `docs/source/running.rst`.

## Code architecture

Compile order (from the Makefile):

```
modules.F90     → constants_common (dp kind), random_common (table sizes, Bethe-Heitler
                  arrays), sim_common (~80 physics/state globals), mpi_common,
                  out_common (paths), R_common (radiation arrays, weights, ne_sample)
IO.F90          → io_common: named unit numbers, input parsing, orbit files, welcome banner
profile.F90     → profile_common: MPI_Wtime step/compute/IO/comm/post-processing timers,
                  progress every 5 % (iteration, simulated time rt*kstep, wall time) to screen
                  and LEC.log, PERFORMANCE SUMMARY in LEC.log (postPIC pattern)
random.F90      → external KISS RNG: random(), rand_init(seed)
laser.F90       → laser_common: laser_field → gaussian_field / parax_field (device-safe);
                  gaussian / parax host wrappers on the globals (used by stochastic)
diagnostic.F90  → diagnostic_common: output_trajectory, outphtn, particle_diagnostic →
                  output_particles (particles_<step>/data.<rank>), output_photons
                  (photons/data.<rank>, stochastic only; also bins emitt3 for pairs)
setup.F90       → setup_common: initialize_simulation (normalisation, QED table),
                  initialize_beam, manual_load, pair_init, log_unit (opens LEC.log)
radiation.F90   → radiation_common: radiation, stochastic (stochastic pusher), phemit, qmemit, angdis,
                  output_radiation_spectrum
push.F90        → pusher_common: push_particles (select case on pusher) →
                  lorentz, sokolov, landau_lifshitz drivers +
                  *_particle kernels (CPU parallel do / GPU target)
pairs.F90       → pairs_common: pairs (Bethe-Heitler conversion)
main.F90        → program main
```

State is almost entirely module globals (a legacy of the F77 origin): most procedures take no arguments and communicate through `sim_common` / `R_common`, often reading scratch values another routine left behind. The pusher kernels and `laser_field` are the exception. Be careful with hidden global reads when refactoring.

### Main loop (`src/main.F90`)

`main.F90` mirrors postPIC's `main.F90`: MPI init → thread count → (GPU build) on-device check → `welcome` → `set_default_parameters` → `read_input_parameters` → `log_unit` → `initialize_profiling` → `initialize_simulation` → `initialize_beam` → `open_orbit_files`, then `do while (kstep <= ksmax)` with step/compute/IO timers around:

1. `push_particles`: the routine selected by `pusher` (`lorentz`, `sokolov`, `landau_lifshitz`, or `stochastic` in `radiation.F90`). Each writes `Re(1:11,i)`: position, momentum, work, energy loss, `Xi`, energy.
2. `output_trajectory` writes the `sample_per_proc` sampled particles (`ne_sample`, set in `initialize_beam`) every `ksout` steps to `trajectory<i>/data.<myrank>` (postPIC layout; independent of `job_number`). Columns: t, x, y, z, px, py, total energy [eV], Xi. `open_orbit_files` creates the directories with `mkdir -p` and opens the files with `newunit=` into `trajectory_unit(:)`.
   For the stochastic pusher `output_photons` appends every emission of the step (`re(9,i) > 0`) to `photons/data.<myrank>` (opened in `open_orbit_files`): t, x, y, z, E_photon [eV], px, py, pz, chi, weight [electrons], and bins it into the per-rank `emitt3` that `pairs` reads.
3. `outphtn` stores emission data into `phtn(6, step, particle)` if `calculate_radiation`, deterministic pushers only (the stochastic pusher allocates no `phtn`).
4. `particle_diagnostic(kstep)`: `output_particles` writes `particles_<kstep>/data.<myrank>` (x, y, z [m], px, py, pz, weight [electrons]; header with step and t) at step 0 (called before the loop), every `diagnostic_period` steps (0 = `ksmax/100`) and at `ksmax`. There are no Fortran histograms any more: the mean-energy evolution, energy and (py,pz) histograms and the stochastic photon spectrum (the old `AveEne`, `dist_fn`, `dist_fn2d`, `dist_ph` files) are computed by `lib/python/lec_io.py` / `plot_particles.py`.

After the loop `kstep` is reset to `ksmax` (post-processing tests `kstep == ksmax`), then `close_orbit_files` → `output_radiation_spectrum` (`radiation` for the deterministic pushers; nothing for the stochastic one) → `pairs` if `output_pairs` → `output_profiling_summary` → `deallocate_array` (in `r_common`).

### Normalisation (`initialize_simulation`)

`Rm = 17/BL` (Larmor radius at c, BL in Gauss), `Rd = min(Rm/div, pw/div2)`, `dx = (1/div)·Rd/Rd1`, `dt = 0.5·dx`. Momenta are normalised γβ; energies in units of mc² (0.511 MeV). Input is SI; outputs multiply back by `Rx`, `Rt2`, `0.511d6`.

### Parallelism

- MPI: particle decomposition in `initialize_beam` (`itotal` per rank, offset `jj`). Output files are numbered `jobno + myrank`.
- OpenMP / GPU: the deterministic pushers (`lorentz`, `Sokolov`, `Landau_Lifshitz` in `push.F90`) loop over particles calling per-particle kernels (`*_particle`) that use only locals plus read-only parameters, and call `laser_field` (`laser.F90`) with explicit arguments. The CPU build runs that loop as `!$omp parallel do`; the GPU build (`-DGPU`) uses `!$omp target teams distribute parallel do` with `map(tofrom:Re)` each step, plus `update_device_parameters` for the `declare target` globals listed at the end of `sim_common`. The kernels' bodies are textually the old loop bodies, and outputs are bitwise-identical at any thread count. After the loop the drivers restore `Xi` (and `ENE` for Sokolov/LL) to the last particle's value, because `output_trajectory` writes the global `Xi`.
- When adding a parameter used inside a kernel: add it to the `USE sim_common, ONLY:` list, the `declare target` list in `sim_common`, and `update_device_parameters`.
- Still host-only / serial: `stochastic` (stochastic pusher; shared KISS RNG state and module-global scratch such as `enn`, `kk`, `ff`, so not thread- or device-safe) and its `!$omp do`, which is orphaned (no enclosing parallel region), Real threading also exists in the `!$omp parallel do` loops of `radiation` and `angdis`; there `OMP_NUM_THREADS > 1` changes the floating-point summation order of the radiation spectra.

## Regression testing

Structural changes must keep outputs bitwise-identical at 1 rank / 1 thread:

```bash
make clean && make
S=$(mktemp -d) && cp examples/Data_baseline_short/input.dat $S/
echo $S | OMP_NUM_THREADS=1 mpirun -np 1 ./bin/LEC
etc/compare_outputs.sh examples/Data_baseline_short $S
```

`compare_outputs.sh` compares `*.dat` and `trajectory*/data.*`.

The golden outputs (`*.dat`, `LEC.log`, `trajectory*/data.0`) are gitignored and kept locally; `MD5SUMS` is tracked. If the local golden files are missing, regenerate them from a trusted commit and check them against `MD5SUMS` (`md5sum -c`; `LEC.log` differs in its wall-clock lines). `compare_outputs.sh` masks, in `LEC.log` (or the old `output###.dat`), the parameter-echo header, the initialization time, the elapsed time of the progress lines and the PERFORMANCE SUMMARY block.

## Code style

Fortran code is lowercase (keywords, identifiers, `!$omp` directives). String literals keep their case (file names such as `phtne001.dat`, `USE_DATA_DIRECTORY`, printed text) and so do comments and `#ifdef` lines (cpp macros are case-sensitive). Prefer structured `do`/`exit` and `select case` over labels and `go to`; build filenames with inline formats (`'(a,i3.3,a)'`) rather than labelled `format` statements.

## Known quirks — do not "fix" casually

- `wight` (weight): historical spelling used throughout. The stochastic pusher was called `qedemmit` until 2026-12-16; old notes and commits use that name.
- Stochastic photon spectra before 2026-12-16 are wrong: `enn` was never cleared, so every step after a particle's first emission stored that photon's energy again in `phtn` and `dist_ph###.dat` (on `Data_beam_stochastic_qed` 58% of the step slots counted as photons, about 3e4 times too many). `stochastic` now sets `enn = 0` per particle per step. In `qmemit`, `w(1)` was uninitialised. For some `kk` the cumulative table sum reaches only about 0.7 with `ff = totals(kk)*3000`, so in about 1% of emissions `rand` misses the table; then `rand` is mapped onto the table's normalised shape instead of reusing a stale `enn`. That table normalisation is itself unresolved. The same change made `photon_his` bin all `min(ksmax/ksoutp, 1000000)` stored slots and made the per-rank QED seed overflow-safe (integer(8), mod 2**31-1; unchanged below rank ~106). Electron energies barely move (final mean 248.50 → 248.71 MeV on that deck); photon figures from older runs need regenerating.
- Photons are never tracked as particles: the Stochastic pusher writes each emission to `photons/data.<rank>` (until 2026-12-16 `photon_his` binned them into `dist_ph###.dat`). `src/linkedlist.F90` (photon list) and `src/particles.F90` (`p_common` types) were deleted on 2026-09-20 with the obsolete `produce_photons` switch, which `assign_parameter` still accepts with a warning. Runs from before the postPIC trajectory layout wrote `orbt<i>q<jobno>.dat` (same columns); `lib/python/plot_lec_run.py` still reads those. That script plots `phtne###.dat` as a line and the binned `photons/` as a histogram, draws both in absolute units, dN/dE [photons/MeV per electron] averaged over runs (`phtne` column 2 is per `energy_bin` per electron; its energy integral equals the radiated energy in LEC.log), with a dotted one-photon-per-bin level for the histogram (`--normalise` for unit-integral shapes), and averages several run directories joined with `+` (several stochastic seeds).
- QED tables and constants (fixed 2026-12-16, checked with `lib/python/check_qed_tables.py` against the formulas of ELI-NP/modifiedBessel). In `vac11.dat` the totals (`totalR/S/C/T`) sit on chi = 1e-3 exp(we0 (k-2)) but the differential arrays on 1e-3 exp(we0 (k-1)); with that alignment the totals are exact. The old code indexed both with `kk = nint(ln(1000 chi)/we0 + 1.5)`, so g(chi) came from a column up to 1.5 grid steps off (up to +10% at large chi) and the deterministic spectrum `phtne###.dat` integrated to 14% more energy than was radiated (now within 0.1%). `chi_index` (`radiation_common`) now gives the grid position; the Sokolov/LL kernels interpolate g(chi) linearly in ln chi, and `radiation` uses the nearest column for both arrays. The stochastic pusher no longer uses `vac11.dat`: `phemit` interpolates W(chi) from `TABLE/qed_sampling.dat` (log-log) and `qmemit` inverts the tabulated CDF of xi^(1/3) (exact to < 1e-3 in W and mean photon energy at every chi). The old `qmemit` midpoint-summed `diffR` on a 1/3000 grid (CDF ended at 0.76 at chi = 2e-3), returned the upper sub-bin edge (+60% mean photon energy at small chi) and took W from the column below chi. Below chi = 1e-3 (the table's first column) the stochastic pusher used to emit nothing; it now scales that column classically (W ~ chi, xi ~ chi; 0.1% / 0.5% accurate), like the deterministic pushers' g = 1. Recoil now subtracts the photon momentum enn*gamma from |u| (was |u|(1-enn)). `palf` is tau0 = 2 r_e/(3c) = 6.266425e-24 s (was 6.2e-24) and 1/alpha is `alpha_inv` = 137.036 (was 137; `pairs.F90` still uses 137). Outputs of every radiating pusher changed with this; the baselines were regenerated.
- `kk` is module-global on purpose: the pushers set it as the QED-table index that `phemit` / `qmemit` read.
- Precision kind is `dp`, not postPIC's `wp`, because `wp` is a physics variable (normalised pulse length) in `sim_common`.
- `src/random.F90` (KISS): `rand_init` seeds the INTEGER(4) `/kisscom/` state and discards 64 draws. Before that fix the state was declared REAL(4) in `rand_init`, which rounded seeds (nearby seeds gave identical streams) and correlated ranks' first draws. Outputs of stochastic runs from before that commit are not reproducible with the current code; statistically they agree (see the commit message).
- `angdis` is never called.
