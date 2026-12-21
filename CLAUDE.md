# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this project is

**LEC** (Laser Electron Collision, v-3.0.0) is a Fortran 90 particle code, parallelised with MPI + OpenMP, for simulating an electron (or electron bunch) colliding with an intense laser pulse. Laser fields are analytic functions (Gaussian or 5th-order beyond-paraxial); Maxwell's equations are not solved. It supports radiation reaction (Lorentz, Sokolov, reduced Landau-Lifshitz, stochastic QED emission), photon spectra and angular distributions, and Bethe-Heitler pair production. User docs live in `docs/` (Sphinx, published at lec.readthedocs.io).

## Repository layout

```
LEC/
├── src/            Free-form Fortran 90 sources (one module per file)
├── Data/           Default run directory: input.dat template, load_particle.dat
├── TABLE/          qed_table.dat: the QED table, big-endian unformatted (rate W, q(chi),
│                   cumulative spectra, Stochastic inverse CDF; make_qed_table.py)
├── etc/            Environment and helper scripts
│   ├── lec.profile               bash environment setup (sets LEC_TABLE_DIR)
│   ├── compare_outputs.sh        bitwise regression compare of two run dirs
│   ├── convert_namelist_input.py convert NAMELIST decks to key = value
│   └── multirun.sh               run a numbered series Data1..DataN
├── examples/       Example decks/outputs (no Python here)
│   ├── Data_baseline_{short,full}/  golden regression inputs (+ MD5SUMS)
│   ├── Data_5e22/  5e22 W/cm2 three-model comparison (README + figures)
│   ├── Data_single_electron_{lorentz,sokolov,stochastic_qed}/  100 MeV electron, 1e22 W/cm2
│   ├── Data_beam_{sokolov,sokolov_qed,stochastic_qed}/  600 MeV beam, 1e22 W/cm2
│   └── Data_beam_{sokolov_pairs,stochastic_qed_pairs}/  same beam with output_pairs (to do: pairs disabled)
├── lib/python/     All Python, SciencePlots 'science'+'ieee' style
│   ├── lec_io.py        readers (trajectory, particles_<step>/, photons/, input.dat),
│   │                    histograms, use_style(), save()
│   ├── plot_particles.py  per-run mean energy / energy & (py,pz) histograms / photon spectrum
│   ├── plot_lec_run.py  trajectory/energy/spectrum figures for run dirs
│   ├── plot_single_electron.py, plot_beam.py, plot_load_beam.py, plot_qfactor.py,
│   │   plot_setup.py, plot_spectrum_grid.py    docs/source/figures/*.png
│   ├── make_qed_table.py  builds TABLE/qed_table.dat (scipy)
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
make PRECISION=single    # -> bin/LEC-single (-DSINGLE_PRECISION, objects in obj/single)
make clean               # removes obj/ (both precisions) and bin/
```

Precision: `dp` (constants_common) is double by default, single with `-DSINGLE_PRECISION`; `run_full_simulation.sh -s` builds and runs the single binary. The sources are precision-generic: literals `1.0_dp`/`1.0e-3_dp`, `real(x,dp)`, generic intrinsics (no `1.d0`, `dble`, `dsqrt`, `idnint`). `r8` is always double (mpi_wtime timers in profile.F90, buffers for reading qed_table.dat). `mpi_wp` (mpi_common) is the MPI type of real(dp). In single precision `random()` returns 23 bits (`(k+1/2)/2^23`, never 0 or 1), and the phtne walk stop tolerance is `max(1e-13, 64 eps)`. Accuracy vs double on the single-electron examples (1e7 steps): final energy within 0.3 %, radiated energy within 0.4 %, but the transverse oscillation phase drifts (step-by-step accumulation of t and positions; dt is below one ulp of z after ~1e6 steps); Stochastic over 120 seeds agrees statistically (65.5 ± 1.0 vs 63.7 ± 0.9 MeV). Not faster on the CPU.

Flags: `mpif90 -O3 -fopenmp -fopt-info -mcmodel=medium -g -fbacktrace -fbounds-check`.

There is no GPU build (the OpenMP target-offload path was removed in v-3.0.0: it was never validated on a device).

- No `-fconvert=big-endian`: the table OPEN in `initialize_simulation` uses `convert='big_endian'`. Do not add unformatted I/O that silently relies on the global flag.
- No `-fallow-argument-mismatch`: MPI is used via `USE mpi` (not `mpif.h`), so MPI calls are type-checked. Keep it that way.
- Compile order is the explicit `SRC_FILES` list. Each object depends on the previous one, so editing a file rebuilds everything after it. Without that chain, a stale `.o` built against an old `.mod` links fine but misbehaves at runtime. Do not use `make -j`.

## Running

```bash
echo Data | mpirun -np <N> ./bin/LEC          # run dir from stdin
echo /path/to/run > USE_DATA_DIRECTORY        # or from this file in the CWD
./run_full_simulation.sh -o /path/to/run -n 4 # copy template, build into run dir, run, plot (-p: no plot)
```

The run log is `<run dir>/LEC.log` (one per run). Only rank 0 writes it: `log_unit` opens `log_file_unit` on `/dev/null` for the other ranks, so rank-dependent values (seeds, particle ranges) are logged by rank 0 as rules. `job_number` numbers the other outputs (`phtne###.dat`, ...).

The QED tables are found by `locate_table` (`setup.F90`) via `$LEC_TABLE_DIR`, then `<run dir>/TABLE/`, then `./TABLE/`; the code aborts with a clear message if it is missing.

## Input (`input.dat`)

`key = value` per line, `#` comments, all keys optional (defaults in `set_default_parameters` reproduce `Data/input.dat`). Parsed by `read_input_parameters` / `parse_input_line` / `assign_parameter` in `src/IO.F90`. Keys and text values are case-insensitive. Only the current key names are accepted: no NAMELIST short names (`ksmax`, `iconR`, `ipl`, ...), no old keys (`pusher_model`, `pulse_shape`, `output_radiation`, `load_particles`, `produce_photons`, `background_field`), no integer codes; an unknown key aborts. The text keys `pusher`, `laser_pulse`, `polarization`, `load_particle_profile` read one lowercased word and `select case` it against the explicit names; anything else aborts via `invalid_value`. The on/off switches `enable_qed`, `calculate_radiation`, `output_pairs` are logicals read by `parse_logical`, which accepts only true/false (also `.true.`/`t`). `check_parameters` aborts on `particle_sample < nprocs` (non-single), `temperature <= 0` for maxwellian, `sample_per_proc < 1` and `diagnostic_period < 0`. A deck that starts with `&PARAM` aborts. Old decks are migrated only by `etc/convert_namelist_input.py` (KEYMAP, integer codes to names via PUSHERS/SHAPES/POLARIZATIONS, `LOGICALS` 0/1 to true/false, profile derived from `loadpar`/`alpha`); do not add aliases back to `assign_parameter`. The field routines use the factor `polar` (0 linear, 1 circular) set from `polarization` in `initialize_simulation`. When adding a parameter, update `set_default_parameters`, `assign_parameter`, `echo_parameters`, the converter's `KEYMAP` if it has a NAMELIST name, `Data/input.dat`, and `docs/source/running.rst`.

## Code architecture

Compile order (from the Makefile):

```
modules.F90     → constants_common (dp kind), random_common (table sizes, Bethe-Heitler
                  arrays), sim_common (~80 physics/state globals), mpi_common,
                  out_common (paths), R_common (radiation arrays, weights, ne_sample)
IO.F90          → io_common: named unit numbers, input parsing, orbit files, welcome banner
profile.F90     → profile_common: MPI_Wtime step/compute/IO/comm/post-processing timers,
                  progress every 5 % (iteration, simulated time rt*kstep, wall time) to screen
                  and LEC.log, PERFORMANCE SUMMARY in LEC.log
random.F90      → Mersenne Twister MT19937 (module mt19937_state) behind the external
                  random() [53-bit, open (0,1)] and rand_init(seed)
laser.F90       → laser_common: laser_field (thread-safe) → wavepacket_field / gaussian_beam / parax_field,
                  both written in the lab frame (laser along -z, E along x)
diagnostic.F90  → diagnostic_common: output_trajectory, outphtn, particle_diagnostic →
                  output_particles (particles_<step>/data.<node>), output_photons
                  (photons/data.<node>, stochastic only; also bins emitt3 for pairs)
setup.F90       → setup_common: initialize_simulation (normalisation, QED table),
                  initialize_beam → load_single / load_gaussian / load_point_source
                  (uniform, maxwellian, distribution → load_from_distribution),
                  pair_init, log_unit (opens LEC.log)
radiation.F90   → radiation_common: radiation, stochastic (stochastic pusher), phemit, qmemit, angdis,
                  output_radiation_spectrum
push.F90        → pusher_common: push_particles (select case on pusher) →
                  lorentz, sokolov, landau_lifshitz drivers +
                  *_particle kernels (OpenMP parallel do)
pairs.F90       → pairs_common: pairs (Bethe-Heitler conversion)
main.F90        → program main
```

State is almost entirely module globals: most procedures take no arguments and communicate through `sim_common` / `R_common`, often reading scratch values another routine left behind. The pusher kernels and `laser_field` are the exception. Be careful with hidden global reads when refactoring.

### Main loop (`src/main.F90`)

`main.F90`: MPI init → thread count → `welcome` → `set_default_parameters` → `read_input_parameters` → `log_unit` → `initialize_profiling` → `initialize_simulation` → `initialize_beam` → `open_orbit_files`, then `do while (kstep <= ksmax)` with step/compute/IO timers around:

1. `push_particles`: the routine selected by `pusher` (`lorentz`, `sokolov`, `landau_lifshitz`, or `stochastic` in `radiation.F90`). Each writes `Re(1:11,i)`: position, momentum, work, energy loss, `Xi`, energy.
2. `output_trajectory` writes the `sample_per_proc` sampled particles (`ne_sample`, set in `initialize_beam`) every `ksout` steps to `trajectory<i>/data.<node>` (independent of `job_number`): `mpi_gather` over `node_comm` to the node root, one row per rank. Columns: global rank, t, x, y, z, px, py, pz, total energy [eV], Xi (header line first). `open_orbit_files` (node roots only) creates the directories with `mkdir -p` and opens the files with `newunit=` into `trajectory_unit(:)` (-1 on other ranks).
   For the stochastic pusher `output_photons` buffers every emission of the step (`re(9,i) > 0`) in `photon_buf`; `flush_photons` (collective over `node_comm`, every `ksout` steps and at `ksmax`) gathers the buffers with `mpi_gatherv` and the node root appends them to `photons/data.<node>`: t, x, y, z, E_photon [eV], px, py, pz, chi, weight [electrons], and bins it into the per-rank `emitt3` that `pairs` reads.
3. `outphtn` stores emission data into `phtn(6, step, particle)` if `calculate_radiation`, deterministic pushers only (the stochastic pusher allocates no `phtn`).
4. `particle_diagnostic(kstep)`: `output_particles` writes `particles_<kstep>/data.<node>` (node root writes its own particles, then receives the other ranks' in chunks of `particle_chunk` rows; x, y, z [m], px, py, pz, weight [electrons]; header with step and t) at step 0 (called before the loop), every `diagnostic_period` steps (0 = `ksmax/100`) and at `ksmax`. The mean-energy evolution, energy and (px,py) histograms and the stochastic photon spectrum are computed by `lib/python/lec_io.py` / `plot_particles.py`.

After the loop `kstep` is reset to `ksmax` (post-processing tests `kstep == ksmax`), then `close_orbit_files` → `output_radiation_spectrum` (`radiation` for the deterministic pushers; nothing for the stochastic one) → (`pairs` if `output_pairs`: (to do) commented out in main.F90; `assign_parameter` warns and forces `output_pairs = false`; pairs.F90 still compiles) → `output_profiling_summary` → `deallocate_array` (in `r_common`).

### Coordinate frame

Electrons move along +z, the laser along -z with its focus at the origin, linear polarisation has E along x. `initialize_beam` centres the beam at z = -initial_position*L; `incident_angle` tilts it about the focus in the z-x plane (`tilt_particle`). `laser_pulse` selects `wavepacket_field` (plane wave with Gaussian envelopes; the old 0th-order "Gaussian"; default, used by all example decks and baselines), `gaussian_beam` (focused paraxial TEM00 beam: zr = k w0^2/2, w(zp), 1/R = zp/(zp^2+zr^2), Gouy atan(zp/zr), first-order E_z/B_z from div = 0, linear or circular; Maxwell residuals ~eps^2, agrees with parax_field to ~1e-3 for w0 = 3 lambda) or `parax_field` (5th order, sech envelope, linear only). All are written directly in this frame (Salamin's xi = x/w0, nu = y/w0, zp = -z). `beam_sigma_z` is the longitudinal spread (`sigmaz`); the NAMELIST names `sigmax/sigmay/sigmaz` refer to the laser frame (laser along +x, E along y, electrons along -x); the converter maps them to `beam_sigma_z/x/y`. A static background field is not supported (`background_field` is an unknown key); the converter drops `background = 0` and stops on any other value. Trajectory files have 9 columns; `lec_io.load_orbit` converts 8- and 7-column files, which are in the laser frame (laser-frame (x, y, z) = (-z, x, -y) here). Angles stored in `phtn` (3, 6; only for the uncalled `angdis`) are measured from +z.

### Normalisation (`initialize_simulation`)

`Rm = 17/BL` (Larmor radius at c, BL in Gauss), `Rd = min(Rm/div, pw/div2)`, `dz = (1/div)·Rd/Rd1`, `dt = 0.5·dz`. The input `pulse_duration` (`tfwhm`) is the intensity FWHM [s]; `initialize_simulation` derives the field-envelope length `pp` = L [m] from it per `laser_pulse` (L = tfwhm·vl/sqrt(2 ln 2) for the exp(-(eta/L)^2) envelopes, tfwhm·vl/(2 asinh 1) for paraxial's sech), and `wp` (normalised L) and `initial_position` (in units of L) follow from `pp`. Likewise `spot_fwhm` (`spfwhm`) is the FWHM diameter of the intensity at focus and `sp` = w0 = spfwhm/sqrt(2 ln 2) (same for all three models: field exp(-r^2/w0^2)). The baseline decks give `pulse_duration` and `spot_fwhm` to 16 digits so that L and w0 are exactly the old 25e-6 m and 2e-6 m. Momenta are normalised γβ; energies in units of mc² (0.511 MeV). Input is SI; outputs multiply back by `Rx`, `Rt2`, `0.511d6`.

### Parallelism

- MPI: particle decomposition in `initialize_beam` (`itotal` per rank, offset `jj`). `setup_node_communicator` (IO.F90, called right after `mpi_init`) splits the ranks per compute node (`mpi_comm_split_type` shared): `node_comm`, `node_rank`, `node_nprocs`, `node_id` (0.. in order of the lowest rank), `num_nodes`, `node_member_ranks` in `mpi_common`. The trajectory, particle and photon files are one per node, `data.<node_id>`, written by `node_rank == 0` (postPIC layout). A run on one machine writes only `data.0`. To test the multi-node path on one machine, temporarily replace the split with `mpi_comm_split(mpi_comm_world, myrank/2, myrank, node_comm, ierr)`. The other outputs are numbered `jobno + myrank`.
- OpenMP: the deterministic pushers (`lorentz`, `Sokolov`, `Landau_Lifshitz` in `push.F90`) loop over particles calling per-particle kernels (`*_particle`) that use only locals plus read-only parameters, and call `laser_field` (`laser.F90`) with explicit arguments. That loop runs as `!$omp parallel do`. Outputs are bitwise-identical at any thread count. After the loop the drivers restore `Xi` (and `ENE` for Sokolov/LL) to the last particle's value, because `output_trajectory` writes the global `Xi`.
- When adding a parameter used inside a kernel: add it to the kernel's `USE sim_common, ONLY:` list.
- Host-only / serial: `stochastic` (stochastic pusher; shared RNG state and module-global scratch such as `enn`, `kk`, `ff`, so not thread-safe) and its `!$omp do`, which is orphaned (no enclosing parallel region), Real threading also exists in the `!$omp parallel do` loops of `radiation` and `angdis`; there `OMP_NUM_THREADS > 1` changes the floating-point summation order of the radiation spectra.

## Regression testing

Structural changes must keep outputs bitwise-identical at 1 rank / 1 thread:

```bash
make clean && make
S=$(mktemp -d) && cp examples/Data_baseline_short/input.dat $S/
echo $S | OMP_NUM_THREADS=1 mpirun -np 1 ./bin/LEC
etc/compare_outputs.sh examples/Data_baseline_short $S
```

`compare_outputs.sh` compares `*.dat` and `trajectory*/data.*`.

The golden outputs (`*.dat`, `LEC.log`, `trajectory*/data.0`) are gitignored and kept locally; `MD5SUMS` is tracked. If the local golden files are missing, regenerate them from a trusted commit and check them against `MD5SUMS` (`md5sum -c`; `LEC.log` differs in its wall-clock lines). `compare_outputs.sh` masks, in `LEC.log` (or `output###.dat`), the parameter-echo header, the initialization time, the elapsed time of the progress lines and the PERFORMANCE SUMMARY block.

## Code style

Real literals are written `1.0_dp` and conversions `real(x,dp)` so the code builds in both precisions (see Build). Fortran code is lowercase (keywords, identifiers, `!$omp` directives). String literals keep their case (file names such as `phtne001.dat`, `USE_DATA_DIRECTORY`, printed text) and so do comments and `#ifdef` lines (cpp macros are case-sensitive). Prefer structured `do`/`exit` and `select case` over labels and `go to`; build filenames with inline formats (`'(a,i3.3,a)'`) rather than labelled `format` statements.

## Known quirks — do not "fix" casually

- `wight` (weight): spelling used throughout.
- `kk` is module-global on purpose: the pushers set it as the QED-table index that `phemit` / `qmemit` read.
- Precision kind is `dp`, not `wp`, because `wp` is a physics variable (normalised pulse length) in `sim_common`.
- Photons are not tracked as particles: the Stochastic pusher writes each emission to `photons/data.<node>`. (`produce_photons` is no longer a key.) `lib/python/plot_lec_run.py` also reads the single-file trajectory layout `orbt<i>q<jobno>.dat` (same columns). It plots `phtne###.dat` as a line and the binned `photons/` as a histogram, both in absolute units, dN/dE [photons/MeV per electron] averaged over runs (`phtne` column 2 is per `energy_bin` per electron; its energy integral equals the radiated energy in LEC.log), with a dotted one-photon-per-bin level for the histogram (`--normalise` for unit-integral shapes), and averages several run directories joined with `+` (several stochastic seeds).
- Stochastic pusher (`stochastic`, `phemit`, `qmemit` in `radiation.F90`): `enn` is reset to 0 per particle per step, so each step records only its own emission. `phemit` interpolates W(chi) log-log from `w_samp`; `qmemit` inverts the tabulated CDF of xi^(1/3) (`s_samp`; exact to < 1e-3 in W and mean photon energy at every chi). Below chi = 1e-3 (the first table column) W and xi are scaled classically (W ~ chi, xi ~ chi; 0.1 % / 0.5 % accurate), like the deterministic pushers' g = 1. Recoil subtracts the photon momentum enn*gamma from |u|.
- QED table `TABLE/qed_table.dat` (`lib/python/make_qed_table.py`; checked by `lib/python/check_qed_tables.py` against the formulas of ELI-NP/modifiedBessel). All arrays are on chi_n = 1e-3 exp(we0 n) in column n+1 (`chi_index` gives the grid position): `w_samp`, `s_samp` (Stochastic), `q_tab` (q(chi) = radiated power over classical; the Sokolov/LL kernels interpolate it linearly in ln chi) and `spec_tab(m,n,k)`, cumulative photon number / energy per radiated energy (quantum k = 1,2, classical 3,4) at g(xi) = [xi^(1/3) + 1 - (1-xi)^(1/3)]/2 (a node-placement map, not physics: dense at the xi^(-2/3) soft end and the hard cutoff; xi_node is its inverse by bisection at start-up; docs: models.rst `spectrum-grid`). `radiation` fills each phtne bin with the difference of the cumulative spectra at its edges (interpolated linearly in xi between the table nodes `xi_node`, walked along the bin edges with `spec_nodes`; no cube roots per bin), so phtne holds exactly the radiated energy, the xi^(-2/3) soft-photon divergence is integrated exactly into the first bin, steps with chi < 1e-3 are included (scaled classically), and the bin loop stops where the cumulative energy saturates. `compare_outputs.sh` masks the `QED table:` path line of LEC.log.
- Constants: `palf` is tau0 = 2 r_e/(3c) = 6.266425e-24 s and 1/alpha is `alpha_inv` = 137.035999084 (CODATA 2018), used everywhere including the Bethe-Heitler screening term in `pair_init`.
- `src/random.F90` is MT19937 (reference mt19937ar.c: init_genrand, genrand_int32; random() = (a*2^26 + b + 1/2)/2^53, never 0 or 1; 23 bits in single precision). Unsigned 32-bit arithmetic is done in int64 masked to 32 bits; `mt_int32()` reproduces std::mt19937 (seed 5489: 3499211612, ..., 10000th 4123659995). Over 272 seeds of `Data_single_electron_stochastic_qed` the mean final energy is 64.29 ± 0.55 MeV (QED-assisted Sokolov 64.71) with 31.4 photons. Seeds: rank r uses seed*(1+r) mod (2^31-1) for both load_seed and qed_seed (overflow-safe).
- Beam loading (`load_particle_profile`, postPIC-style): `single` (one electron, no random draws, `enum` forced to 1; the regression baselines use it), `gaussian` (x, y, z - z0 normal with rms `beam_size` = wb; pz = u0(1 + sigmaz N), px/py = sigmax/y u0 N), and point sources at (0,0,z0) `uniform` (E flat in (0, em]), `maxwellian` (truncated exp(-E/T), `temperature` [eV], cutoff em), `distribution` (`load_from_distribution`: `load_particle.dat` of any length, kinetic energy [eV] ascending, trapezoid CDF inverted by bisection; sets `em` to the file maximum). Point sources get transverse spreads sigmax/y relative to each |u|, no sigmaz. Each rank draws its own itotal = particle_sample/nprocs particles from its load seed (remainder dropped with a warning); weights are equal, 1/(itotal*nprocs), times `enum` in the outputs. For gaussian, trajectory1 of rank 0 is the particle closest to the axis. N standard normal from `gauss_random` (Box-Muller, one of the pair).
- `angdis` is never called.
