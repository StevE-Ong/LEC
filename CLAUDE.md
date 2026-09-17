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
├── TABLE/          QED cross-section tables (vac11.dat is big-endian unformatted)
├── etc/            Environment and helper scripts
│   ├── lec.profile               bash environment setup (sets LEC_TABLE_DIR)
│   ├── compare_outputs.sh        bitwise regression compare of two run dirs
│   ├── convert_namelist_input.py convert old NAMELIST decks to key = value
│   └── multirun.sh               run a numbered series Data1..DataN
├── examples/       Example decks/outputs and Jupyter notebooks
│   └── Data_baseline_{short,full}/  golden regression inputs (+ MD5SUMS)
├── docs/           Sphinx documentation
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

- No `-fconvert=big-endian`: the table OPEN in `setprm` uses `convert='big_endian'`. Do not add unformatted I/O that silently relies on the global flag.
- No `-fallow-argument-mismatch`: MPI is used via `USE mpi` (not `mpif.h`), so MPI calls are type-checked. Keep it that way; nvfortran has no equivalent flag.
- Compile order is the explicit `SRC_FILES` list. Each object depends on the previous one, so editing a file rebuilds everything after it. Without that chain, a stale `.o` built against an old `.mod` links fine but misbehaves at runtime. Do not use `make -j`.

## Running

```bash
echo Data | mpirun -np <N> ./bin/LEC          # run dir from stdin
echo /path/to/run > USE_DATA_DIRECTORY        # or from this file in the CWD
./run_full_simulation.sh -o /path/to/run -n 4 # copy template, build into run dir, run
```

The QED table is found via `$LEC_TABLE_DIR`, then `<run dir>/TABLE/`, then `./TABLE/`; the code aborts with a clear message if none exists.

## Input (`input.dat`)

`key = value` per line, `#` comments, all keys optional (defaults in `set_default_parameters` reproduce `Data/input.dat`). Parsed by `read_input_parameters` / `parse_input_line` / `assign_parameter` in `src/IO.F90`, same pattern as postPIC. Old NAMELIST short names (`ksmax`, `SL`, `iconR`, ...) are accepted as aliases. A deck that still starts with `&PARAM` aborts; convert with `etc/convert_namelist_input.py`. When adding a parameter, update `set_default_parameters`, `assign_parameter`, `echo_parameters`, the converter's `KEYMAP` if it has an old name, `Data/input.dat`, and `docs/source/running.rst`.

## Code architecture

Compile order (from the Makefile):

```
modules.F90     → constants_common (dp kind), random_common (table sizes, Bethe-Heitler
                  arrays), sim_common (~80 physics/state globals), mpi_common,
                  out_common (paths), R_common (radiation arrays, weights, Ne7)
particles.F90   → P_common: particle / particle_list / particle_species types
IO.F90          → io_common: named unit numbers, input parsing, welcome banner
random.F90      → external KISS RNG: random(), rand_init(seed)
linkedlist.F90  → partlist module + external create_photon / push_photons
laser.F90       → laser_common: gaussian, parax (5th-order fields) → AVEX..AVBZ
diagnostic.F90  → diagnostic_common: outorbit, outphtn, avgene, histogram(2d), photon_his
setup.F90       → setup_common: setprm (normalisation, QED table), setbeam, manual_load, pair_init
push.F90        → pusher_common: lorentz, Sokolov, Landau_Lifshitz
radiation.F90   → radiation_common: radiation, qedemmit (stochastic pusher), phemit, qmemit, angdis
pairs.F90       → pairs_common: pairs (Bethe-Heitler conversion)
main.F90        → program main
```

State is almost entirely module globals (a legacy of the F77 origin). Procedures take no arguments and communicate through `sim_common` / `R_common`. Be careful with this when refactoring.

### Main loop (`src/main.F90`)

`set_default_parameters` → `read_input_parameters` → `welcome` → `setprm` → `setbeam` → open `orbt1q..orbt7q`, then per step:

1. Push with the pusher selected by `iconR`: `lorentz` (0), `Sokolov` (1), `Landau_Lifshitz` (2), `qedemmit` (3, stochastic). Each writes `Re(1:11,i)`: position, momentum, work, energy loss, `Xi`, energy.
2. `outorbit` writes the 7 sampled particles (`Ne7`) every `ksout` steps.
3. `outphtn` stores emission data into `phtn(6, step, particle)` if `OutRad = 1`.
4. `avgene` / `histogram` / `histogram2d` for beams (`alpha > 0`).

After the loop: `radiation` (or `photon_his` for the stochastic pusher) builds spectra, then `pairs` if `OutPairs = 1`.

### Normalisation (`setprm`)

`Rm = 17/BL` (Larmor radius at c, BL in Gauss), `Rd = min(Rm/div, pw/div2)`, `dx = (1/div)·Rd/Rd1`, `dt = 0.5·dx`. Momenta are normalised γβ; energies in units of mc² (0.511 MeV). Input is SI; outputs multiply back by `Rx`, `Rt2`, `0.511d6`.

### Parallelism

- MPI: particle decomposition in `setbeam` (`itotal` per rank, offset `jj`). Output files are numbered `jobno + myrank`.
- OpenMP: the `!$omp do` loops in the pushers, `qedemmit` and the histograms are **orphaned**: `main` opens no enclosing parallel region, so they run on one thread. Real threading exists only in the `!$omp parallel do` loops of `radiation` and `angdis`. `OMP_NUM_THREADS > 1` changes the radiation sums' floating-point order, so outputs are not bitwise-reproducible across thread counts.

## Regression testing

Structural changes must keep outputs bitwise-identical at 1 rank / 1 thread:

```bash
make clean && make
S=$(mktemp -d) && cp examples/Data_baseline_short/input.dat $S/
echo $S | OMP_NUM_THREADS=1 mpirun -np 1 ./bin/LEC
etc/compare_outputs.sh examples/Data_baseline_short $S
```

The golden `.dat` outputs are gitignored and kept locally; `MD5SUMS` is tracked. If the local golden files are missing, regenerate them from a trusted commit and check them against `MD5SUMS` (`md5sum -c`, ignoring `input.dat` and the masked header and timer lines of `output001.dat`). `compare_outputs.sh` masks the parameter-echo header and wall-clock timers in `output###.dat`.

## Known quirks — do not "fix" casually

- `qedemmit`, `photon_his`, `wight` (weight), `orbt*q` file names: historical spellings used throughout.
- `kk` is module-global on purpose: the pushers set it as the QED-table index that `phemit` / `qmemit` read.
- Precision kind is `dp`, not postPIC's `wp`, because `wp` is a physics variable (normalised pulse length) in `sim_common`.
- `src/random.F90`: the `COMMON /kisscom/` block is declared `INTEGER(4)` in `random()` but `REAL(4)` in `rand_init()`. This is a real bug, kept deliberately because fixing it changes the random stream (all stochastic results). Fix it only as a deliberate, statistically validated change.
- `angdis` is never called.
- `examples/Data3..5/input.dat` contain unresolved git merge-conflict markers (the sides disagree on `OutRad` and `loadseed`); they are still in the old NAMELIST format.
