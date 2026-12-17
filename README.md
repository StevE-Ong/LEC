Particle code for laser-electron collision
==========================================
[![Language](https://img.shields.io/badge/language-Fortran90-blue.svg)](https://fortran-lang.org)
[![License](https://img.shields.io/badge/License-BSD%202--Clause-orange.svg)](https://opensource.org/licenses/BSD-2-Clause)

## Overview
- This package contain particle code for simulating laser-electron collision
- Free software: BSD license
- [Documentation](https://lec.readthedocs.io/en/latest/)

## Features
This code includes the following features:
- Radiation Reaction (RR)
  - Landau-Liftshitz (LL)
  - Sokolov (SKL)
  - Stochastic (SCS)
- Classical and QED-assisted model for LL & SKL
- Radiation model
  - Nonlinear Compton Scattering
- Simulating a single electron or an electron bunch
- Calculating radiation spectrum and photon number distribution
- Calculating radiation angular distribution (currently not active)
- Pair production
  - Bethe-Heitler
  - nonlinear Breit-Wheeler (to do)  
- Laser field beyond paraxial approximation up to fifth order
- Spatial and temporal Gaussian shape laser pulse (Linear & Circular polarisation)
- Load electron beam energy distribution from experimental data
## QuickStart
To begin, the following dependencies are required:
#### Dependencies:
- fortran compiler (e.g. gfortran)
- Message Passing Interface, MPI (e.g. OpenMPI)
- OpenMP 

#### Build:
```
make                  # -> bin/LEC   (make clean to remove build files)
make gpu-nvidia       # NVIDIA HPC SDK, OpenMP offload (cc >= 7.0) -> bin/LEC-gpu-nvidia
```
#### Running simulation:
```
echo Data | mpirun -np 32 ./bin/LEC
```
where `Data` is a folder containing the `input.dat` file (`key = value` lines; see `Data/input.dat`). To set the number of threads, `export OMP_NUM_THREADS=n`. To run from outside the code directory, `export LEC_TABLE_DIR=/path/to/LEC/TABLE`.

Build and run into a fresh directory in one step:
```
./run_full_simulation.sh -o /path/to/run_dir -n 4
```
To run a numbered series `Data1` ... `DataN`:
```
etc/multirun.sh -p /path/to/Data -s 1 -e N -n 32
```
#### Python tools
The Python tools in `lib/python/` (plots in the SciencePlots science + ieee style, particle and photon histograms, QED table checks) and the docs build (Sphinx) run in a conda environment:
```
conda env create -f LECenv/environment.yml
conda activate LECenv
```
#### Old input files
Input decks in the old NAMELIST (`&PARAM1` ...) format are no longer read. Convert them with:
```
etc/convert_namelist_input.py old_input.dat input.dat
```

## Developers
Ong Jian Fuh

Toseo Moritaka

The code are used for the following publications:
- J. F. Ong, T. Moritaka, and H. Takabe, Radiation Reaction in the interaction of Ultraintense laser with matter and gamma ray source, Physics of Plasmas 23, 053117 (2016).
- J. F. Ong, T. Moritaka, and H. Takabe, The suppression of radiation reaction and laser field depletion in laser-electron beam interaction, Physics of Plasmas 25, 033113 (2018).
- J. F. Ong, T. Moritaka, and H. Takabe, Optimizing the energies conversion in laser-electron beam collision, Physics of Plasmas 26, 033102 (2019).
- T. Moritaka et-al., J. Phys. Conf. Ser. 454 012016 (2013).
