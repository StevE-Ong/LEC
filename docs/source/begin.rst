Overview
========

This simulation was developed to simulate the laser-electron bunch collision and written in Fortran. The electrons are described by weighted computational particles and their motion are governed by Lorentz force equation. The laser energy is assumed to be constant, which is true unless the electron charge is in the order of nanoCoulomb. Therefore, Maxwell's equations are not solved and the laser fields are treated as functions in space and time. The particle and laser have three-dimensional components, i.e., :math:`x, y, z, v_{x,y,z}, E,B_{x,y,z}`. Additional :ref:`features <features>` for laser and electron are available. The simulation setup is depicted as follow:

.. figure:: /figures/laser.png

.. admonition:: Note!

   The electron bunch is treated as a two-dimensional sheath. This approximation is valid for near head-on collision. The longitudinal bunch dimension is not supported at the moment. 

.. _features:

Features
========

* Radiation Reaction (RR)

   * Landau-Liftshitz (LL)
   * Sokolov (SKL)
   * Stochastic (SCS)

* Classical and QED-assisted model for LL & SKL

* Radiation model

   * Nonlinear Compton Scattering

* Simulating a single electron or an electron bunch

* Calculating radiation spectrum and photon number distribution

* Calculating radiation angular distribution (currently not active)

* Pair production

   * Bethe-Heitler

   * nonlinear Breit-Wheeler (*to do*)  

* Laser field beyond paraxial approximation up to fifth order

* Spatial and temporal Gaussian shape laser pulse (Linear & Circular polarisation)

* Load electron beam energy distribution from experimental data


Dependencies
============

The code is free-form Fortran 90, organised as one module per file in ``src/`` (it originated as FORTRAN77 with Fortran 90 features). Standard functions of Message Passing Interface (MPI) and OpenMP are used. To install the code, the following dependencies are needed in your PC as well as cluster. Please refer to the links below for the installation of these dependencies.

* fortran compiler (e.g. `gfortran <https://gcc.gnu.org/wiki/GFortran>`_)
   
   * Intel Fortran compiler is not supported yet.

* Message Passing Interface, MPI (e.g. `OpenMPI <http://www.open-mpi.org>`_)

* OpenMP 

   * OpenMP is shipped along with GCC 4.2 and above.

* Python (optional), for the plotting and table tools in ``lib/python/`` and for building these docs. Create the conda environment with ``conda env create -f LECenv/environment.yml`` (see :ref:`Python <python>`).

QuickStart
==========

This code was written on unix based operating system such as macOS and Linux. Installation and execution are performed by using command line. Download the code with git command:

::

   git clone https://github.com/StevE-Ong/LEC.git

or use the Download Zip button.

Build
-----

The build uses ``make`` (the old ``LEC.cmp`` script has been removed). From the code directory:

.. code-block:: bash

   source etc/lec.profile   # optional: environment setup (modules, LEC_TABLE_DIR)
   make                     # CPU build -> bin/LEC
   make DIR=/path/to/run    # build obj/ and bin/ inside another directory
   make clean

The compiler flags are ``-O3 -fopenmp -fopt-info -mcmodel=medium -g -fbacktrace -fbounds-check``. The option ``-fopenmp`` is required for OpenMP. ``-fbounds-check`` detects out-of-bounds array access and may be removed for production runs. ``-mcmodel=medium`` is needed for the large static tables. Source files are compiled in the order listed in ``SRC_FILES`` in the ``Makefile``; editing a file rebuilds it and every file after it.

Run
---

.. code-block:: bash

   echo Data | mpirun -np 32 ./bin/LEC

where ``Data`` is a folder (or a path, e.g. ``examples/Data_single_electron_lorentz``) containing ``input.dat``. Alternatively, write the folder path into a file named ``USE_DATA_DIRECTORY`` in the current directory. The option ``-np`` sets the number of MPI processes. The number of OpenMP threads is set with

.. code-block:: bash

   export OMP_NUM_THREADS=4

The QED tables ``vac11.dat`` and ``qed_sampling.dat`` are looked up in this order: ``$LEC_TABLE_DIR``, ``<run directory>/TABLE/``, ``./TABLE/``. Running from the code directory needs no extra setup; to run from elsewhere, set ``export LEC_TABLE_DIR=/path/to/LEC/TABLE`` (``etc/lec.profile`` does this).

Build and run in one step
-------------------------

``run_full_simulation.sh`` copies ``Data/input.dat`` into a run directory (unless one is already there), builds the code into that directory, runs it, and plots the trajectory, electron energy and photon spectrum to ``lec_run.png`` with ``lib/python/plot_lec_run.py`` (``-p`` skips the plot):

.. code-block:: bash

   ./run_full_simulation.sh -o /path/to/run_dir -n 4

Multiple simulations
--------------------

Prepare one directory per simulation, each with its own ``input.dat``, and loop over them. For example:

.. code-block:: bash

   for d in examples/Data_single_electron_lorentz examples/Data_single_electron_sokolov; do
       echo "$d" | mpirun -np 1 ./bin/LEC
   done

The output starts as follows. Every 5 % of ``max_steps`` a progress line gives the iteration, the simulated time and the wall time elapsed; it is printed on screen and written to the run log ``LEC.log`` in the run directory, which also ends with a performance summary.

::

          ###L      ########E    #######C
         ###L      ########E   ##########C
        ###L      ###E       ###C    ###C
       ###L      ########E  ###C
      ###L      ########E  ###C
     ###L      ###E       ###C    ###C
    #######L  ########E   ##########C
   #LASER##  ELECTRON#    COLLISION

   Welcome to Laser Electron Collision code (v-2.0.0)

   *****************************************************
   The code is running on           1  processors
                                    1  threads
   *****************************************************

   Specify output directory
   Output directory: examples/Data_single_electron_lorentz/
   Input parameters read successfully
   Profiling system initialized.
   Produce radiation
   Set beam OK
   Total particle           1
   Initialization time:    222.2096 msec
     5 %     500000 | time elapsed:         0.55 sec
    10 %    1000000 | time elapsed:         0.88 sec
   .
   .
   100 %   10000000 | time elapsed:         6.88 sec
    calculating radiation
   calculation simulation time =   0.13E+02 sec
