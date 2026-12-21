Overview
========

LEC simulates the collision of an electron, or an electron bunch, with an intense laser pulse. The electrons are weighted macro-particles moving under the Lorentz force, with or without radiation reaction. The laser is not depleted by the electrons, which holds unless the bunch charge reaches the nanocoulomb range, so Maxwell's equations are not solved: the laser fields are analytic functions of space and time (see :doc:`models`). Positions, momenta and fields are three-dimensional. The setup is:

.. figure:: /figures/setup.png

   Simulation set-up (not to scale). The laser pulse (length :math:`L`, waist :math:`w_0`, electric field along :math:`x` for linear polarisation) propagates along :math:`-z`; the electrons start at :math:`z = -\mathrm{initial\_position}\times L` and move along :math:`+z`. A Gaussian bunch (``load_particle_profile = gaussian``) is a cloud of equally weighted macro-electrons with rms size :math:`w_b` = ``beam_size`` in :math:`x`, :math:`y` and :math:`z`. Laser and electrons meet at :math:`z = 0` at :math:`t = 0`. Made by ``lib/python/plot_setup.py``.

.. admonition:: Note!

   The electrons are loaded as a single electron, a Gaussian bunch, or a point source with a flat, exponential (Maxwellian) or tabulated energy spectrum (``load_particle_profile``). The macro-particles are equally weighted and move independently: there is no space charge.

.. _features:

Features
========

* Particle pushers

   * Lorentz force without radiation reaction
   * Sokolov (SKL) radiation reaction
   * Reduced Landau-Lifshitz (LL) radiation reaction
   * Stochastic (SCS) photon emission (Monte Carlo QED)

* Classical and QED-assisted radiation reaction for LL and SKL (quantum reduction :math:`q(\chi_e)` of the radiated power)

* Radiation model: nonlinear Compton scattering (synchrotron emission in the local constant field approximation)

* A single electron or an electron bunch, with momentum spread and incident angle

* Photon spectrum: computed from the emission history (LL, SKL) or one record per emitted photon (Stochastic)

* Pair production (to do: disabled in this version)

   * Bethe-Heitler, for the photons converted in a high-Z target
   * nonlinear Breit-Wheeler (*to do*)

* Laser fields: a Gaussian wave packet, a focused Gaussian beam (Rayleigh length, Gouy phase), or 5th-order fields beyond the paraxial approximation; linear or circular polarisation

* Electron energy distribution loaded from a file (e.g. a PIC simulation or an experiment)

* Particle snapshots and per-photon output (one file per MPI rank), analysed with Python

* Radiation angular distribution (*currently not active*)

Dependencies
============

The code is free-form Fortran 90, organised as one module per file in ``src/`` (it originated as FORTRAN77). It uses MPI and OpenMP. To build and run it you need:

* a Fortran compiler (e.g. `gfortran <https://gcc.gnu.org/wiki/GFortran>`_)

   * the Intel Fortran compiler has not been tested.

* an MPI library with Fortran ``mpi`` module (e.g. `OpenMPI <http://www.open-mpi.org>`_). The wrapper ``mpif90`` must be on the ``PATH``.

* OpenMP, shipped with GCC 4.2 and above.

* Python (optional), for the plotting and table tools in ``lib/python/`` and for building these docs. The packages are listed in ``LECenv/environment.yml``:

  .. code-block:: bash

     conda env create -f LECenv/environment.yml
     conda activate LECenv

  The environment is created in conda's own directory, not in the repository. Without conda, install ``numpy``, ``scipy``, ``matplotlib`` and ``scienceplots`` with ``pip``.

QuickStart
==========

LEC runs on Unix systems such as Linux and macOS, from the command line. Download the code with git:

.. code-block:: bash

   git clone https://github.com/StevE-Ong/LEC.git
   cd LEC

The repository contains:

.. code-block:: text

   src/         Fortran sources, one module per file
   Data/        default run directory: input.dat template, load_particle.dat
   TABLE/       QED table qed_table.dat (rates, q(chi), spectra, Stochastic sampling)
   etc/         lec.profile, compare_outputs.sh, convert_namelist_input.py, multirun.sh
   examples/    example decks (see Examples)
   lib/python/  Python readers, plotting scripts and table tools
   LECenv/      environment.yml for the Python tools
   docs/        this documentation (Sphinx)
   Makefile, run_full_simulation.sh

Build
-----

.. code-block:: bash

   source etc/lec.profile   # optional: environment setup (modules, LEC_TABLE_DIR)
   make                     # CPU build -> bin/LEC
   make DIR=/path/to/run    # build obj/ and bin/ inside another directory
   make PRECISION=single    # single-precision build -> bin/LEC-single
   make clean               # removes both builds

The compiler flags are ``-O3 -fopenmp -fopt-info -mcmodel=medium -g -fbacktrace -fbounds-check``. ``-fopenmp`` is required for OpenMP. ``-fbounds-check`` detects out-of-bounds array access and may be removed for production runs. ``-mcmodel=medium`` is needed for the large static tables. The sources are compiled in the order of ``SRC_FILES`` in the ``Makefile``; editing a file rebuilds it and every file after it. Do not use ``make -j``.

.. _precision:

Precision
^^^^^^^^^

All real data are double precision by default. ``make PRECISION=single`` builds ``bin/LEC-single`` with every real in single precision (``-DSINGLE_PRECISION``), with its objects in ``obj/single`` so the two builds never mix. The QED table is still read in double and converted, and the timers stay in double. The precision is printed at start-up and in ``LEC.log``.

Double precision is recommended. On a CPU single precision is not faster (a single-electron run takes the same time). Its accuracy was checked against double on the single-electron examples (1e7 steps):

* Lorentz and Sokolov: final energy within 0.3 %, radiated energy within 0.4 %. The transverse oscillation drifts in phase (up to about half its amplitude for Sokolov), because time and positions are accumulated step by step and one step is below the single-precision resolution of the position after about 1e6 steps.
* Stochastic: over 120 ``qed_seed`` each, final energy 65.5 ± 1.0 MeV (single) vs 63.7 ± 0.9 MeV (double), 30.9 vs 31.6 photons per electron, which agree within the statistical errors. Individual runs differ because the random numbers do: in single precision ``random()`` has 23 bits.

Compare a single-precision run with a double-precision one before trusting it, in particular for trajectories and long runs.

Run
---

.. code-block:: bash

   echo Data | mpirun -np 4 ./bin/LEC

where ``Data`` is the run directory (or a path, e.g. ``examples/Data_single_electron_lorentz``) containing ``input.dat``. Alternatively, write the path into a file named ``USE_DATA_DIRECTORY`` in the current directory. ``-np`` sets the number of MPI processes; the number of OpenMP threads is set with

.. code-block:: bash

   export OMP_NUM_THREADS=4

The particles of a bunch are divided evenly over the MPI processes (see :ref:`electron beam <beam>`). For a single electron use one process: every process would push the same electron. The deterministic pushers also use the OpenMP threads; the Stochastic pusher uses one thread per process, so use MPI processes for it.

The QED table ``qed_table.dat`` is looked up in this order: ``$LEC_TABLE_DIR``, ``<run directory>/TABLE/``, ``./TABLE/``. Running from the code directory needs no extra setup; to run from elsewhere, set ``export LEC_TABLE_DIR=/path/to/LEC/TABLE`` (``etc/lec.profile`` does this). The code stops with a message if it is missing.

Build and run in one step
-------------------------

``run_full_simulation.sh`` copies ``Data/input.dat`` into a run directory (unless one is already there), builds the code into that directory, runs it, and plots the trajectory, electron energy and photon spectrum to ``lec_run.png`` with ``lib/python/plot_lec_run.py`` (``-p`` skips the plot):

.. code-block:: bash

   ./run_full_simulation.sh -o /path/to/run_dir -n 4      # -s: single precision

Multiple simulations
--------------------

Prepare one directory per simulation, each with its own ``input.dat``. ``etc/multirun.sh`` runs a numbered series ``Data1`` ... ``DataN``:

.. code-block:: bash

   etc/multirun.sh -p /path/to/Data -s 1 -e 6 -n 4   # runs /path/to/Data1 ... Data6 on 4 processes

or loop over any directories:

.. code-block:: bash

   for d in examples/Data_single_electron_lorentz examples/Data_single_electron_sokolov; do
       echo "$d" | mpirun -np 1 ./bin/LEC
   done

To repeat a Stochastic run with different random emissions, copy the deck and change ``qed_seed`` (see :doc:`running`).

Screen output
-------------

Every 5 % of ``max_steps`` a progress line gives the iteration, the simulated time and the wall time elapsed. It is printed on screen and written to the run log ``LEC.log`` in the run directory (see :doc:`outputs`), which also ends with a performance summary:

.. code-block:: text

          ###L      ########E    #######C
         ###L      ########E   ##########C
        ###L      ###E       ###C    ###C
       ###L      ########E  ###C
      ###L      ########E  ###C
     ###L      ###E       ###C    ###C
    #######L  ########E   ##########C
   #LASER##  ELECTRON#    COLLISION

   Welcome to Laser Electron Collision code (v-3.0.0)

   *****************************************************
   The code is running on           1  processors
                                    1  threads
   *****************************************************

   Specify output directory
   Output directory: examples/Data_baseline_short/
   Input parameters read successfully
   Profiling system initialized.
   Produce radiation
   Set beam OK
   Total particle           1
   Initialization time:     36.8162 msec
     5 % | iteration =       500 | time =  7.5429E-17 s | elapsed =      0.07 s
    10 % | iteration =      1000 | time =  1.5086E-16 s | elapsed =      0.09 s
   ...
   100 % | iteration =     10000 | time =  1.5086E-15 s | elapsed =      0.55 s
    calculating radiation

   calculation simulation time =   0.57E+00 sec
