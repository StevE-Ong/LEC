Output files
============

All outputs are ASCII files in the run directory. The particle and photon outputs have one directory per output and one file ``data.<node>`` per compute node: the first rank of each node collects the data of all ranks on that node and writes it, so ``data.0`` holds the ranks of the first node, ``data.1`` those of the second, and so on (a run on one machine writes only ``data.0``). The number of nodes is printed at start-up and in ``LEC.log``. The histograms and figures are made afterwards in Python (see :ref:`Python <python>`). A run with a deterministic pusher writes:

.. code-block:: text

   run_dir/
   ├── input.dat
   ├── LEC.log                     run log (rank 0)
   ├── trajectory1/ ... trajectory<sample_per_proc>/
   │   └── data.<node>             one sampled particle of every rank of the node
   ├── particles_0/ ... particles_<max_steps>/
   │   └── data.<node>             all particles of the node's ranks at that step
   ├── phtne<job>.dat              photon spectrum (calculate_radiation = true)
   └── pairTT<job>.dat             positron spectrum (to do: disabled)

A run with ``pusher = Stochastic`` writes ``photons/data.<node>`` (one line per emitted photon) instead of ``phtne<job>.dat``.

The column numbers below start at 0, as for ``numpy.loadtxt(..., usecols=[0, 1, ...])`` in :ref:`Python <python>`. In :ref:`gnuplot <gnu>` they start at 1 (``($1)``, ``($2)``, ...).

LEC.log
-------

``LEC.log`` (one per run, written by MPI rank 0) contains:

* the resolved input parameters (every key, including the defaults);
* the derived parameters: peak laser fields, Larmor radius, grid size, time step :math:`\Delta t` ("physical time step interval"), the radiation constants;
* the beam set-up: random seeds, particles per rank, which particles are sampled;
* the progress every 5 % of ``max_steps`` (iteration, simulated time, wall time elapsed);
* for the deterministic pushers with ``calculate_radiation = true``: the electron energy lost to the field ("energy reduction (EM work)"), the radiated energy ("energy reduction (radiation)") and the energy in the spectrum ("total reduction energy"), in joules for the whole bunch;
* a performance summary (initialisation, compute, I/O, communication and post-processing time).

For example:

.. code-block:: text

   Laser Intensity           [W/cm2]   1.0000000000000000E+021
   Peak electric field         [V/m]   86646407888613.594
   Peak magnetic field       [Gauss]   2934593668.6362557
   Larmor radius for light speed [m]   5.7929655412567298E-009
   ...
   physical time step interval     [s]   1.5085847763689400E-019
   ...
     5 % | iteration =       500 | time =  7.5429E-17 s | elapsed =      0.07 s
   ...
   =============== PERFORMANCE SUMMARY ===============
                 Total runtime =   0.57E+00 sec
   ...

Trajectories
------------

``trajectory<i>/data.<node>`` holds sampled particle ``i`` (1 to ``sample_per_proc``) of every MPI rank on node ``<node>``: at every output step (every ``max(1, max_steps/10000)`` steps) one line per rank, in rank order, after a header line. Column 0 is the global rank, so the orbits can be separated (``lec_io.load_trajectories`` does this). For a single electron all ``sample_per_proc`` files contain the same electron; for a bunch there are ``sample_per_proc`` :math:`\times` (number of ranks) trajectories, and for a Gaussian bunch sample 1 of rank 0 is the particle closest to the beam axis. The columns are:

.. list-table::
   :header-rows: 1

   * - 0
     - 1
     - 2, 3, 4
     - 5, 6, 7
     - 8
     - 9
   * - MPI rank
     - time [s]
     - x, y, z [m]
     - :math:`p_x, p_y, p_z` [:math:`mc`]
     - total energy [eV]
     - :math:`\chi_e`

The electrons move along :math:`+z` and the laser along :math:`-z`, with :math:`E_x` for linear polarisation (see :ref:`laser fields <laser>`). Older trajectory files are one per rank, without the rank column (9 columns); those with 8 or 7 columns (no :math:`p_z`) are in the frame of the laser (laser along :math:`+x`). ``lec_io.load_orbit`` reads all of them.

For example, ``trajectory1/data.0`` of ``examples/Data_baseline_full`` (one rank):

.. code-block:: text

   # rank t[s] x[m] y[m] z[m] px py pz [gamma*beta] energy[eV] Xi
          0    -0.832579E-13    -0.383394E-16     0.000000E+00    -0.499547E-04    -0.496117E-06     0.000000E+00     0.196692E+03     0.100511E+09     0.163635E-08
          0    -0.831825E-13    -0.296044E-15     0.000000E+00    -0.499095E-04    -0.186259E-05     0.000000E+00     0.196692E+03     0.100511E+09     0.283937E-08
   ...

The trajectories resolve the electron energy in time much better than the snapshots: with the Stochastic pusher the energy drops in steps, one per emitted photon.

Particle snapshots
------------------

``particles_<step>/data.<node>`` holds all particles of the ranks on node ``<node>`` (rank by rank) at step 0, every ``diagnostic_period`` steps (default ``max_steps/100``) and at the last step. Two header lines give the step and the time:

.. code-block:: text

   # step = 0   t [s] =  -8.3333333E-14
   # x[m] y[m] z[m] px py pz [gamma*beta] weight[electrons]
     5.0000000E-05   0.0000000E+00   0.0000000E+00  -1.9669217E+02  -0.0000000E+00   0.0000000E+00   1.0000000E+00

.. list-table::
   :header-rows: 1

   * - 0
     - 1
     - 2
     - 3
     - 4
     - 5
     - 6
   * - x [m]
     - y [m]
     - z [m]
     - :math:`p_x` [:math:`mc`]
     - :math:`p_y` [:math:`mc`]
     - :math:`p_z` [:math:`mc`]
     - weight [electrons]

The weights of all ranks add up to ``electron_number``. The mean energy against time, the energy distribution and the transverse :math:`(p_x, p_y)` distribution are computed from them by ``lib/python/plot_particles.py``.

Photons (Stochastic pusher)
---------------------------

With ``pusher = Stochastic`` every emitted photon is written to ``photons/data.<node>``, one line per emission, after a header line. Each rank buffers its photons and the node's first rank appends them every ``max(1, max_steps/10000)`` steps and at the last step, so the lines are in time order only within each rank's block. Photons are not tracked after emission. The columns are:

.. list-table::
   :header-rows: 1

   * - 0
     - 1, 2, 3
     - 4
     - 5, 6, 7
     - 8
     - 9
   * - time [s]
     - x, y, z [m]
     - photon energy [eV]
     - :math:`p_x, p_y, p_z` of the electron after the emission [:math:`mc`] (the photon moves along it)
     - :math:`\chi_e` at emission
     - weight [electrons]

Each line is one macro-photon carrying the weight of its electron. A histogram of the photon energies in bins of width :math:`\Delta E` is therefore never between 0 and weight/:math:`\Delta E`: a bar at that level holds a single macro-photon and its height says nothing about the spectrum. Average several runs with different ``qed_seed`` to resolve the high-energy tail.

Photon spectrum (deterministic pushers)
---------------------------------------

With ``calculate_radiation = true``, Lorentz, Sokolov and Landau-Lifshitz runs write ``phtne<job>.dat`` (e.g. ``phtne001.dat``) at the end of the run. It is computed from the stored emission history of every particle with the synchrotron spectrum of the local :math:`\chi_e` (see :doc:`models`). It has 6000 rows of width ``electron_energy``/6000, from 0 to the initial electron energy:

+-------------+-------------------------------------------------+-----------------------------------------------------------+
|    0        |   1                                             |   2                                                       |
+=============+=================================================+===========================================================+
| energy [eV] | number of photons per ``energy_bin``            | column 1 :math:`\times` photon energy [:math:`mc^2`]      |
+-------------+-------------------------------------------------+-----------------------------------------------------------+

The numbers are for the whole bunch (``electron_number`` electrons, times ``num_shots``); for a single electron they are per electron. With ``energy_bin = 1.d6`` column 1 is :math:`dN_\gamma/dE` in photons/MeV. The energy integral of the spectrum equals the radiated energy in ``LEC.log`` to 0.1 %. For example, ``examples/Data_baseline_full/phtne001.dat``:

.. code-block:: text

   8333.3333333333321        335.40957173175769        7.8698148566728916
   25000.000000000000        239.49559084658270        9.6214141484185376
   41666.666666666664        138.10604199449128        11.463562130293532
   ...

The radiation angular distribution ``phtnTe<job>.dat`` (:math:`\theta_z`, :math:`\theta_y` [rad], radiated energy [a.u.]) is written by subroutine ``angdis``, which is currently not called.

Positron spectrum
-----------------

(to do) Not written in this version: pair production is disabled (see :ref:`pairs`).

With ``output_pairs = true`` the photon spectrum (``phtne`` of the deterministic pushers, or the photons of the Stochastic pusher) is converted into Bethe-Heitler positrons in a converter target (see :ref:`pair production <pairs>`). ``pairTT<job>.dat`` has the positron energy [eV] in column 0 and the number of positrons per ``energy_bin`` for the whole bunch in column 1.

.. _python:

Python
------

The Python tools are in ``lib/python/``. They need the conda environment of ``LECenv/environment.yml`` (numpy, scipy, matplotlib, `SciencePlots <https://github.com/garrettj403/SciencePlots>`_, and Sphinx for the docs):

.. code-block:: bash

   conda env create -f LECenv/environment.yml
   conda activate LECenv
   python lib/python/plot_particles.py examples/Data_beam_sokolov

All scripts take ``--help``. Run them from anywhere with their path, or put ``lib/python`` on ``PYTHONPATH`` to import ``lec_io``.

Analysis of any run:

- ``plot_particles.py RUN_DIR [-o OUTDIR] [--steps S1 S2 ...]``: from the snapshots, ``energy_evolution.png`` (weighted mean energy against time with the mean deviations above and below it, :math:`\sigma_\pm = \sum_\pm w_i |\gamma_i - \langle\gamma\rangle| / \sum_\pm w_i`, plus the trajectory energies), ``energy_histogram.png`` (first and last snapshot, or ``--steps``) and ``momentum_2d.png`` (transverse :math:`(p_x, p_y)` at the last snapshot); for the Stochastic pusher also ``photon_spectrum.png``.
- ``plot_lec_run.py RUN [RUN ...] [-o FILE] [--spectra] [--normalise]``: trajectory, electron energy and photon spectrum of one or more runs on one figure. ``phtne`` spectra are drawn as lines, Stochastic photons as a histogram with a dotted one-photon-per-bin level, both in absolute units (photons/MeV per electron). Runs joined with ``+`` (``A+B+C``, several ``qed_seed``) are averaged; ``--normalise`` draws unit-integral shapes.
- ``check_stochastic.py RUN[+RUN...] [--reference QED_RUN]``: energy bookkeeping of Stochastic runs (photon energy against electron energy lost), photon statistics, and the final energy against a QED-assisted run.

Figures of this documentation (defaults are the ``examples/`` decks and ``docs/source/figures``):

- ``plot_single_electron.py``: Lorentz vs Sokolov single electron (``trajectories.png``, ``energies.png``, ``photonnumber.png``, ``spectra.png``).
- ``plot_beam.py [--photon-bin MEV]``: the 600 MeV electron bunch (``energies_beam.png``, ``dist_function.png``, ``photonnumber_beam.png``, ``pair_beam.png`` if the pair runs exist).
- ``plot_load_beam.py RUN_DIR [--final]``: energy distribution of a beam loaded from ``load_particle.dat`` against the file, at step 0 (``--final`` adds the last snapshot) (``load_beam.png``).
- ``plot_setup.py``: the set-up schematic of the Overview (``setup.png``).
- ``plot_qfactor.py``: :math:`q(\chi_e)` from ``TABLE/qed_table.dat`` and the radiated power (``qchi.png``).
- ``plot_spectrum_grid.py``: the photon-energy grid of the spectrum table in ``TABLE/qed_table.dat`` (``spectrum_grid.png``, see :ref:`spectrum-grid`).

QED tables:

- ``make_qed_table.py``: builds ``TABLE/qed_table.dat``, the QED table of LEC (emission rate, :math:`q(\chi_e)`, cumulative spectra, Stochastic sampling; scipy, about a minute). See :doc:`developers`.
- ``check_qed_tables.py``: compares ``TABLE/qed_table.dat`` and the way LEC interpolates it with the exact rates (scipy).

The module ``lec_io.py`` reads run directories:

.. code-block:: python

   import numpy as np
   import lec_io

   run = "examples/Data_beam_sokolov"
   steps = lec_io.particle_steps(run)               # snapshot steps, sorted
   t, p = lec_io.load_particles(run, steps[-1])     # time [s], array (N, 7)
   t, mean, hi, lo = lec_io.mean_energy_evolution(run)
   trajectories = lec_io.load_trajectories(run)     # list of (t, energy [eV])
   ph = lec_io.load_photons("examples/Data_beam_stochastic_qed")   # (N, 10) or None
   e, dndE = lec_io.photon_spectrum("examples/Data_beam_stochastic_qed", de=10e6)

   # or directly: trajectory columns t, x, y, z, px, py, pz, energy [eV], chi
   T, x, y, z, px, py, pz, E, chi = np.loadtxt(run + "/trajectory1/data.0", unpack=True)

All figures use the SciencePlots ``science`` and ``ieee`` styles. ``lec_io.use_style()`` sets them, adding ``no-latex`` when no LaTeX installation is found:

.. code-block:: python

   import matplotlib.pyplot as plt
   import scienceplots
   plt.style.use(["science", "ieee"])

.. _gnu:

Gnuplot
-------

For a quick look, use `gnuplot <http://www.gnuplot.info>`_. For example, the energy of the first sampled electron against time, and a photon spectrum:

.. code-block:: text

   gnuplot> plot "trajectory1/data.0" using ($1):($7) with lines
   gnuplot> set logscale y
   gnuplot> plot "phtne001.dat" using ($1):($2) with lines
