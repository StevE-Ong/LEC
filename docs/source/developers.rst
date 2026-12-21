Developers
==========

This code was originally written by `T. Moritaka <https://www.researchgate.net/profile/Toseo_Moritaka>`_ and extended by `J. F. Ong <https://www.researchgate.net/profile/Jian_Fuh_Ong>`_.

The first results of this code were published in Ref. :cite:`mypop`. The code was then extended to particle-in-cell (PIC) simulation :cite:`mypop2,mypop3`. The code in Ref. :cite:`Moritaka2013` is not for laser-beam interaction, but its routine converting gamma photons from particles to the mesh is partially relevant to the present code.

Code structure
--------------

The sources are free-form Fortran 90, one module per file, compiled in this order (``SRC_FILES`` in the ``Makefile``):

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - File
     - Content
   * - ``modules.F90``
     - ``constants_common`` (kind ``dp``), ``random_common`` (table sizes, Bethe-Heitler and sampling tables), ``sim_common`` (physics and state globals), ``mpi_common``, ``out_common`` (paths), ``r_common`` (particle arrays, weights, sampled particles)
   * - ``IO.F90``
     - ``io_common``: unit numbers, input parsing (``read_input_parameters``, ``assign_parameter``), trajectory and photon files, welcome banner
   * - ``profile.F90``
     - ``profile_common``: timers, progress lines, performance summary
   * - ``random.F90``
     - Mersenne Twister MT19937 random number generator ``random()``, ``rand_init(seed)``
   * - ``laser.F90``
     - ``laser_common``: ``laser_field`` → ``wavepacket_field`` / ``gaussian_beam`` / ``parax_field``
   * - ``diagnostic.F90``
     - ``diagnostic_common``: ``output_trajectory``, ``outphtn`` (emission history), ``particle_diagnostic`` → ``output_particles``, ``output_photons``
   * - ``setup.F90``
     - ``setup_common``: ``initialize_simulation`` (normalisation, QED tables, ``locate_table``), ``initialize_beam`` (``load_single``, ``load_gaussian``, ``load_point_source`` for the uniform, maxwellian and distribution profiles, ``load_from_distribution``), ``pair_init``, ``log_unit``
   * - ``radiation.F90``
     - ``radiation_common``: ``radiation`` (spectrum ``phtne``), ``stochastic`` (Stochastic pusher) with ``phemit`` / ``qmemit``, ``chi_index``, ``angdis`` (not called)
   * - ``push.F90``
     - ``pusher_common``: ``push_particles`` → ``lorentz``, ``sokolov``, ``landau_lifshitz`` drivers and their per-particle kernels ``*_particle``
   * - ``pairs.F90``
     - ``pairs_common``: Bethe-Heitler conversion ``pairs``
   * - ``main.F90``
     - main program and time loop

The main program initialises MPI, reads ``input.dat``, opens ``LEC.log``, sets up the simulation and the beam, writes the step-0 snapshot, and then loops over ``max_steps``: push the particles, write the trajectories (and the Stochastic photons), store the emission history (``outphtn``), write the snapshots. After the loop it computes the spectrum (deterministic pushers), the pairs and the performance summary.

Most of the state is module globals (a legacy of the FORTRAN77 origin): many procedures take no arguments and read values another routine left in ``sim_common`` or ``r_common``. The per-particle kernels and ``laser_field`` are the exception: they use only their arguments, locals and read-only parameters. ``kk`` is a global on purpose: the pushers set it for ``phemit`` / ``qmemit``. The precision kind is ``dp`` (``wp`` is a physics variable, the normalised pulse length): double by default, single with ``-DSINGLE_PRECISION`` (``make PRECISION=single``, see :ref:`precision`). Write real literals as ``1.0_dp`` / ``1.0e-3_dp`` (not ``1.d0``), conversions as ``real(x,dp)`` (not ``dble``) and use the generic intrinsics (``sqrt``, ``exp``, ``nint``, not ``dsqrt``, ``dexp``, ``idnint``), so the code compiles in both precisions. ``r8`` is always double: use it for wall-clock times and for reading the QED table, which is stored in double. MPI transfers of ``real(dp)`` use ``mpi_wp`` (``mpi_common``). A double build must stay bitwise identical to the baselines. The historical spelling ``wight`` (weight) is used throughout.

Parallelisation
---------------

* MPI: particle decomposition in ``initialize_beam`` (``itotal`` particles per rank, offset ``jj``); the spectra are summed with ``mpi_allreduce``. Only rank 0 writes ``LEC.log``. ``setup_node_communicator`` groups the ranks by compute node (``node_comm``); the trajectory, particle and photon files are one per node, ``data.<node>``, written by the node's first rank (``node_rank == 0``) after ``mpi_gather``/``mpi_gatherv`` or chunked send/receive from the other ranks of the node.
* OpenMP: the deterministic pushers loop over the particles with ``!$omp parallel do`` around the kernels. Their results are bitwise identical at any thread count. The loops in ``radiation`` are also threaded, which changes the summation order of the spectrum.
* The Stochastic pusher runs serially on each rank: it shares the random number state and global scratch variables, so it is not thread-safe.

Adding an input parameter
-------------------------

Update ``set_default_parameters``, ``assign_parameter`` and ``echo_parameters`` (``src/IO.F90``), the ``KEYMAP`` of ``etc/convert_namelist_input.py`` if it has a NAMELIST alias, ``Data/input.dat`` and :doc:`running`.

QED tables
----------

All QED data are in one file, ``TABLE/qed_table.dat``, built by ``lib/python/make_qed_table.py`` (scipy, about a minute) from the emission rate in :doc:`models`. On 200 points :math:`\chi_n = 10^{-3} e^{w_0 n}`, :math:`w_0 = \ln(10^6)/199`, it holds:

.. list-table::
   :header-rows: 1
   :widths: 25 45 30

   * - Fortran array
     - Content
     - Used by
   * - ``w_samp(n+1)``
     - emission rate :math:`W(\chi_n)`
     - ``phemit`` (Stochastic)
   * - ``s_samp(m, n+1)``
     - :math:`\xi^{1/3}` at cumulative probability :math:`u_m = 1 - (1 - t_m)^4`, :math:`t_m` uniform (1024 points)
     - ``qmemit`` (Stochastic)
   * - ``q_tab(n+1)``
     - :math:`q(\chi_n)`, set to 1 when ``enable_qed = false``
     - Sokolov and Landau-Lifshitz kernels
   * - ``spec_tab(m, n+1, k)``
     - cumulative photon number (:math:`k = 1, 3`) and energy (:math:`k = 2, 4`) below :math:`\xi_m`, per radiated energy, quantum (1, 2) and classical (3, 4), at :math:`g(\xi_m) = m/1023`, :math:`g(\xi) = [\xi^{1/3} + 1 - (1-\xi)^{1/3}]/2`
     - ``radiation`` (spectrum ``phtne``), linear in :math:`\xi` between the nodes :math:`\xi_m` (``xi_node``, computed at start-up)

The file is big-endian Fortran unformatted, opened with ``convert='big_endian'``; ``initialize_simulation`` checks its header and :math:`\chi` range. ``chi_index`` in ``radiation.F90`` gives the position of a :math:`\chi_e` on the grid. ``lib/python/check_qed_tables.py`` compares the table and LEC's interpolation with the exact rates (all agree to better than :math:`10^{-3}`).

Regression tests
----------------

Structural changes must keep the outputs bitwise identical at 1 rank and 1 thread:

.. code-block:: bash

   make clean && make
   S=$(mktemp -d) && cp examples/Data_baseline_short/input.dat $S/
   echo $S | OMP_NUM_THREADS=1 mpirun -np 1 ./bin/LEC
   etc/compare_outputs.sh examples/Data_baseline_short $S

``compare_outputs.sh`` compares the ``*.dat`` files and ``trajectory*/data.*``, and ``LEC.log`` with the timing lines masked. ``Data_baseline_full`` is the longer test. The reference outputs are not in git; ``MD5SUMS`` in each baseline directory is. Changes of the physics change the outputs: regenerate the baselines and ``MD5SUMS`` and say so in the commit.

Documentation
-------------

The docs are built with Sphinx from ``docs/source`` (``conda activate LECenv``):

.. code-block:: bash

   sphinx-build -b html docs/source docs/build/html

For a live preview that rebuilds on every save, run ``sphinx-autobuild docs/source docs/build/html`` and open http://127.0.0.1:8000.

Read the Docs builds them from the repository with ``.readthedocs.yaml`` and ``docs/requirements.txt``; ``latest`` follows the default branch. The figures in ``docs/source/figures`` are made by the scripts in ``lib/python`` (see :ref:`Python <python>`).

Citation
--------

To cite this work, use the following BibTeX code:

.. code-block:: bibtex

   @Article{LEC2016,
   author	= {J. F. Ong and W. R. Teo and Toseo Moritaka and H. Takabe},
   title	= {Radiation reaction in the interaction of ultraintense
		  laser with matter and gamma ray source},
   journal	= {Physics of Plasmas},
   volume	= {23},
   number	= {5},
   pages	= {053117},
   year		= {2016},
   doi		= {10.1063/1.4952626},
   url		= { http://dx.doi.org/10.1063/1.4952626}
   }

References
----------

.. bibliography::
