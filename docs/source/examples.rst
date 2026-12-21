.. _examples:

Examples
========

The decks in ``examples/`` are ready to run: ``echo examples/<deck> | mpirun -np <N> ./bin/LEC``. Only the ``input.dat`` (and the README and figures) of each deck is in the repository; the outputs are written next to it.

All example decks use ``laser_pulse = wavepacket``, the plane wave with Gaussian envelopes (see :ref:`laser fields <laser>`), as in earlier LEC versions. To use the focused Gaussian beam, set ``laser_pulse = gaussian_beam``.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Deck
     - Content
   * - ``Data_single_electron_lorentz``, ``Data_single_electron_sokolov``
     - 100 MeV electron, :math:`10^{22}~\mathrm{W cm^{-2}}`, without and with classical radiation reaction
   * - ``Data_single_electron_stochastic_qed``
     - 100 MeV electron, :math:`10^{22}~\mathrm{W cm^{-2}}`, Stochastic pusher
   * - ``Data_beam_sokolov``, ``Data_beam_sokolov_qed``, ``Data_beam_stochastic_qed``
     - 600 MeV bunch of :math:`10^9` electrons, :math:`10^{22}~\mathrm{W cm^{-2}}`: classical, QED-assisted and Stochastic
   * - ``Data_beam_sokolov_pairs``, ``Data_beam_stochastic_qed_pairs``
     - the same bunch with Bethe-Heitler pair production (``output_pairs = true``; to do, disabled in this version)
   * - ``Data_5e22``
     - 100 MeV electron at :math:`5\times10^{22}~\mathrm{W cm^{-2}}`, three models, with its own ``README.md``
   * - ``Data_baseline_short``, ``Data_baseline_full``
     - regression tests (see :doc:`developers`)
   * - ``P_rad.dat``
     - :math:`q(\chi_e)` and radiated power, input of ``plot_qfactor.py``

Single electron: Lorentz vs Sokolov
-----------------------------------

A 100 MeV electron collides head-on with a :math:`10^{22}~\mathrm{W cm^{-2}}`, 0.8 µm laser pulse, without radiation reaction (Lorentz) and with classical radiation reaction (Sokolov). The two decks differ only in the pusher and ``job_number``:

.. code-block:: bash

   job_number       = 1          # sokolov deck: 2
   max_steps        = 10000000
   div              = 128.d0
   div2             = 40.d0
   laser_intensity  = 1.0d22
   laser_wavelength = 0.8d-6
   pulse_length     = 5.6d-6
   spot_size        = 1.44d-6
   laser_pulse      = wavepacket
   electron_energy  = 100.d6
   load_particle_profile = single
   initial_position = 5.d0
   pusher           = Lorentz    # sokolov deck: Sokolov
   enable_qed       = false
   calculate_radiation = true

The figures are made by ``lib/python/plot_single_electron.py``.

The electron trajectory:

.. figure:: /figures/trajectories.png

The electron energy against time:

.. figure:: /figures/energies.png

The radiation spectrum:

.. figure:: /figures/spectra.png

The photon number distribution:

.. figure:: /figures/photonnumber.png

Single electron: Stochastic
---------------------------

``Data_single_electron_stochastic_qed`` follows a 100 MeV electron through a :math:`10^{22}~\mathrm{W cm^{-2}}`, 1 µm pulse with the Stochastic pusher (``qed_seed = 1985``). Plot it with

.. code-block:: bash

   python lib/python/plot_particles.py examples/Data_single_electron_stochastic_qed -o examples/Data_single_electron_stochastic_qed/figures

The electron energy drops in discrete steps, one per emitted photon; between emissions it oscillates in the laser field. In this run the electron emits 27 photons and ends at 57.2 MeV; the photon energies add up to the energy the electron lost to 3 %. Single runs scatter widely: over 272 values of ``qed_seed`` the final energy is :math:`64.3 \pm 9.0` MeV (mean and standard deviation) with 31 photons on average, and the deterministic QED-assisted pusher gives 64.7 MeV. Another ``qed_seed`` gives a different history.

.. figure:: /figures/energies_stochastic.png

   Energy of the Stochastic electron from ``trajectory1/data.0`` (line, every 200 steps) and from the particle snapshots (dots, every ``max_steps/100`` steps).

Electron bunch
--------------

A bunch of :math:`10^9` electrons with 600 MeV collides with a :math:`10^{22}~\mathrm{W cm^{-2}}` laser pulse (:math:`a_0 \approx 70`, well below :math:`\gamma \approx 1175`, so the electrons cross the pulse). The input of ``Data_beam_sokolov`` is:

.. code-block:: bash

   job_number       = 3
   max_steps        = 1000000
   div              = 60.d0
   div2             = 40.d0
   laser_intensity  = 1.d22
   laser_wavelength = 0.82d-6
   pulse_length     = 3.3d-6
   spot_size        = 5.5d-6
   laser_pulse      = wavepacket
   electron_energy  = 600.d6
   load_particle_profile = gaussian
   particle_sample  = 1440
   beam_size        = 1.d-6
   electron_number  = 1.0d9
   beam_sigma_x     = 0.01d0
   beam_sigma_y     = 0.01d0
   beam_sigma_z     = 0.1d0
   pusher           = Sokolov
   enable_qed       = false
   calculate_radiation = true

The longitudinal momentum spread is :math:`10\%` (``beam_sigma_z = 0.1d0``); the transverse ones are small. The three decks differ only in the radiation model: classical Sokolov (``Data_beam_sokolov``), QED-assisted Sokolov (``Data_beam_sokolov_qed``, ``enable_qed = true``) and Stochastic (``Data_beam_stochastic_qed``). The figures are made by ``lib/python/plot_beam.py``.

The bunch has 1440 equally weighted macro-particles, Gaussian with an rms size of 1 µm in x, y and z. Each MPI rank draws its own ``int(1440/nprocs)`` particles, so the bunch (one random sample of the same Gaussian) depends on the number of ranks; 1440 divides evenly over 1 to 6, 8, 9, 10, 12, 15, 16, 18, 20, 24, 30, 32, ... ranks. The deterministic runs need about 3.6 GB of memory per rank for the emission history (``calculate_radiation``).

With 10 ranks (the runs shown here), the bunch starts from a mean of 599 MeV and ends at 177 MeV (classical), 271 MeV (QED-assisted) and 268 MeV (Stochastic). With :math:`\chi_e` up to 0.55 (0.17 on average at emission), the quantum reduction of the emission lowers the energy loss by about a fifth (328 instead of 423 MeV). The Stochastic and QED-assisted energy losses agree to 1.1 %, and the energy of the Stochastic photons equals the energy its electrons lost to 0.04 % (``lib/python/check_stochastic.py``).

.. figure:: /figures/energies_beam.png

   Mean electron energy against time, with the spread of the bunch.

.. figure:: /figures/dist_function.png

   Electron energy distribution before and after the collision.

.. figure:: /figures/photonnumber_beam.png

   Photon spectra of the bunch. The Stochastic photons are binned in 10 MeV bins (``plot_beam.py --photon-bin``). A bar at the dotted level holds a single macro-photon, so above about 300 MeV only the number of bars is meaningful, not their height. The Stochastic tail lies above the QED-assisted curve (electrons that have not emitted yet keep a higher :math:`\chi_e`, see :ref:`Stochastic <stochastic>`) but far below the classical one.

(to do) Pair production is disabled in this version, so these two decks currently run without it (``output_pairs`` is ignored with a warning). ``Data_beam_sokolov_pairs`` and ``Data_beam_stochastic_qed_pairs`` repeat the classical and Stochastic runs with ``output_pairs = true`` and write the positron spectrum ``pairTT<job>.dat`` (figure ``pair_beam.png`` from ``plot_beam.py``). They have not been rerun with the current code.

5×10²² W/cm²: three models
--------------------------

``examples/Data_5e22`` runs a 100 MeV electron into a :math:`5\times10^{22}~\mathrm{W cm^{-2}}` pulse with the classical, QED-assisted and Stochastic models; its ``README.md`` gives the commands. Two lessons from it:

* A single electron emits only about 100 photons, most of them soft. The Stochastic spectrum of one electron therefore stops near 10 MeV, where the expected number of photons per run falls below one, although the QED-assisted spectrum continues. Resolving the tail needs many runs (different ``qed_seed``) or a bunch.
* Here :math:`a_0 \approx 190` is about the electron's :math:`\gamma \approx 197`: the pulse expels the electron instead of letting it cross the focus, so the models differ in trajectory as well as in emission.

.. figure:: /figures/spectra_5e22.png

   Photon spectra in absolute units (photons/MeV per electron). The Stochastic histogram is the average of 8 runs with different ``qed_seed``; the dotted line is one photon per bin.

Load particles from a file
--------------------------

The electron energy distribution can be loaded from the output of a PIC simulation or an experiment (``load_particle_profile = distribution``, a point source). The file ``load_particle.dat`` in the run directory has the kinetic energy [eV] in the first column and the distribution in the second, in any normalisation (see ``load_particle.dat`` in :doc:`running`). ``Data/load_particle.dat`` is an example. Plot the loaded distribution against the file with ``lib/python/plot_load_beam.py RUN_DIR`` (only the first snapshot ``particles_0`` is needed; ``--final`` adds the last one).

.. figure:: /figures/load_beam.png

   Kinetic-energy distribution of 20000 macro-particles loaded from ``Data/load_particle.dat`` (``load_particle_profile = distribution``, step 0), normalised to unit area, against the file's distribution.
