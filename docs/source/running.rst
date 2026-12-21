.. _input parameters:

Input parameters
================

This section describes the input parameters, output files, and examples. The input parameters are read from the file ``input.dat`` in the run directory (the default template is ``Data/input.dat``).

``input.dat`` is a plain text file with one ``key = value`` per line. Lines starting with ``#`` and trailing ``# comments`` are ignored. Keys and text values are case-insensitive. Every key is optional: missing keys take the default value listed below. Fortran number literals such as ``1.0d21`` are accepted; logical values are ``true``/``false``. Only the keys below are accepted: an unknown key, or a text value that is not one of those listed, stops the run with an error.

.. code-block:: bash

   # --- Time and grid ---
   job_number       = 1
   max_steps        = 10000000
   sample_per_proc  = 7
   diagnostic_period = 0        # particles_<step>/ every n steps; 0 = max_steps/100
   div              = 64.d0
   div2             = 40.d0

   # --- Laser ---
   laser_intensity  = 1.0d21     # [W/cm2]
   laser_wavelength = 1.0d-6     # [m]
   pulse_duration   = 98.12d-15  # FWHM of intensity [s]
   spot_fwhm        = 2.355d-6   # FWHM diameter of intensity [m]

   # --- Electron beam ---
   electron_energy  = 100.d6     # [eV]
   load_particle_profile = single  # single, gaussian, uniform, maxwellian, distribution
   particle_sample  = 10000      # macro-particles (not single)
   beam_size        = 1.0d-6     # rms size in x, y, z (gaussian) [m]
   temperature      = 0.d0       # exp(-E/T) slope (maxwellian) [eV]
   electron_number  = 1.0d0
   energy_bin       = 1.d6       # [eV]
   num_shots        = 1
   incident_angle   = 0.d0       # [degree]

   # --- Configuration ---
   initial_position = 2.d0
   mass_ratio       = 1.d0
   beam_sigma_x     = 0.01d0
   beam_sigma_y     = 0.01d0
   beam_sigma_z     = 0.1d0

   # --- Physical processes ---
   pusher           = Sokolov    # Lorentz, Sokolov, Landau_Lifshitz, Stochastic
   enable_qed       = true
   polarization     = linear
   laser_pulse      = wavepacket
   calculate_radiation = true
   output_pairs     = false

   # --- Particle loading and seeds ---
   load_seed        = 33587
   qed_seed         = 0

.. _migration:

Migrating from the NAMELIST format
----------------------------------

Decks in the Fortran NAMELIST format (six groups ``&PARAM1`` ... ``&PARAM6``) are not read: the code stops with an error. Convert such a deck with:

.. code-block:: bash

   etc/convert_namelist_input.py namelist_input.dat input.dat

The code reads only the keys and values of this page: the NAMELIST short names (``ksmax``, ``iconR``, ``ipl``, ...), the integer codes of the old switches and the old keys ``pusher_model``, ``pulse_shape``, ``load_particles``, ``produce_photons`` and ``background_field`` stop the run as unknown parameters or invalid values. The converter writes the new names and values: it maps the table below, turns the integer codes into names (``iconR``: 0 Lorentz, 1 Sokolov, 2 Landau_Lifshitz, 3 Stochastic; ``shape``: 0 wavepacket, 1 paraxial; ``ipl``: 0 linear, 1 circular) and the 0/1 flags into ``true``/``false``, and drops ``photons``. It sets ``load_particle_profile`` from the old deck: ``distribution`` if ``loadpar = 1``, otherwise ``gaussian`` if ``alpha > 0`` and ``single`` if not. The old bunch was a grid of 1444 particles with Gaussian weights; the ``gaussian`` profile samples equally weighted particles from a Gaussian of rms ``beam_size`` in x, y and z instead, so set ``particle_sample`` and check ``beam_size``. The NAMELIST momentum spreads refer to the frame of the laser, so ``sigmax`` (longitudinal) maps to ``beam_sigma_z``, ``sigmay`` to ``beam_sigma_x`` and ``sigmaz`` to ``beam_sigma_y``. A static background field is not supported: the converter drops ``background = 0`` and stops on any other value.

+----------------+-----------+-------------------------+------------+
| Old name       | Old group | New key                 | Default    |
+================+===========+=========================+============+
| ``jobno``      | PARAM1    | ``job_number``          | 1          |
+----------------+-----------+-------------------------+------------+
| ``ksmax``      | PARAM1    | ``max_steps``           | 10000000   |
+----------------+-----------+-------------------------+------------+
| ``div``        | PARAM1    | ``div``                 | 64.0       |
+----------------+-----------+-------------------------+------------+
| ``div2``       | PARAM1    | ``div2``                | 40.0       |
+----------------+-----------+-------------------------+------------+
| ``SL``         | PARAM2    | ``laser_intensity``     | 1.0e21     |
+----------------+-----------+-------------------------+------------+
| ``Ev``         | PARAM2    | ``electron_energy``     | 100.0e6    |
+----------------+-----------+-------------------------+------------+
| ``pw``         | PARAM2    | ``laser_wavelength``    | 1.0e-6     |
+----------------+-----------+-------------------------+------------+
| ``pp``         | PARAM2    | ``pulse_duration``      | 98.12e-15  |
+----------------+-----------+-------------------------+------------+
| ``sp``         | PARAM2    | ``spot_fwhm``           | 2.355e-6   |
+----------------+-----------+-------------------------+------------+
| ``alpha``      | PARAM3    | ``beam_size``           | 1.0e-6     |
+----------------+-----------+-------------------------+------------+
| ``enum``       | PARAM3    | ``electron_number``     | 1.0        |
+----------------+-----------+-------------------------+------------+
| ``bin``        | PARAM3    | ``energy_bin``          | 1.0e6      |
+----------------+-----------+-------------------------+------------+
| ``shot``       | PARAM3    | ``num_shots``           | 1          |
+----------------+-----------+-------------------------+------------+
| ``inc_ang``    | PARAM3    | ``incident_angle``      | 0.0        |
+----------------+-----------+-------------------------+------------+
| ``xinit``      | PARAM4    | ``initial_position``    | 2.0        |
+----------------+-----------+-------------------------+------------+
| ``rmass``      | PARAM4    | ``mass_ratio``          | 1.0        |
+----------------+-----------+-------------------------+------------+
| ``sigmax``     | PARAM4    | ``beam_sigma_z``        | 0.1        |
+----------------+-----------+-------------------------+------------+
| ``sigmay``     | PARAM4    | ``beam_sigma_x``        | 0.01       |
+----------------+-----------+-------------------------+------------+
| ``sigmaz``     | PARAM4    | ``beam_sigma_y``        | 0.01       |
+----------------+-----------+-------------------------+------------+
| ``iconR``      | PARAM5    | ``pusher``              | Sokolov    |
+----------------+-----------+-------------------------+------------+
| ``QED``        | PARAM5    | ``enable_qed``          | true       |
+----------------+-----------+-------------------------+------------+
| ``ipl``        | PARAM5    | ``polarization``        | linear     |
+----------------+-----------+-------------------------+------------+
| ``shape``      | PARAM5    | ``laser_pulse``         | wavepacket |
+----------------+-----------+-------------------------+------------+
| ``OutRad``     | PARAM5    | ``calculate_radiation`` | true       |
+----------------+-----------+-------------------------+------------+
| ``OutPairs``   | PARAM5    | ``output_pairs``        | false      |
+----------------+-----------+-------------------------+------------+
| ``loadpar``    | PARAM6    | (see above)             |            |
+----------------+-----------+-------------------------+------------+
| ``loadseed``   | PARAM6    | ``load_seed``           | 33587      |
+----------------+-----------+-------------------------+------------+
| ``qedseed``    | PARAM6    | ``qed_seed``            | 0          |
+----------------+-----------+-------------------------+------------+

Parameter reference
-------------------

The units of the input are SI, except where noted. The simulation itself works in normalised units (see :ref:`units <units>`).

Time and grid
^^^^^^^^^^^^^

**job_number** [*Integer*] Job number. The spectra are written to files numbered ``job_number`` (``phtne###.dat``, ``pairTT###.dat``). ``LEC.log``, the trajectories and the snapshots do not depend on it.

**max_steps** [*Integer*] Number of time steps. The run starts at :math:`t = -\mathrm{initial\_position}\times L/c` and the collision is at :math:`t = 0`, so to follow the electron through the whole pulse use at least :math:`2\,\mathrm{initial\_position}\times L/(c\,\Delta t)` steps, with :math:`L` from ``pulse_duration``. The time step :math:`\Delta t` is written in ``LEC.log`` ("physical time step interval").

**div, div2** [*Float*] Grid points per Larmor radius :math:`R_m` and per laser wavelength. The grid size is :math:`R_d = \min(R_m/\mathrm{div}, \lambda/\mathrm{div2})` and the time step :math:`\Delta t = 0.5 R_d/c`. :math:`R_m = mc^2/(eB_L)` is the radius of an electron at speed :math:`c` in the peak laser field, so ``div`` resolves the electron's gyration in the laser field. The Stochastic pusher needs an emission probability below :math:`10^{-3}` per step and stops with a message if ``div`` is too small.

**sample_per_proc** [*Integer*] Number of particles per MPI rank whose trajectories are written, evenly spaced over the rank's particles. Sample ``i`` of rank ``r`` goes to ``trajectory<i>/data.<node>`` of the node that runs rank ``r``, in the rows whose first column is ``r``. In a Gaussian bunch, the particle closest to the beam axis replaces sample 1 of rank 0. Default 7, at least 1.

**diagnostic_period** [*Integer*] Steps between the particle snapshots ``particles_<step>/``. A snapshot is also written at step 0 and at the last step. Default 0, meaning ``max_steps/100``. A smaller value resolves the energy evolution better but writes one directory per snapshot.

Laser
^^^^^

**laser_intensity** [*Float*] Peak laser intensity [:math:`\mathrm{W~cm^{-2}}`]. It sets the peak field :math:`E_L = 2.74\times10^{3}\sqrt{I}` V/m of linear polarisation. With circular polarisation both field components have the amplitude :math:`E_L`, so the intensity is twice ``laser_intensity``.

**laser_wavelength** [*Float*] Laser wavelength [m].

**pulse_duration** [*Float*] Laser pulse duration [s], the full width at half maximum (FWHM) of the intensity. LEC derives the pulse length :math:`L` of the field envelope from it: for ``wavepacket`` and ``gaussian_beam`` the envelope is :math:`\exp[-((ct + z)/L)^2]` (the laser moves along :math:`-z`) and :math:`L = c\,\tau_\mathrm{FWHM}/\sqrt{2\ln 2} = c\,\tau_\mathrm{FWHM}/1.1774`; for ``paraxial`` it is :math:`\mathrm{sech}((ct+z)/L)` and :math:`L = c\,\tau_\mathrm{FWHM}/(2\,\mathrm{asinh}\,1) = c\,\tau_\mathrm{FWHM}/1.7627`, with :math:`c = 3\times10^8` m/s as everywhere in LEC. Both are written in ``LEC.log``. Default 98.12 fs (:math:`L = 25~\mu\mathrm{m}`). The old NAMELIST ``pp`` was :math:`L`; the converter turns it into ``pulse_duration``.

**spot_fwhm** [*Float*] Laser spot size [m], the full width at half maximum (FWHM) diameter of the intensity at focus. All three field models have the transverse profile :math:`\exp(-r^2/w_0^2)` in the field, so LEC derives the waist radius (intensity at :math:`1/e^2`) :math:`w_0 = d_\mathrm{FWHM}/\sqrt{2\ln 2} = d_\mathrm{FWHM}/1.1774`; both are written in ``LEC.log``. Default 2.355 µm (:math:`w_0 = 2~\mu\mathrm{m}`). The old NAMELIST ``sp`` was :math:`w_0`; the converter turns it into ``spot_fwhm``.

**polarization** [*String*] Laser polarisation. Default ``linear``.

   * ``linear``: linear polarisation (LP), electric field along :math:`x`
   * ``circular``: circular polarisation (CP)

**laser_pulse** [*String*] Laser field model (``src/laser.F90``, see :ref:`laser fields <laser>`). Default ``wavepacket``.

   * ``wavepacket``: plane wave with Gaussian temporal and transverse envelopes (no diffraction, Gouy phase or longitudinal fields)
   * ``gaussian_beam``: focused Gaussian beam (paraxial TEM\ :sub:`00`): Rayleigh length, beam spreading, wavefront curvature, Gouy phase and first-order longitudinal fields
   * ``paraxial``: 5th-order fields beyond the paraxial approximation (Salamin and Keitel, Phys. Rev. Lett. **88**, 095005 (2002)), sech temporal envelope, linear polarisation only

.. admonition:: Note!

   The temporal profile of the 5th-order fields is not Gaussian but :math:`\mathrm{sech}((ct+z)/L)`, and they are linearly polarised only (``polarization`` is ignored).

Electron beam
^^^^^^^^^^^^^

**electron_energy** [*Float*] Initial kinetic energy of the electrons [eV].

**load_particle_profile** [*String*] How the electrons are loaded (see :ref:`electron beam <beam>`): ``single`` (one electron on the laser axis, the default), ``gaussian`` (Gaussian bunch of rms size ``beam_size`` in x, y and z, momentum from ``electron_energy`` with the ``beam_sigma`` spreads), ``uniform`` (point source, kinetic energy flat up to ``electron_energy``), ``maxwellian`` (point source, kinetic energy :math:`\propto \exp(-E/T)` with :math:`T` = ``temperature``, cut at ``electron_energy``) or ``distribution`` (point source, kinetic energy sampled from ``load_particle.dat``). Case-insensitive.

**particle_sample** [*Integer*] Number of macro-particles of all profiles but ``single``, divided evenly over the MPI ranks (``int(particle_sample/nprocs)`` per rank; a remainder is dropped with a warning). The macro-particles are equally weighted. Default 10000; at least the number of ranks.

**beam_size** [*Float*] rms size :math:`w_b` of the ``gaussian`` bunch in x, y and z [m]. Default 1e-6. Not used by the other profiles.

**temperature** [*Float*] Slope :math:`T` of the ``maxwellian`` spectrum :math:`\exp(-E/T)` [eV]. Must be positive for that profile; not used by the others.

**electron_number** [*Float*] Number of real electrons in the bunch: each of the :math:`N` macro-particles carries ``electron_number``/:math:`N` electrons. The spectra and the pair yield are for the whole bunch. A single electron always has ``electron_number = 1``.

**beam_sigma_x, beam_sigma_y, beam_sigma_z** [*Float*] Relative momentum spreads of the bunch: each momentum component gets a Gaussian random part with standard deviation ``beam_sigma`` times the initial momentum :math:`u_0`. ``beam_sigma_z = 0.1`` is a 10 % longitudinal spread (along the beam, :math:`z`); ``beam_sigma_x`` and ``beam_sigma_y`` are the transverse ones. Ignored for a single electron. For the point sources (``uniform``, ``maxwellian``, ``distribution``) ``beam_sigma_x`` and ``beam_sigma_y`` are relative to each sampled momentum and ``beam_sigma_z`` is not used.

**incident_angle** [*Float*] Angle between the electron velocity and the :math:`+z` axis, in the :math:`z`-:math:`x` plane (the polarisation plane) [degree]. Positions and momenta are rotated by it.

**initial_position** [*Float*] Initial distance of the electrons from the collision point, in units of the pulse length :math:`L` derived from ``pulse_duration`` (see there; :math:`L` is written in ``LEC.log``). The laser starts the same distance away on the other side, so the electrons start outside the pulse for values of about 2 or more.

**mass_ratio** [*Float*] Mass of the colliding particle in electron masses, with charge :math:`-e`. ``mass_ratio = 206`` represents a muon.

**energy_bin** [*Float*] Energy bin of the spectra ``phtne###.dat`` and ``pairTT###.dat`` [eV]; also the default bin of the Python photon histograms.

**num_shots** [*Integer*] Number of laser shots. It multiplies the spectra ``phtne###.dat`` and ``pairTT###.dat``; the dynamics does not depend on it.

**load_particle.dat** The file read by ``load_particle_profile = distribution`` from the run directory: one line per point, the kinetic energy [eV] in ascending order in the first column and the distribution in the second (any normalisation). Each macro-particle gets an energy sampled from it (linear interpolation in the cumulative distribution, ``load_from_distribution``). The largest energy in the file sets the range of the photon spectra. :doc:`examples` shows a loaded distribution against the file (``load_beam.png``).

**load_seed** [*Integer*] Seed of the beam loading (positions, energies and momentum spreads) (rank :math:`r` uses ``load_seed`` :math:`\times (1 + r)` modulo :math:`2^{31}-1`). 0 uses the built-in seed. The random numbers come from the Mersenne Twister MT19937 (``src/random.F90``).

Physical processes
^^^^^^^^^^^^^^^^^^

**pusher** [*String*] Particle pusher (case-insensitive), see :doc:`models`.

   * ``Lorentz``: Lorentz force, no radiation reaction
   * ``Sokolov``: Sokolov radiation reaction
   * ``Landau_Lifshitz``: reduced Landau-Lifshitz radiation reaction
   * ``Stochastic``: stochastic QED photon emission. Needs ``enable_qed = true``.

**enable_qed** [*Logical*] For Sokolov and Landau-Lifshitz, multiply the radiated power by the quantum reduction :math:`q(\chi_e)` (QED-assisted model). Mandatory for ``pusher = Stochastic``. Ignored by Lorentz.

**calculate_radiation** [*Logical*] For Lorentz, Sokolov and Landau-Lifshitz, store the emission of every particle at every step and compute the photon spectrum ``phtne###.dat`` after the run. The store takes :math:`48 \times` ``max_steps`` :math:`\times` (particles per rank) bytes per MPI rank (3.6 GB per rank for the 600 MeV bunch example on 19 ranks), so it sets the memory needed. The Stochastic pusher ignores it and writes every photon to ``photons/`` instead. ``output_pairs`` needs it.

**output_pairs** [*Logical*] (to do) Disabled in this version: ``true`` is ignored with a warning and no ``pairTT###.dat`` is written. Convert the photon spectrum into Bethe-Heitler positrons in a converter target and write ``pairTT###.dat`` (see :ref:`pair production <pairs>`). Needs ``calculate_radiation = true``. The atomic number of the converter (gold, Z = 79) is set in ``module random_common`` (``src/modules.F90``).

**qed_seed** [*Integer*] Seed of the photon emission of the Stochastic pusher (rank :math:`r` uses ``qed_seed`` :math:`\times (1 + r)` modulo :math:`2^{31}-1`). 0 uses the built-in seed. To get different emission histories for the same bunch, keep ``load_seed`` fixed and change ``qed_seed``; the Python tools average runs joined with ``+`` (see :doc:`outputs`).
