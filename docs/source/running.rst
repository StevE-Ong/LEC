.. _input parameters:

Input parameters
================

This section describes the input parameters, output files, and examples. The input parameters are read from the file ``input.dat`` in the run directory (the default template is ``Data/input.dat``).

``input.dat`` is a plain text file with one ``key = value`` per line. Lines starting with ``#`` and trailing ``# comments`` are ignored. Keys and text values are case-insensitive. Every key is optional: missing keys take the default value listed below. Fortran number literals such as ``1.0d21`` are accepted; logical values are ``true``/``false``. Unknown keys produce a warning at start-up.

.. code-block:: bash

   # --- Time and grid ---
   job_number       = 1
   max_steps        = 10000000
   sample_per_proc  = 7
   div              = 64.d0
   div2             = 40.d0

   # --- Laser ---
   laser_intensity  = 1.0d21     # [W/cm2]
   laser_wavelength = 1.0d-6     # [m]
   pulse_length     = 25.d-6     # [m]
   spot_size        = 2.0d-6     # [m]

   # --- Electron beam ---
   electron_energy  = 100.d6     # [eV]
   beam_size        = 0.0d-6     # [m]; 0 = single electron
   electron_number  = 1.0d0
   energy_bin       = 1.d6       # [eV]
   num_shots        = 1
   incident_angle   = 0.d0       # [degree]

   # --- Configuration ---
   initial_position = 2.d0
   mass_ratio       = 1.d0
   beam_sigma_x     = 0.1d0
   beam_sigma_y     = 0.01d0
   beam_sigma_z     = 0.01d0

   # --- Physical processes ---
   pusher           = Sokolov    # Lorentz, Sokolov, Landau_Lifshitz, Stochastic
   enable_qed       = true
   polarization     = 0
   pulse_shape      = 0
   calculate_radiation = true
   output_pairs     = false

   # --- Particle loading and seeds ---
   load_particles   = false
   load_seed        = 33587
   qed_seed         = 0
   background_field = 0

.. _migration:

Migrating from the NAMELIST format
----------------------------------

Earlier versions read six Fortran NAMELIST groups (``&PARAM1`` ... ``&PARAM6``). The code now stops with an error if it finds a NAMELIST deck. Convert an old deck with:

.. code-block:: bash

   etc/convert_namelist_input.py old_input.dat input.dat

The old short names are still accepted as aliases (e.g. ``ksmax = 1000``), so partially converted decks work too. ``iconR``/``pusher_model`` accept the old integer codes (0 Lorentz, 1 Sokolov, 2 Landau_Lifshitz, 3 Stochastic) The logical flags (``enable_qed``, ``calculate_radiation``, ``output_pairs``, ``load_particles``) take ``true`` or ``false`` only; the old 0/1 values abort with an error (``etc/convert_namelist_input.py`` translates them).

+----------------+-----------+-------------------------+----------+
| Old name       | Old group | New key                 | Default  |
+================+===========+=========================+==========+
| ``jobno``      | PARAM1    | ``job_number``          | 1        |
+----------------+-----------+-------------------------+----------+
| ``ksmax``      | PARAM1    | ``max_steps``           | 10000000 |
+----------------+-----------+-------------------------+----------+
| ``div``        | PARAM1    | ``div``                 | 64.0     |
+----------------+-----------+-------------------------+----------+
| ``div2``       | PARAM1    | ``div2``                | 40.0     |
+----------------+-----------+-------------------------+----------+
| ``SL``         | PARAM2    | ``laser_intensity``     | 1.0e21   |
+----------------+-----------+-------------------------+----------+
| ``Ev``         | PARAM2    | ``electron_energy``     | 100.0e6  |
+----------------+-----------+-------------------------+----------+
| ``pw``         | PARAM2    | ``laser_wavelength``    | 1.0e-6   |
+----------------+-----------+-------------------------+----------+
| ``pp``         | PARAM2    | ``pulse_length``        | 25.0e-6  |
+----------------+-----------+-------------------------+----------+
| ``sp``         | PARAM2    | ``spot_size``           | 2.0e-6   |
+----------------+-----------+-------------------------+----------+
| ``alpha``      | PARAM3    | ``beam_size``           | 0.0      |
+----------------+-----------+-------------------------+----------+
| ``enum``       | PARAM3    | ``electron_number``     | 1.0      |
+----------------+-----------+-------------------------+----------+
| ``bin``        | PARAM3    | ``energy_bin``          | 1.0e6    |
+----------------+-----------+-------------------------+----------+
| ``shot``       | PARAM3    | ``num_shots``           | 1        |
+----------------+-----------+-------------------------+----------+
| ``inc_ang``    | PARAM3    | ``incident_angle``      | 0.0      |
+----------------+-----------+-------------------------+----------+
| ``xinit``      | PARAM4    | ``initial_position``    | 2.0      |
+----------------+-----------+-------------------------+----------+
| ``rmass``      | PARAM4    | ``mass_ratio``          | 1.0      |
+----------------+-----------+-------------------------+----------+
| ``sigmax``     | PARAM4    | ``beam_sigma_x``        | 0.1      |
+----------------+-----------+-------------------------+----------+
| ``sigmay``     | PARAM4    | ``beam_sigma_y``        | 0.01     |
+----------------+-----------+-------------------------+----------+
| ``sigmaz``     | PARAM4    | ``beam_sigma_z``        | 0.01     |
+----------------+-----------+-------------------------+----------+
| ``iconR``      | PARAM5    | ``pusher``              | Sokolov  |
+----------------+-----------+-------------------------+----------+
| ``QED``        | PARAM5    | ``enable_qed``          | true     |
+----------------+-----------+-------------------------+----------+
| ``ipl``        | PARAM5    | ``polarization``        | 0        |
+----------------+-----------+-------------------------+----------+
| ``shape``      | PARAM5    | ``pulse_shape``         | 0        |
+----------------+-----------+-------------------------+----------+
| ``OutRad``     | PARAM5    | ``calculate_radiation`` | true     |
+----------------+-----------+-------------------------+----------+
| ``OutPairs``   | PARAM5    | ``output_pairs``        | false    |
+----------------+-----------+-------------------------+----------+
| ``loadpar``    | PARAM6    | ``load_particles``      | false    |
+----------------+-----------+-------------------------+----------+
| ``loadseed``   | PARAM6    | ``load_seed``           | 33587    |
+----------------+-----------+-------------------------+----------+
| ``qedseed``    | PARAM6    | ``qed_seed``            | 0        |
+----------------+-----------+-------------------------+----------+
| ``background`` | PARAM6    | ``background_field``    | 0.0      |
+----------------+-----------+-------------------------+----------+

Parameter reference
-------------------

**job_number** [*Integer*] The job numbering. Each MPI rank writes files numbered ``job_number + rank`` (``phtne###.dat``, ...; not ``LEC.log`` or the trajectory files).

**sample_per_proc** [*Integer*] Number of particles per MPI rank whose trajectories are written, evenly spaced over the rank's particles. Sample ``i`` of rank ``r`` goes to ``trajectory<i>/data.<r>``. Default 7, at least 1.

**max_steps** [*Integer*] Maximum number of time steps.

**div, div2** [*Float*] Cells per Larmor radius and per laser wavelength; the grid size is the smaller of the two.

**laser_intensity** [*Float*] Laser intensity [:math:`\mathrm{W~cm^{-2}}`].

**electron_energy** [*Float*] Electron energy [eV].

**laser_wavelength** [*Float*] Laser wavelength [meter].

**pulse_length** [*Float*] Laser pulse length [meter]. Pulse duration is :math:`\tau_\mathrm{L}=\mathrm{pulse\_length}/c`. Pulse duration at FWHM is :math:`\tau_\mathrm{L}\times 1.1774`

**spot_size** [*Float*] Laser waist radius (at :math:`1/e^2`) [meter].

**beam_size** [*Float*] Electron waist radius (at :math:`1/e^2`) [meter]. Set to 0 for a single electron. If larger than 0, electron energy distributions in 1D and 2D are written.

**electron_number** [*Float*] Electron number in a bunch. Used for the radiation calculation. For a single electron, use 1.

**energy_bin** [*Float*] Radiation spectrum bin size [eV].

**num_shots** [*Integer*] Number of shots.

**incident_angle** [*Float*] Incident angle of the electron with respect to the x-axis [degree].

**initial_position** [*Float*] Initial position of the electron from the collision point. The collision happens at :math:`t=0`. The laser is one pulse length away from :math:`t=0`.

**mass_ratio** [*Float*] Mass of the colliding particle in electron masses. ``mass_ratio = 206`` represents a muon.

**beam_sigma_x, beam_sigma_y, beam_sigma_z** [*Float*] Electron momentum spreads in three directions. Ignored for a single electron.

**pusher** [*String*] Particle pusher (case-insensitive).

   * ``Lorentz`` Lorentz force
   * ``Sokolov`` Sokolov
   * ``Landau_Lifshitz`` Reduced Landau-Lifshitz
   * ``Stochastic`` Stochastic QED emission

**enable_qed** [*Logical*] Use the QED-assisted model for Sokolov and reduced Landau-Lifshitz. ``enable_qed = true`` is mandatory for ``pusher = Stochastic``.

**polarization** [*Integer*] Laser polarisation.

   * ``0`` linear polarisation (LP)
   * ``1`` circular polarisation (CP)

**pulse_shape** [*Integer*] Laser spatial and temporal profile. The profiles are implemented in ``src/laser.F90``.

   * ``0`` 0th order Gaussian beam
   * ``1`` 5th order paraxial approximation

.. admonition:: Note!

   The temporal profile for 5th order paraxial approximation is not Gaussian. The temporal profile is :math:`g=\mathrm{sech}((t-x)/\tau_\mathrm{L})`.

**load_particles** [*Logical*] Load the particle energy distribution from ``load_particle.dat`` in the run directory (see subroutine ``manual_load``).

**calculate_radiation** [*Logical*] Calculate radiation. When ``true``, the emission spectrum, photon number distribution and radiation angular distribution are calculated. This part consumes most of the simulation time.

**output_pairs** [*Logical*] Calculate Bethe-Heitler pair production. The Z of the converter nucleus is set in ``module random_common`` (``src/modules.F90``).

**load_seed** [*Integer*] Seed for loading the momentum distribution. If zero, the built-in default seed is used.

**qed_seed** [*Integer*] Seed for the stochastic process (``pusher = Stochastic``). If zero, the built-in default seed is used. To obtain different stochastic events for the same electron bunch, keep ``load_seed`` fixed and change ``qed_seed``.

**background_field** [*Float*] Amplitude of an additional static background magnetic field.

Output files
============

Example of a single electron for ``Lorentz vs Sokolov``. The input parameters are in *examples/Data_single_electron_lorentz* and *examples/Data_single_electron_sokolov*

The two decks differ only in the pusher (``examples/Data_single_electron_lorentz/input.dat`` vs ``examples/Data_single_electron_sokolov/input.dat``):

.. code-block:: bash

   job_number       = 1          # sokolov deck: 2
   max_steps        = 10000000
   div              = 128.d0
   div2             = 40.d0
   laser_intensity  = 1.0d22
   laser_wavelength = 0.8d-6
   pulse_length     = 5.6d-6
   spot_size        = 1.44d-6
   electron_energy  = 100.d6
   beam_size        = 0.0d0
   initial_position = 5.d0
   beam_sigma_x     = 0.01d0
   pusher           = Lorentz    # sokolov deck: Sokolov
   enable_qed       = false
   calculate_radiation = true

See the :ref:`input list <input parameters>` for all keys.

The outputs are written in ASCII format. The run log ``LEC.log`` (one per run, written by MPI rank 0) records the resolved input parameters and the derived parameters of the simulation, the progress every 5 % of ``max_steps`` (iteration, simulated time, wall time elapsed) and a performance summary at the end. For example:

.. code-block:: text

   Parameters for pulse laser

   Laser polarization: linear

   0th order Gaussian beam

   Laser Intensity               [W/cm2]   1.0000000000000000E+022
   Peak electric field             [V/m]   274000000000000.00
   Peak magnetic field           [Gauss]   9280000000.0000000
   Larmor radius for light speed     [m]   1.8318965517241380E-009
   laser wavelength                  [m]   7.9999999999999996E-007
   pulse length                      [m]   5.5999999999999997E-006
   pulse duration                    [s]   1.8666666666666665E-014
   pulse duration (FWHM)             [s]   2.1978133333333330E-014
   waist radius (1/e2)               [m]   1.4400000000000000E-006

   parameters for electron beam
   ...
     5 % | iteration =       500 | time =  7.5429E-17 s | elapsed =      0.04 s
    10 % | iteration =      1000 | time =  1.5086E-16 s | elapsed =      0.06 s
    15 % | iteration =      1500 | time =  2.2629E-16 s | elapsed =      0.07 s
   ...
   100 % | iteration =     10000 | time =  1.5086E-15 s | elapsed =      0.30 s

The directory ``trajectory1`` records the trajectory, energy etc. of the first sampled particle, in the same layout as postPIC: ``trajectory<i>/data.<rank>`` holds sampled particle ``i`` (1 to ``sample_per_proc``) of MPI rank ``<rank>``, one line every ``ksout`` steps. The rank does not depend on ``job_number``. For a single electron, all ``sample_per_proc`` files record the same output. The columns are:

+----------+-------+-------+-------+--------------------------+--------------------------+-----------------------+--------------------------------+
|    0     |   1   |   2   |   3   |            4             |            5             |           6           |               7                |
+==========+=======+=======+=======+==========================+==========================+=======================+================================+
| time [s] | x [m] | y [m] | z [m] | :math:`p_x` [normalized] | :math:`p_y` [normalized] | total energy [eV]     | :math:`\chi_e` [dimensionless] |
+----------+-------+-------+-------+--------------------------+--------------------------+-----------------------+--------------------------------+

For example, ``trajectory3/data.1``:

.. code-block:: text

   -0.833333E-13     0.500000E-04    -0.115979E-24     0.000000E+00    -0.196692E+03    -0.500015E-12     0.100511E+09     0.830637E-12
   -0.833332E-13     0.499999E-04    -0.578971E-24     0.000000E+00    -0.196692E+03    -0.200010E-11     0.100511E+09     0.249197E-11
   -0.833331E-13     0.499999E-04    -0.161910E-23     0.000000E+00    -0.196692E+03    -0.450030E-11     0.100511E+09     0.415340E-11
   -0.833330E-13     0.499998E-04    -0.346649E-23     0.000000E+00    -0.196692E+03    -0.800068E-11     0.100511E+09     0.581493E-11
   -0.833330E-13     0.499998E-04    -0.635129E-23     0.000000E+00    -0.196692E+03    -0.125013E-10     0.100511E+09     0.747655E-11
   -0.833329E-13     0.499997E-04    -0.105037E-22     0.000000E+00    -0.196692E+03    -0.180022E-10     0.100511E+09     0.913826E-11
   ...

.. admonition:: Note!

   The numbers **0**, **1**, **2**,...indicate the columns to extract the data by using **usecols=[0,1,2,...]** in :ref:`Python <python>`.
   For :ref:`gnuplot <gnu>`, the columns number becomes **($1)**, **($2)**, **($3)**,...

The file ``phtne001.dat`` records the radiation output. For example:

+-------------+---------------+-------------------------------------+
|    0        |   1           |   2   				    |
+=============+===============+=====================================+
| energy [eV] | photon number | photon number :math:`\times` energy |
+-------------+---------------+-------------------------------------+

.. code-block:: fortran

   8333.3333333333321        238.86944345907790        6.2633513616217478
   25000.000000000000        182.50447244093024        7.5507336932200397
   41666.666666666664        104.14244180601469        9.1380529004804760
   58333.333333333328        89.422617071344263        9.8579995567498120
   75000.000000000000        70.619159337234422        10.697476969356655
   91666.666666666657        63.363841302196569        11.199199843048401
   ...

The file ``phtnTe001.dat`` records the radiation angular distribution. For example:

+------------------------+------------------------+-----------------------+
|    0                   |   1                    |   2         	  |
+========================+========================+=======================+
| :math:`\theta_z` [rad] | :math:`\theta_y` [rad] | radiated energy [a.u] |
+------------------------+------------------------+-----------------------+

.. code-block:: fortran

   -0.3139E+01    -0.3139E+01     0.0000E+00
   -0.3132E+01    -0.3139E+01     0.0000E+00
   -0.3126E+01    -0.3139E+01     0.0000E+00
   -0.3120E+01    -0.3139E+01     0.0000E+00

For an electron bunch, there are more than 7 outputs, depending on the number of MPI processes. Each output record a sample electron information. On the other hand, file such as ``AveEne(jobno).dat``, ``dist_fn(kstep)(jobno).dat``, ``dist_fn2d(kstep)(jobno).dat`` will be output.

With the Stochastic pusher, the energy of every emitted photon is binned into the histogram ``dist_ph(jobno).dat`` (photon energy [eV], photon number) instead of the ``phtne(jobno).dat`` spectrum of the deterministic pushers. Photons are not tracked as particles; the old ``photons``/``produce_photons`` switch is obsolete and ignored.

The file ``AveENE`` records:

+----------+-----------------------------+----------------------------------+---------------------------------+
|    0     |   1                         |   2                              | 3                               |
+==========+=============================+==================================+=================================+
| time [s] | average kinetic energy [eV] |  average + :math:`\sigma_+` [eV] | average - :math:`\sigma_-` [eV] |
+----------+-----------------------------+----------------------------------+---------------------------------+

The meaning of :math:`\sigma_\pm` is slightly different from standard deviation. It is defined as:

.. math::

   \sigma_\pm = \frac{\sum |\gamma_i - \langle \gamma \rangle|_\pm}{N_\pm}

where :math:`\sigma_+` is the energy deviation above the average while :math:`\sigma_-` is the energy deviation below the average. :math:`N_\pm` is the number of particles above and below the average energy. In most circumstances, :math:`\sigma_+=\sigma_-` and we can say that the particle energy has a normal distribution. In some cases, a deviation from normal distribution after the interaction may be observed.

The file ``dist_fn`` records:

+-------------+-----------------------+
|    0        |   1                   |
+=============+=======================+
| energy [eV] | electron number [a.u] |
+-------------+-----------------------+

The file ``dist_fn2d`` records:

+--------------------------+--------------------------+------------------------+
|    0                     |   1                      |   2       	       |
+==========================+==========================+========================+
| :math:`p_y` [normalized] | :math:`p_z` [normalized] |  electron number [a.u] |
+--------------------------+--------------------------+------------------------+

.. _python:

Python
------

The figures in these docs are made by Python scripts in ``examples/``:

- ``plot_single_electron.py``: Lorentz vs Sokolov single electron (``trajectories.png``, ``energies.png``, ``photonnumber.png``, ``spectra.png``).
- ``plot_beam.py``: the 600 MeV electron bunch (``energies_beam.png``, ``dist_function.png``, ``photonnumber_beam.png``, ``pair_beam.png``).
- ``plot_qfactor.py``: :math:`q(\chi_e)` and the radiated power from ``examples/P_rad.dat`` (``qchi.png``).
- ``plot_lec_run.py``: a quick trajectory/energy/spectrum overview of any run directories.

Each script takes the run directories as options (defaults are the ``examples/Data_*`` decks) and ``-o`` for the output directory (default ``docs/source/figures``); see ``--help``. The data can be read as follows:

.. code-block:: python

   #Time evolution of electron energy
   T1,x1,y1,z1,px1,py1,E1,Xi1 = np.loadtxt("examples/Data_single_electron_lorentz/trajectory1/data.0",
                                           unpack=True)
   T2,x2,y2,z2,px2,py2,E2,Xi2 = np.loadtxt("examples/Data_single_electron_sokolov/trajectory1/data.0",
                                           unpack=True)

The scripts use ``figformat.py`` (``import figformat``). This function output/display figures with selected parameters. The figure width, **fig_width** is set to 3.4 inches, represents a single column width of a double column journal.

.. code-block:: python

   import matplotlib as mpl
   import figformat
   fig_width,fig_height,params=figformat.figure_format(fig_width=3.4,fig_height=2)
   mpl.rcParams.update(params)

The figure width can be override to any number by writing ``fig.set_size_inches(fig_width*2,fig_width/1.618)`` at each plot. The number ``1.618`` is the Golden ratio. Multiplying or dividing the **fig_width** by the Golden ratio for figure height ensure the nice appearance of a figure. Other parameters such as font size, plot line width, ticks width and etc. can be changed in the file ``figformat.py``.

.. _gnu:

Gnuplot
-------

On the other hand, a quick visualisation can be performed by using `gnuplot <http://www.gnuplot.info>`_. For example:

::

   > plot “***.dat” using ($1):($4) with lines
   > replot “***.dat” using ($1):($4) with lines

.. _examples:

Examples
========

Single electron
---------------

In this example, we plot several outputs of a single electron. The plotting code is ``examples/plot_single_electron.py``. We showed the output for Lorentz (without RR) and Sokolov (with RR) in classical regime.

The electron trajectory

.. figure:: /figures/trajectories.png

The time evolution of electron energy

.. figure:: /figures/energies.png

The radiation spectrum

.. figure:: /figures/spectra.png

The photon number distribution

.. figure:: /figures/photonnumber.png

Electron bunch
--------------

In this examples, we show the results of :math:`10^9` electrons colliding with the laser with intensity :math:`10^{22}~\mathrm{W cm^{-2}}`. The input is:

.. code-block:: bash

   job_number       = 3
   max_steps        = 1000000
   div              = 60.d0
   div2             = 40.d0
   laser_intensity  = 1.d22
   laser_wavelength = 0.82d-6
   pulse_length     = 3.3d-6
   spot_size        = 5.5d-6
   electron_energy  = 600.d6
   beam_size        = 1.d-6
   electron_number  = 1.0d9
   beam_sigma_x     = 0.1d0
   beam_sigma_y     = 0.01d0
   beam_sigma_z     = 0.01d0
   pusher           = Sokolov
   enable_qed       = false
   calculate_radiation = true

The longitudinal momentum spread is :math:`10\%` of its initial kinetic energy, i.e. ``beam_sigma_x = 0.1d0``. Other components are set to a very small value. The simulations were run for Sokolov (classical, ``pusher = Sokolov, enable_qed = false``), Sokolov (QED-assisted, ``pusher = Sokolov, enable_qed = true``), and Stochastic (``pusher = Stochastic, enable_qed = true``). For Stochastic, ``enable_qed = true`` is mandatory. The three decks are ``examples/Data_beam_sokolov``, ``examples/Data_beam_sokolov_qed`` and ``examples/Data_beam_stochastic_qed``, and the figures are made by ``examples/plot_beam.py``.

.. figure:: /figures/energies_beam.png

.. figure:: /figures/dist_function.png

.. figure:: /figures/photonnumber_beam.png

Load particle from file
-----------------------

The particle energy distribution can be loaded from the output of PIC simulation. The distribution function file name is ``load_particle.dat``. The data in the first column is the energy in the unit of electron volt [eV]. The second column is the particle distribution. The value of the distribution can be scaled accordingly.

.. figure:: /figures/load_beam.png

Models
======

.. todo:: To do

   Details numerical implementation can be found in Ref. :cite:`mypop`.

Landau-Liftshitz
----------------

.. math::

   \frac{ dv^{\mu}}{d\tau}=\frac{e}{mc}F^{\mu\nu}v_{\nu}+\tau_{0}\left( \frac{e}{mc} \dot{F}^{\mu\nu} v_{\nu}+\frac{e^{2}}{m^{2}c^{2}}F^{\mu\nu}F_{\alpha\nu}v^{\alpha}
   \frac{e^{2}}{m^{2}c^{2}}(F^{\alpha\nu}v_{\nu})(F_{\alpha\lambda}v^{\lambda})v^{\mu}\right)

Sokolov
-------

.. math::

   \frac{ dp^{\mu}}{d\tau}=\frac{e}{mc}F^{\mu\nu}v_{\nu}-\frac{I_{QED}}{mc^2}p^{\mu}+\tau_{0}\frac{e^{2}}{(mc)^{2}}\frac{I_{QED}}{I_{E}}F^{\mu\nu}F_{\nu\alpha}p^{\alpha}

Stochastic
----------



Quantum
-------



Emission cross-section
----------------------

.. math::

   dW_{em}=\frac{\alpha mc^{2}}{\sqrt{3}\pi\hbar\gamma}\left[\left(1-\xi+\frac{1}{1-\xi} \right)K_{2/3}(\delta)
   -\int_{\delta}^{\infty}K_{1/3}(s)ds  \right] d\xi

.. math::

   \xi=\frac{\hbar\omega}{\gamma mc^{2}},\:\delta=\frac{2\xi}{3(1-\xi)\chi}

and :math:`K_{\nu}(x)` is modified Bessel function. At classical limit :math:`\chi<<1`

.. math::

   dP&=&\mathcal{E}dW_{em}\nonumber\\ &\rightarrow& \frac{e^{2}\omega_{c}}{ \sqrt{3}\pi c}\frac{1}{\gamma^{2}}
   \frac{\omega}{\omega}_{c}[2K_{2/3}(\delta)-\int_{\delta}^{\infty}K_{1/3}(s)ds]d\omega

reduced to classical synchrotron radiation where :math:`\omega_{c}` is the critical frequency and :math:`\delta\longrightarrow 2\xi/3\chi`.

.. figure:: /figures/qchi.png

The function :math:`q(\chi_e)~\text{for}~\chi_e\ll 1` (blue)

.. math::

    q(\chi_e\ll 1)\approx 1-\frac{55}{16}\sqrt{3}\chi + 48\chi^2

The function :math:`q(\chi_e)~\text{for}~\chi_e\gg 1` (green)

.. math::

    q(\chi_e\gg 1)\approx\frac{48}{243}\Gamma(\frac{2}{3})\chi^{-4/3}
    \left[ 1 -\frac{81}{16\Gamma(2/3)}(3\chi)^{-2/3} \right]
