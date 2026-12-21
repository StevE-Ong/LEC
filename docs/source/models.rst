Models
======

This section describes what LEC computes: units, laser fields, electron beam, the particle pushers with their radiation-reaction models, photon emission and pair production. Details of the original implementation are in Ref. :cite:`mypop`.

.. _units:

Units and time step
-------------------

The input is in SI units. LEC uses normalised units based on the peak laser field:

.. list-table::
   :header-rows: 1

   * - Quantity
     - Unit
   * - field
     - peak laser field :math:`E_L = 2.74\times10^3\sqrt{I~[\mathrm{W\,cm^{-2}}]}` V/m, :math:`B_L = E_L/c`
   * - length
     - :math:`R_m = mc/(eB_L)`, the radius of an electron at speed :math:`c` in the field :math:`B_L` (:math:`R_m = 1.70\times10^{-3}/B_L[\mathrm{T}]` m)
   * - time
     - :math:`R_m/c`
   * - momentum
     - :math:`mc` (:math:`\mathbf{u} = \gamma\boldsymbol{\beta}`)
   * - energy
     - :math:`mc^2 = 0.511` MeV

The grid size is :math:`R_d = \min(R_m/\mathrm{div}, \lambda/\mathrm{div2})` and the time step :math:`\Delta t = 0.5\,R_d/c`. ``div`` thus resolves the electron's motion in the peak field, ``div2`` the laser wavelength. :math:`R_m` falls as :math:`1/\sqrt{I}`, so higher intensities need more steps for the same pulse (``LEC.log`` gives :math:`\Delta t`). The run starts at :math:`t = -\mathrm{initial\_position}\times L/c` and the pulse centre meets the electrons at :math:`x = 0`, :math:`t = 0`.

The constants are :math:`\tau_0 = 2r_e/3c = 6.266\times10^{-24}` s, the fine-structure constant :math:`\alpha = 1/137.036` and the Schwinger limit :math:`E_s = m^2c^3/(e\hbar) = 1.32\times10^{18}` V/m.

.. _laser:

Laser fields
------------

The electrons move along :math:`+z` and the laser along :math:`-z`, with its focus at the origin. The laser energy is constant throughout the interactions. Three field models are selected with ``laser_pulse`` (``src/laser.F90``). For every envelope, ``pulse_duration`` is the FWHM duration :math:`\tau` of the intensity (see :doc:`running`). The beam's starting point ``initial_position`` is given in units of the envelope length :math:`L`, which is :math:`c\tau/\sqrt{2\ln 2} = c\tau/1.1774` for the Gaussian envelopes and :math:`c\tau/(2\,\mathrm{asinh}\,1) = c\tau/1.7627` for the sech envelope of ``paraxial``. The waist radius is :math:`w_0 = d_\mathrm{FWHM}/1.1774` (from the intensity FWHM diameter ``spot_fwhm``). The wave vector is :math:`k = 2\pi/\lambda` with :math:`P = 0` for ``polarization = linear`` (:math:`E` along :math:`x`) or :math:`P = 1` for ``polarization = circular``; the peak laser electric field is :math:`E_L` (``laser_intensity``).

``laser_pulse = wavepacket``
   A plane wave with Gaussian temporal and transverse envelopes. It does not diffract and has no wavefront curvature, Gouy phase or longitudinal field:

   .. math::

      E_x &= E_L\, g \sin\phi,\quad E_y = -P\,E_L\, g\cos\phi,\quad B_x = E_y/c,\quad B_y = -E_x/c,\\
      g &= \exp\left[-2\ln 2\,\frac{(t+z/c)^2}{\tau^2} - \frac{x^2+y^2}{w_0^2}\right],\qquad \phi = k(ct + z).

   It satisfies Maxwell's equations only to first order in :math:`1/(kw_0)`, and only near the focus: use it when the electrons cross the pulse well within a Rayleigh length. It is the model of earlier LEC versions.

``laser_pulse = gaussian_beam``
   A focused Gaussian beam, the lowest-order (TEM\ :sub:`00`) paraxial mode, with a Gaussian temporal envelope. It is written in the notation of Salamin and Keitel :cite:`Salamin2002,Salamin2007`. Let :math:`z' = -z` be the distance from the focus along the propagation direction, :math:`z_R = k w_0^2/2` the Rayleigh length and :math:`\epsilon = w_0/z_R` the diffraction angle. The beam radius is :math:`w = w_0\sqrt{1 + \zeta^2}` with :math:`\zeta = z'/z_R`, and the wavefront radius of curvature is :math:`R = z'(1 + 1/\zeta^2)`. With :math:`\eta = ct + z`, :math:`r^2 = x^2 + y^2` and the scaled coordinates :math:`\xi = x/w_0`, :math:`\nu = y/w_0`, :math:`\rho = r/w_0`, the fields are

   .. math::

      E_x &= E\,S_0,\qquad E_y = -P\,E\,C_0,\qquad E_{z'} = E\,\epsilon\,(\xi C_1 + P\,\nu S_1),\\
      cB_x &= -P\,E\,C_0,\qquad cB_{y'} = E\,S_0,\qquad cB_z = E\,\epsilon\,(\nu C_1 - P\,\xi S_1),

   with

   .. math::

      S_n &= \left(\frac{w_0}{w}\right)^n \sin(\psi + n\psi_G),\qquad C_n = \left(\frac{w_0}{w}\right)^n \cos(\psi + n\psi_G),\\
      E &= E_L\,\frac{w_0}{w}\, \exp\left(-\frac{r^2}{w^2}\right) \exp\left(-2\ln 2\,\frac{\eta^2}{c^2\tau^2}\right).

   The phase is :math:`\psi = \psi_0 + \psi_P - \psi_R + \psi_G`. It is made of the plane-wave phase :math:`\psi_P = k\eta`, the curvature term :math:`\psi_R = k r^2/(2R)`, the Gouy phase :math:`\psi_G = \arctan\zeta` and the constant :math:`\psi_0 = 0`. :math:`E_{z'}` and :math:`B_{y'}` are the components along the propagation direction :math:`z'` and along :math:`y` in Salamin's frame. In the lab frame :math:`E_z = -E_{z'}` and :math:`B_y = -B_{y'}`, so that :math:`cB_y = -E_x` as in the wave packet. For linear polarisation (:math:`P = 0`) these are the :math:`\epsilon^0` and :math:`\epsilon^1` terms of the 5th-order fields below. The :math:`P` terms add the second, :math:`y`-polarised component for circular polarisation. The longitudinal fields :math:`E_{z'}` and :math:`B_z` follow from :math:`\nabla\cdot\mathbf{E} = \nabla\cdot\mathbf{B} = 0`.

``laser_pulse = paraxial``
   The fields of a tightly focused, linearly polarised Gaussian beam to 5th order in :math:`\epsilon = w_0/z_R` beyond the paraxial approximation, from Salamin and Keitel :cite:`Salamin2002`. The paraxial (``gaussian_beam``) fields above are the lowest order of this expansion. The higher orders are needed when the waist is not large compared with the wavelength: :math:`\epsilon = \lambda/(\pi w_0)`, e.g. :math:`\epsilon = 0.18` for :math:`w_0 = 1.44~\mu\mathrm{m}` and :math:`\lambda = 0.8~\mu\mathrm{m}`, so the :math:`\epsilon^2` terms are a few per cent. With :math:`\epsilon`, :math:`\eta`, :math:`\zeta`, :math:`w`, :math:`R`, :math:`\xi`, :math:`\nu`, :math:`\rho`, :math:`S_n`, :math:`C_n` and the phase :math:`\psi` as for ``gaussian_beam``, the fields are

   .. math::

      E_x = E\Big[&S_0 + \epsilon^2\Big(\xi^2 S_2 - \frac{\rho^4 S_3}{4}\Big)
          + \epsilon^4\Big(\frac{S_2}{8} - \frac{\rho^2 S_3}{4}\\
          &- \frac{\rho^2(\rho^2 - 16\xi^2) S_4}{16} - \frac{\rho^4(\rho^2 + 2\xi^2) S_5}{8}
          + \frac{\rho^8 S_6}{32}\Big)\Big],\\
      E_y = E\,\xi\nu\Big[&\epsilon^2 S_2 + \epsilon^4\Big(\rho^2 S_4 - \frac{\rho^4 S_5}{4}\Big)\Big],\\
      E_{z'} = E\,\xi\Big[&\epsilon C_1 + \epsilon^3\Big(-\frac{C_2}{2} + \rho^2 C_3 - \frac{\rho^4 C_4}{4}\Big)\\
          &+ \epsilon^5\Big(-\frac{3C_3}{8} - \frac{3\rho^2 C_4}{8} + \frac{17\rho^4 C_5}{16}
          - \frac{3\rho^6 C_6}{8} + \frac{\rho^8 C_7}{32}\Big)\Big],\\
      cB_x = {}&0,\\
      cB_{y'} = E\Big[&S_0 + \epsilon^2\Big(\frac{\rho^2 S_2}{2} - \frac{\rho^4 S_3}{4}\Big)\\
          &+ \epsilon^4\Big(-\frac{S_2}{8} + \frac{\rho^2 S_3}{4} + \frac{5\rho^4 S_4}{16}
          - \frac{\rho^6 S_5}{4} + \frac{\rho^8 S_6}{32}\Big)\Big],\\
      cB_z = E\,\nu\Big[&\epsilon C_1 + \epsilon^3\Big(\frac{C_2}{2} + \frac{\rho^2 C_3}{2} - \frac{\rho^4 C_4}{4}\Big)\\
          &+ \epsilon^5\Big(\frac{3C_3}{8} + \frac{3\rho^2 C_4}{8} + \frac{3\rho^4 C_5}{16}
          - \frac{\rho^6 C_6}{4} + \frac{\rho^8 C_7}{32}\Big)\Big],

   with the sech envelope

   .. math::

      E = E_L\,\frac{w_0}{w}\, \exp\left(-\frac{r^2}{w^2}\right) \mathrm{sech}\left(2\,\mathrm{asinh}(1)\,\frac{\eta}{c\tau}\right).

   As for ``gaussian_beam``, :math:`E_z = -E_{z'}` and :math:`B_y = -B_{y'}` in the lab frame. The :math:`\epsilon` terms of :math:`E_z` and :math:`B_z` are the longitudinal fields of the ``gaussian_beam`` model, and the :math:`\epsilon^2` terms correct the transverse profile. Unlike the other two models, LEC uses a sech temporal envelope here, which has longer tails than the Gaussian one. The factor :math:`2\,\mathrm{asinh}\,1 = 1.7627` makes the intensity :math:`\mathrm{sech}^2` have the same FWHM :math:`\tau` as the Gaussian models. Because of its tails, the sech pulse still carries 6.6 % more energy at the same FWHM: :math:`\int\mathrm{sech}^2(1.7627\,\eta/c\tau)\,d\eta = 1.135\,c\tau`, against :math:`\int\exp(-4\ln 2\,\eta^2/c^2\tau^2)\,d\eta = \sqrt{\pi/(4\ln 2)}\,c\tau = 1.065\,c\tau`. The envelope enters as a slowly varying factor and is not part of the expansion, so the fields are accurate for :math:`c\tau \gg \lambda`. The fields are linearly polarised only (along :math:`x`): ``polarization`` is ignored.

.. _beam:

Electron beam
-------------

The electrons are loaded by the routine named in ``load_particle_profile`` (``initialize_beam`` in ``src/setup.F90``). All profiles start the beam centred at :math:`z_0 = -\mathrm{initial\_position}\times L` and moving along :math:`+z`; :math:`u_0 = \sqrt{(E_0/mc^2 + 1)^2 - 1}` is the momentum of the kinetic energy :math:`E_0` = ``electron_energy``. The random numbers :math:`r_1, r_2, \dots` are independent and uniform in (0,1), drawn from the Mersenne Twister seeded with ``load_seed``. Each :math:`N_j` is a standard normal number (zero mean, unit variance), made by the Box-Muller transform from two random numbers :math:`r_a, r_b` not used elsewhere:

.. math::

   N_j = \sqrt{-2\ln r_a}\,\cos(2\pi r_b).

``single``
   One electron on the laser axis at :math:`z_0` with momentum :math:`u_0` along :math:`+z`, weight 1 (``electron_number`` is set to 1). No random numbers are drawn.

``gaussian``
   A Gaussian bunch of ``particle_sample`` macro-particles. The positions are

   .. math::

      x = w_b N_1,\quad y = w_b N_2,\quad z = z_0 + w_b N_3,

   with :math:`w_b` = ``beam_size`` the rms size in all three directions, and the momenta

   .. math::

      u_z = u_0 (1 + \sigma_z N_4),\quad u_x = \sigma_x u_0 N_5,\quad u_y = \sigma_y u_0 N_6,

   with :math:`\sigma` = ``beam_sigma_x/y/z``.

``uniform``
   A point source: all macro-particles start at :math:`(0, 0, z_0)`. The kinetic energy is flat in :math:`(0, E_0]`, :math:`E = E_0 r_1`.

``maxwellian``
   A point source with the exponential spectrum :math:`f(E) \propto \exp(-E/T)` (:math:`T` = ``temperature``), truncated at :math:`E_0`. It is sampled by inverse-transform sampling. The normalised distribution on :math:`(0, E_0]` and its cumulative distribution are

   .. math::

      f(E) = \frac{e^{-E/T}}{T\left(1 - e^{-E_0/T}\right)},\qquad
      F(E) = \int_0^E f(E')\,dE' = \frac{1 - e^{-E/T}}{1 - e^{-E_0/T}}.

   :math:`F` rises from :math:`F(0) = 0` to :math:`F(E_0) = 1`, so :math:`E = F^{-1}(r_1)` has the distribution :math:`f`. Solving :math:`F(E) = r_1` gives

   .. math::

      E = -T \ln\left[1 - r_1\left(1 - e^{-E_0/T}\right)\right].

   Every macro-particle lands in :math:`(0, E_0]` and none is rejected. Without the cutoff (:math:`E_0 \to \infty`) this is :math:`E = -T\ln(1 - r_1)`.

``distribution``
   A point source with the kinetic energy sampled from ``load_particle.dat`` in the run directory (``load_from_distribution``): kinetic energy [eV] in ascending order in the first column and the distribution in the second, in any normalisation. The cumulative distribution is built with the trapezoid rule and inverted at :math:`r_1` by linear interpolation. The largest energy in the file sets the range of the photon spectra in place of :math:`E_0`.

For the point sources the momentum :math:`u = \sqrt{(E/mc^2 + 1)^2 - 1}` of each sampled energy points along :math:`+z`, with the transverse spreads :math:`u_x = \sigma_x u N_1`, :math:`u_y = \sigma_y u N_2`; ``beam_sigma_z`` is not used (the spectrum sets the longitudinal spread). With ``incident_angle`` the positions (about the focus) and momenta of every profile are rotated in the :math:`z`-:math:`x` plane (the plane of linear polarisation).

The macro-particles are equally weighted: each of the :math:`N` particles carries :math:`\mathrm{electron\_number}/N` electrons, so the spectrum of the beam is carried by the number of macro-particles per energy, not by their weights. Each MPI rank draws its own ``int(particle_sample/nprocs)`` particles with its own seed; :math:`N` is that number times the number of ranks (a remainder is dropped with a warning). For a Gaussian bunch, trajectory 1 of rank 0 follows the particle closest to the beam axis. Each particle moves independently: there is no space charge.

Particle pushers
----------------

All pushers start with a Boris step of the Lorentz force,

.. math::

   \frac{d\mathbf{u}}{dt} = \mathbf{f}_L = -(\mathbf{E} + \mathbf{w}\times\mathbf{B}),\qquad \mathbf{w} = \mathbf{u}/\gamma

(normalised units, electron charge :math:`-e`), and take :math:`\mathbf{f}_L = \Delta\mathbf{u}/\Delta t` from it to compute the quantum parameter

.. math::

   \chi_e = \frac{\gamma}{E_s}\sqrt{\left(\mathbf{E} + \mathbf{v}\times\mathbf{B}\right)^2 - \left(\boldsymbol{\beta}\cdot\mathbf{E}\right)^2}

and the classically radiated power :math:`I_E \propto \tau_0\gamma^2[f_L^2 - (\mathbf{f}_L\cdot\mathbf{w})^2]`. :math:`\chi_e` is the electron's field strength in its rest frame in units of :math:`E_s`; quantum effects matter from :math:`\chi_e \sim 0.1`.

Lorentz
^^^^^^^

The Boris step only: no radiation reaction. With ``calculate_radiation`` the radiation the electron would emit is still computed (``phtne``).

Landau-Lifshitz (reduced)
^^^^^^^^^^^^^^^^^^^^^^^^^

The Landau-Lifshitz force without the field-derivative term, which is small for :math:`\gamma \gg 1`. In Gaussian units,

.. math::

   \mathbf{F}_{RR} = q(\chi_e)\left\{ \frac{2e^4}{3m^2c^4}\left[\left(\mathbf{E} + \frac{\mathbf{v}}{c}\times\mathbf{B}\right)\times\mathbf{B} + \frac{1}{c}\left(\mathbf{v}\cdot\mathbf{E}\right)\mathbf{E}\right]
   - \frac{2e^4\gamma^2}{3m^2c^5}\left[\left(\mathbf{E} + \frac{\mathbf{v}}{c}\times\mathbf{B}\right)^2 - \frac{(\mathbf{v}\cdot\mathbf{E})^2}{c^2}\right]\mathbf{v}\right\}

is added to the Lorentz force; the second term is the radiated power and dominates for :math:`\gamma \gg 1`. :math:`q = 1` for the classical model.

Sokolov
^^^^^^^

Sokolov's equations of motion add to the velocity a deviation :math:`\delta\mathbf{w}` from :math:`\mathbf{u}/\gamma`, set by the Lorentz force. In normalised units, with :math:`\tau = \tau_0 c/R_m`:

.. math::

   \delta\mathbf{w} = \frac{\tau q(\chi_e)\left[\mathbf{f}_L - \mathbf{w}(\mathbf{f}_L\cdot\mathbf{w})\right]}{1 + \tau q(\chi_e)\,\mathbf{f}_L\cdot\mathbf{w}},\qquad
   \frac{d\mathbf{x}}{dt} = \mathbf{w} + \delta\mathbf{w},\qquad
   \frac{d\mathbf{u}}{dt} = -\left[\mathbf{E} + (\mathbf{w} + \delta\mathbf{w})\times\mathbf{B}\right] - \gamma^2(\mathbf{f}_L\cdot\delta\mathbf{w})\,\mathbf{w}.

The last term is the radiated power :math:`I_{QED} = q(\chi_e) I_E`. :math:`q = 1` for the classical model.

.. _qed-assisted:

QED-assisted model
------------------

Quantum effects reduce the power radiated by an electron below the classical value :math:`I_E` of the same trajectory. With ``enable_qed = true`` the Sokolov and Landau-Lifshitz pushers multiply the radiation reaction by

.. math::

   q(\chi_e) = \frac{I_{QED}}{I_E} = \frac{\int_0^1 \xi\, (dW_{em}/d\xi)\,d\xi}{\text{same in the classical limit}},

the ratio of the quantum to the classical emitted power, computed from the emission rate below. :math:`q` is read from ``TABLE/qed_table.dat`` on 200 logarithmic points :math:`10^{-3} \le \chi_e \le 10^3` and interpolated linearly in :math:`\ln\chi_e`; below :math:`\chi_e = 10^{-3}`, :math:`q = 1`. The motion stays deterministic: every electron loses energy continuously, at the average rate.

.. figure:: /figures/qchi.png

   :math:`q(\chi_e)` from ``TABLE/qed_table.dat`` (black) and its limits for :math:`\chi_e \ll 1` (blue) and :math:`\chi_e \gg 1` (green); right axis: the classical power :math:`P_C = \tfrac{2}{3}\alpha (mc^2)^2\chi_e^2/\hbar` (red dashed) and the quantum power :math:`P_Q = q P_C` (red solid). Made by ``lib/python/plot_qfactor.py``. The limits are:

.. math::

   q(\chi_e\ll 1)\approx 1-\frac{55}{16}\sqrt{3}\,\chi_e + 48\chi_e^2,\qquad
   q(\chi_e\gg 1)\approx\frac{48}{243}\Gamma\left(\tfrac{2}{3}\right)3^{2/3}\chi_e^{-4/3}
   \left[ 1 -\frac{81}{16\Gamma(2/3)}(3\chi_e)^{-2/3} \right].

.. _stochastic:

Stochastic
----------

The Stochastic pusher emits photons one by one, as a Monte Carlo process, following Elkina et al. :cite:`Elkina2011`, Sec. IV. Between emissions the electron moves under the Lorentz force only. In each time step :math:`\Delta t`, after the Boris step:

1. :math:`\chi_e` is computed from the fields and the momentum.
2. A photon is emitted if a uniform random number :math:`r < W(\chi_e)\,\Delta t`, where :math:`W = \int_0^1 (dW_{em}/d\xi)\, d\xi` is the total emission rate.
3. The energy fraction :math:`\xi = \hbar\omega/\gamma mc^2` of the photon is the root of :math:`\int_0^\xi (dW_{em}/d\xi')\, d\xi' = r' W` with a second random number :math:`r'`.
4. The photon momentum :math:`\xi\gamma mc` is subtracted from the electron momentum along its direction (recoil), and the photon is written to ``photons/data.<node>``. The photon is not followed further.

:math:`W(\chi_e)` and the inverse of the cumulative distribution come from ``TABLE/qed_table.dat``, built by ``lib/python/make_qed_table.py`` from the emission rate below: :math:`W` on 200 logarithmic points :math:`10^{-3} \le \chi_e \le 10^3`, and :math:`\xi^{1/3}` at 1024 values of the cumulative probability, spaced densely towards the hard-photon end. LEC interpolates :math:`W` linearly in :math:`(\ln\chi_e, \ln W)` and :math:`\xi^{1/3}` linearly in probability and :math:`\ln\chi_e`. Below :math:`\chi_e = 10^{-3}` it uses the classical scaling :math:`W \propto \chi_e`, :math:`\xi \propto \chi_e` from the first column. ``lib/python/check_qed_tables.py`` compares the tables and this interpolation with the exact rates: :math:`W`, the mean photon energy and :math:`q(\chi_e)` agree to better than :math:`10^{-3}` at every :math:`\chi_e`.

The emission probability per step must stay below :math:`10^{-3}`, so that a step holds at most one emission; otherwise the code stops and asks for a larger ``div``.

Averaged over many electrons, the Stochastic and QED-assisted models lose the same energy (1.6 % apart in the bunch example). The Stochastic electrons straggle: some keep their energy for longer, reach a higher :math:`\chi_e`, and emit harder photons, so the Stochastic photon spectrum extends above the QED-assisted one, and the electron energy spreads more (see :doc:`examples`). The random numbers come from a Mersenne Twister (MT19937) generator seeded with ``qed_seed`` :math:`\times (1 + \mathrm{rank})`, so a run depends on the number of MPI ranks.

Photon emission rate
--------------------

The rate of emission of a photon with energy fraction :math:`\xi` by an electron of Lorentz factor :math:`\gamma` in a locally constant field (nonlinear Compton scattering) is

.. math::

   \frac{dW_{em}}{d\xi}=\frac{\alpha mc^{2}}{\sqrt{3}\pi\hbar\gamma}\left[\left(1-\xi+\frac{1}{1-\xi} \right)K_{2/3}(\delta)
   -\int_{\delta}^{\infty}K_{1/3}(s)ds  \right],\qquad
   \xi=\frac{\hbar\omega}{\gamma mc^{2}},\quad \delta=\frac{2\xi}{3(1-\xi)\chi_e},

with the modified Bessel functions :math:`K_\nu`. For :math:`\chi_e \ll 1`, :math:`\delta \to 2\xi/3\chi_e` and the emitted power :math:`\gamma mc^2\xi\,dW_{em}` becomes the classical synchrotron spectrum

.. math::

   dP = \frac{e^{2}\omega_{c}}{\sqrt{3}\pi c\gamma^{2}}\frac{\omega}{\omega_{c}}\left[2K_{2/3}(\delta)-\int_{\delta}^{\infty}K_{1/3}(s)ds\right]d\omega

with the critical frequency :math:`\omega_c` (``enable_qed = false`` uses this classical spectrum, cut at :math:`\xi = 1`).

The same rate gives the photon spectrum ``phtne`` of the deterministic pushers. The energy radiated by a particle in a stored step is spread over the photon energy bins with the spectrum of its :math:`\chi_e`: a bin from :math:`E_1` to :math:`E_2` receives the photons and energy emitted between :math:`\xi = E_1/\gamma mc^2` and :math:`E_2/\gamma mc^2`, taken as the difference of the cumulative spectra of ``TABLE/qed_table.dat`` (interpolated in :math:`\xi` and :math:`\ln\chi_e`). The spectrum therefore holds exactly the radiated energy, and the soft-photon divergence :math:`dW_{em}/d\xi \propto \xi^{-2/3}` is integrated exactly in the lowest bin. Below :math:`\chi_e = 10^{-3}` the first table column is rescaled classically (the spectrum depends on :math:`\xi/\chi_e`). How the cumulative spectra are tabulated in :math:`\xi` is described next.

.. _spectrum-grid:

Photon-energy grid of the spectrum table
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**What is tabulated.** For each of the 200 values of :math:`\chi_e`, ``TABLE/qed_table.dat`` holds the cumulative photon number and photon energy emitted below the energy fraction :math:`\xi`,

.. math::

   C_N(\xi) = \frac{1}{P}\int_0^{\xi}\frac{dW_{em}}{d\xi'}\,d\xi',\qquad
   C_E(\xi) = \frac{1}{P}\int_0^{\xi}\xi'\,\frac{dW_{em}}{d\xi'}\,d\xi',\qquad
   P = \int_0^{1}\xi\,\frac{dW_{em}}{d\xi}\,d\xi,

so :math:`C_E(1) = 1` (and the same pair for the classical spectrum). Each is stored at 1024 values :math:`\xi_0 = 0 < \xi_1 < \dots < \xi_{1023} = 1`, the *nodes*.

**Where the nodes are.** The nodes are not equally spaced in :math:`\xi`. They are equally spaced in the grid coordinate

.. math::

   g(\xi) = \tfrac{1}{2}\left[\xi^{1/3} + 1 - (1-\xi)^{1/3}\right],\qquad
   g(\xi_m) = \frac{m}{1023},\quad m = 0,\dots,1023.

:math:`g` is not a physical quantity and does not come from the emission rate or any cross section: it is a change of variable that only decides where the spectrum is sampled. Any monotone map from [0, 1] onto [0, 1] would give a valid table; this one puts the nodes where the spectrum changes fastest (see the figure below, panels a and b):

- **Soft photons,** :math:`\xi \to 0`. For every :math:`\chi_e` the rate diverges as :math:`dW_{em}/d\xi \propto \xi^{-2/3}`, so :math:`C_N \propto \xi^{1/3}`: the photon number is finite but rises steeply at small :math:`\xi`. Near :math:`\xi = 0`, :math:`g \approx \tfrac{1}{2}\xi^{1/3}`, so :math:`C_N` grows linearly with the node index and every node interval holds a similar share of the soft photons (panel c). The first node is at :math:`\xi_1 = 7.5\times 10^{-9}`. On a grid uniform in :math:`\xi` with the same 1024 nodes, the first interval :math:`0 < \xi < 1/1023` would already hold 48 % of the photons at :math:`\chi_e = 0.01` and 15 % at :math:`\chi_e = 1`.
- **Hard photons,** :math:`\xi \to 1`. The quantum spectrum is cut off by :math:`\exp[-2\xi/3\chi_e(1-\xi)]`, which at large :math:`\chi_e` lies close to :math:`\xi = 1` (at :math:`\chi_e = 10^3` within :math:`1-\xi \sim 10^{-3}`, a single interval of a uniform grid). The term :math:`-(1-\xi)^{1/3}` clusters the nodes towards :math:`\xi = 1` in the same way: :math:`1 - \xi_{1022} = 7.5\times 10^{-9}`.
- **In between,** averaging the two terms keeps :math:`g` monotone with :math:`g(0) = 0`, :math:`g(1) = 1` and :math:`g(1-\xi) = 1 - g(\xi)`. The spacing is largest at :math:`\xi = 0.5`, :math:`1.8\times 10^{-3}`, about twice that of a uniform grid.

The exponent 1/3 at the soft end follows from the :math:`\xi^{-2/3}` law; using the mirror image at the hard end and equal weights for the two terms is a convenient choice, not a derived one. ``lib/python/check_qed_tables.py`` checks the result: the number and energy of the photons below :math:`\xi = \min(\chi_e, 0.5)`, as LEC interpolates them, agree with the exact spectrum to better than :math:`10^{-3}` for :math:`\chi_e` on and between the table columns.

**How LEC uses the nodes.** :math:`g` has no closed-form inverse, so ``initialize_simulation`` computes the node positions :math:`\xi_m` once, by bisection on :math:`g(\xi) = m/1023` (each pass halves the bracket, until it is within the relative precision of the build, at most 79 passes in double precision), and keeps them in the array ``xi_node``; the end nodes are set to exactly 0 and 1. For each stored step of each particle, ``radiation`` then fills the photon energy bins in order. For a bin from :math:`\xi_a` to :math:`\xi_b`:

1. it finds the node interval :math:`\xi_m \le \xi_b < \xi_{m+1}`, continuing from the interval of the previous bin edge (the edges increase, so the search only moves forward);
2. it interpolates :math:`C_N` and :math:`C_E` linearly in :math:`\xi` between the two nodes, after interpolating each node value linearly in :math:`\ln\chi_e` between the two table columns around :math:`\chi_e`;
3. it adds :math:`C_N(\xi_b) - C_N(\xi_a)` photons and :math:`C_E(\xi_b) - C_E(\xi_a)` of the radiated energy to the bin (panel d).

The walk stops once :math:`C_E` has reached its total. The bin loop needs no cube roots: :math:`g` is evaluated only at start-up.

.. _fig-spectrum-grid:

.. figure:: /figures/spectrum_grid.png

   Photon-energy grid of the spectrum table. (a) The nodes :math:`\xi_m` (red squares) are the values of :math:`\xi` at which :math:`g(\xi)` takes equally spaced values (blue dots), drawn here for 11 nodes; the dotted diagonal is a uniform grid in :math:`\xi`. (b) Node spacing :math:`\xi_{m+1}-\xi_m` of the 1024-node table against a uniform grid: the nodes are about :math:`10^{-8}` apart at both ends. (c) Cumulative photon number on the nodes for three :math:`\chi_e`, which follows :math:`\xi^{1/3}` at small :math:`\xi`. (d) Filling one photon energy bin :math:`[\xi_a, \xi_b]` at :math:`\chi_e = 1`: :math:`C_E` is interpolated between the nodes at both edges and the difference goes into the bin. Made by ``lib/python/plot_spectrum_grid.py``.

.. _pairs:

Pair production
---------------

.. note::

   (to do) Pair production is disabled in this version: ``output_pairs`` is ignored with a warning and ``pairs`` is not called. The description below is of the code in ``src/pairs.F90``, which is kept for a later release.

With ``output_pairs = true`` the photon spectrum of the run is sent through a converter target, and the photons above :math:`2mc^2` produce electron-positron pairs in the Coulomb field of its nuclei (Bethe-Heitler). For each photon energy the conversion probability is :math:`1 - \exp(-\kappa\sigma_{BH})` with the total Bethe-Heitler cross section :math:`\sigma_{BH}` of gold (Z = 79), and the positron energy follows the differential cross section (``pair_init`` in ``src/setup.F90``, ``pairs`` in ``src/pairs.F90``). The converter (``zcom`` in ``src/modules.F90``) and the thickness factor :math:`\kappa` (``3.0e-5_dp`` in ``src/pairs.F90``) are fixed in the code. The result is the positron spectrum ``pairTT<job>.dat``. Nonlinear Breit-Wheeler pair production in the laser field is not included.
