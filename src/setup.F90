module setup_common
   use io_common
   use constants_common
   implicit none
contains
!----------------------
subroutine initialize_simulation()
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   character(len=512) :: table_location
   integer :: nhead(3), inode, iter
   real(dp) :: gnode, xlo, xhi, xmid
   ! the table file is double precision whatever dp is
   real(r8) :: chi_range(2), q_r8(200)
   real(r8),allocatable :: buf1(:), buf2(:,:), buf3(:,:,:)

   pi = 4.0_dp*atan(1.0_dp)
   pi2 = pi*2.0_dp

   vl = 3.0_dp*1.0e8_dp                ! light speed           [m/s]
   el = 2.74_dp*1.0e3_dp*sqrt(sl)      ! peak electric field   [V/m]
   bl = 9.28_dp*1.0e-2_dp*sqrt(sl)     ! peak magnetic field   [Gauss]
   rm = 1.7_dp*1.0e1_dp/bl             ! typical Larmor radius [m]
   rd1 = rm/div                        ! grid size             [m]
   rd2 = pw/div2
   rd = min(rd1,rd2)
   rx = rm                             ! unit scale            [m]
   rt = 0.5_dp*rd/vl                   ! time step             [s]
   rt2 = rt*div                        ! unit time             [s]
   dz = real(1.0_dp/div,dp)*rd/rd1     ! normalized grid size
   dt = 0.5_dp*dz                      ! normalized time step
   em = ev/(0.511e6_dp*rmass)          ! normalized kinetic energy
   ! initial electron momentum |u0| = gamma*beta and speed v0/c along +z;
   ! initialize_beam puts vz into re(6) (pz), tilted by incident_angle in
   ! the z-x plane. vx, vy are scratch globals here.
   vz = sqrt((em + 1.0_dp)**2 - 1.0_dp)! |u0|, along +z
   wz = vz/(em + 1.0_dp)               ! v0/c, along +z
   vx = 0.0_dp
   vy = 0.0_dp
   ! pulse length L of the field envelope from the intensity FWHM tfwhm:
   ! exp(-(eta/L)^2) (wavepacket, gaussian_beam): FWHM = sqrt(2 ln 2) L/c,
   ! sech(eta/L) (paraxial): FWHM = 2 asinh(1) L/c
   select case (trim(laser_pulse))
   case ('paraxial')
      pp = tfwhm*vl/(2.0_dp*asinh(1.0_dp))
   case default
      pp = tfwhm*vl/sqrt(2.0_dp*log(2.0_dp))
   end select
   ppt = pp/vl
   ! waist radius w0 from the FWHM diameter of the intensity at focus: all
   ! three models have the field exp(-r^2/w0^2), so FWHM = sqrt(2 ln 2) w0
   sp = spfwhm/sqrt(2.0_dp*log(2.0_dp))
   ww = pw/rd*dz                       ! normalized wavelength
   wk = pi2/ww                         ! normalized wave number
   wp = pp/rd*dz                       ! normalized pulse length
   ws = sp/rd*dz                       ! normalized waist radius
   wpi = 1.0_dp/wp
   wsi = 1.0_dp/ws
   pin = bin/(0.511e6_dp*rmass)        ! normalized bin size
   rin = em/emitgrid                   ! reference bin size
   wb = alpha/rd*dz                    ! normalized transverse beam size
   pqm = -1.0_dp/rmass

   if(loadseed.ne.0) use_load_seed = .true.
   if(qedseed.ne.0) use_qed_seed = .true.

   write(log_file_unit,*) " "
   write(log_file_unit,*) "Parameters for pulse laser"
   write(log_file_unit,*) " "
   select case (trim(polarization))
   case ('circular')
      write(log_file_unit,*) "Laser polarization: circular"
      polar = 1.0_dp
   case default   ! linear (check_parameters rejects anything else)
      write(log_file_unit,*) "Laser polarization: linear"
      polar = 0.0_dp
   end select
   write(log_file_unit,*) " "
   select case (trim(laser_pulse))
   case ('wavepacket')
      write(log_file_unit,*) "Wave packet (plane wave, Gaussian envelopes)"
   case ('gaussian_beam')
      write(log_file_unit,*) "Focused Gaussian beam (paraxial, Gouy phase)"
   case ('paraxial')
      write(log_file_unit,*) "5th order Paraxial approximation"
   end select
   write(log_file_unit,*) " "
   write(log_file_unit,*) "Laser Intensity           [W/cm2]", sl
   write(log_file_unit,*) "Peak electric field         [V/m]", el
   write(log_file_unit,*) "Peak magnetic field       [Gauss]", bl
   write(log_file_unit,*) "Larmor radius for light speed [m]", rm
   write(log_file_unit,*) "laser wavelength              [m]", pw
   write(log_file_unit,*) "pulse duration (FWHM)         [s]", tfwhm
   write(log_file_unit,*) "pulse length L                [m]", pp
   write(log_file_unit,*) "L/c                           [s]", ppt
   write(log_file_unit,*) "spot size (FWHM diameter)     [m]", spfwhm
   write(log_file_unit,*) "waist radius w0 (1/e2)        [m]", sp

   write(log_file_unit,*) " "
   write(log_file_unit,*) "Parameters for electron beam"
   write(log_file_unit,*) "particle profile           ", trim(load_particle_profile)
   select case (trim(load_particle_profile))
   case ('single', 'gaussian')
      write(log_file_unit,*) "initial kinetic energy [eV]", ev
      write(log_file_unit,*) "initital momentum    [p/mc]", vz
      write(log_file_unit,*) "initital 3 - velocity [v/c]", wz
   case ('uniform')
      write(log_file_unit,*) "kinetic energy flat in (0, E], E [eV]", ev
   case ('maxwellian')
      write(log_file_unit,*) "kinetic energy ~ exp(-E/T), T [eV]   ", temperature
      write(log_file_unit,*) "cutoff energy                   [eV] ", ev
   case ('distribution')
      write(log_file_unit,*) "kinetic energy from: load_particle.dat"
   end select
   if(trim(load_particle_profile).ne.'single') then
      write(log_file_unit,*) "momentum spread x [%]", sigmax*100
      write(log_file_unit,*) "momentum spread y [%]", sigmay*100
      if(trim(load_particle_profile).eq.'gaussian')&
      &write(log_file_unit,*) "momentum spread z [%]", sigmaz*100
   end if
   write(log_file_unit,*) "number of shot",shot
   write(log_file_unit,*) " "
   write(log_file_unit,*) "Parameters for computation"
   write(log_file_unit,*) " "
   write(log_file_unit,*) "Larmor radius/grid separation      ", div
   write(log_file_unit,*) "Laser wavelength/grid separation   ", div2
   write(log_file_unit,*) "grid separation,Rd1,Rd2         [m]", rd1, rd2
   write(log_file_unit,*) "grid separation,Rd=MIN(Rd1,Rd2) [m]", rd
   write(log_file_unit,*) "physical time step interval     [s]", rt
   write(log_file_unit,*) "physical unit time              [s]", rt2
   write(log_file_unit,*) "energy bin size of spectrum    [eV]", bin

   ! tau0 = 2 r_e/(3 c) [s]; 1/alpha is alpha_inv (CODATA 2018)
   palf = 6.266425e-24_dp
   alf  = palf*dt/rt
   alf2 = alf*alpha_inv*9.0_dp/4.0_dp
   comp = palf*alpha_inv*vl*3.0_dp*pi
   write(log_file_unit,*) "coefficient for radiation [s]", palf
   write(log_file_unit,*) "Compton wavelength        [m]", comp
   select case (trim(pusher))
   case ('lorentz')
      write(log_file_unit,*) " "
      write(log_file_unit,*) "Particle pusher: Lorentz"
      write(log_file_unit,*) " "
   case ('sokolov')
      write(log_file_unit,*) " "
      write(log_file_unit,*) "Particle pusher: Sokolov"
      if (enable_qed) write(log_file_unit,*) "QED_assisted"
   case ('landau_lifshitz')
      write(log_file_unit,*) " "
      write(log_file_unit,*) "Particle pusher: reduced Landau Lifshitz"
      if (enable_qed) write(log_file_unit,*) "QED_assisted"
   case ('stochastic')
      write(log_file_unit,*) " "
      write(log_file_unit,*) "Particle pusher: Lorentz"
      write(log_file_unit,*) "        USE QED: Stochastic"
   end select

   if(.not.enable_qed) write(log_file_unit,*) "Classical"
   write(log_file_unit,*) " "

   write(log_file_unit,*) "max time step",ksmax
   ksout = 1
   ksoutp = 1
   if(ksmax.ge.10000) ksout = ksmax/10000
   if(ksmax.ge.1000000) ksoutp = ksmax/1000000
   pksout = real(ksoutp,dp)
!     Setup for theoretical cross sections

   emaxv = 1000.0_dp
   we0 = (log(emaxv) - log(0.001_dp))/199.0
   we0i = 1.0_dp/we0

!     QED table (lib/python/make_qed_table.py): on chi_n = 1e-3 exp(we0 n),
!     n = 0..199, the emission rate W and the inverse cumulative
!     distribution of the photon energy (Stochastic pusher), the quantum
!     reduction q(chi) of the radiated power (QED-assisted Sokolov /
!     Landau-Lifshitz) and the cumulative quantum and classical spectra
!     (photon spectrum phtne of the deterministic pushers). chi_index
!     (radiation_common) gives the position on this grid.
   table_location = locate_table('qed_table.dat')
!     The table is big-endian unformatted; convert= keeps this working
!     without a compiler-wide -fconvert flag (gfortran-only).
   open(table_unit,file=table_location,form='unformatted'&
   &,convert='big_endian')
   read(table_unit) nhead
   read(table_unit) chi_range
   nchi_samp = nhead(1)
   ny_spec = nhead(2)
   nu_samp = nhead(3)
!     Sanity check: a wrong-endianness read gives absurd sizes; the chi
!     grid must be the one of chi_index and q_tab
   if((nchi_samp.ne.200).or.(ny_spec.lt.2).or.(ny_spec.gt.1000000)&
   &.or.(nu_samp.lt.2).or.(nu_samp.gt.1000000)&
   &.or.(abs(chi_range(1) - 1.0e-3_r8).gt.1.0e-12_r8)&
   &.or.(abs(chi_range(2) - 1.0e3_r8).gt.1.0e-6_r8)) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'QED table read garbage or has another chi grid'
         write(*,*) '(endianness? rebuild with lib/python/make_qed_table.py)'
         write(*,*) trim(table_location)
      end if
      call mpi_abort(mpi_comm_world,1,ierr)
   end if
   allocate(w_samp(nchi_samp), s_samp(nu_samp,nchi_samp))
   allocate(spec_tab(ny_spec,nchi_samp,4))
   allocate(buf1(nchi_samp))
   read(table_unit) buf1
   w_samp = real(buf1,dp)
   read(table_unit) q_r8
   q_tab = real(q_r8,dp)
   allocate(buf3(ny_spec,nchi_samp,4))
   read(table_unit) buf3
   spec_tab = real(buf3,dp)
   allocate(buf2(nu_samp,nchi_samp))
   read(table_unit) buf2
   s_samp = real(buf2,dp)
   deallocate(buf1, buf2, buf3)
   close(table_unit)
   write(log_file_unit,*) "QED table: ", trim(table_location)

   ! xi at the nodes of spec_tab: invert g(xi) = [xi^(1/3) + 1 - (1-xi)^(1/3)]/2
   ! (monotone) by bisection. Each pass halves [xlo, xhi]; the loop stops
   ! when the bracket is within the relative precision of real(dp), which
   ! also resolves the nodes near xi = 0 (xi_2 ~ 7.5e-9). The end nodes are
   ! exactly 0 and 1.
   allocate(xi_node(ny_spec))
   xi_node(1) = 0.0_dp ; xi_node(ny_spec) = 1.0_dp
   do inode = 2,ny_spec - 1
      gnode = real(inode - 1,dp)/real(ny_spec - 1,dp)
      xlo = 0.0_dp ; xhi = 1.0_dp
      iter = 0
      do
         xmid = 0.5_dp*(xlo + xhi)
         if(0.5_dp*(xmid**(1.0_dp/3.0_dp) + 1.0_dp - (1.0_dp - xmid)**(1.0_dp/3.0_dp)).lt.gnode) then
            xlo = xmid
         else
            xhi = xmid
         end if
         iter = iter + 1
         if((xhi - xlo).le.epsilon(1.0_dp)*xhi) exit
         if(iter.ge.200) exit           ! guard; convergence takes < 100 passes
      end do
      xi_node(inode) = 0.5_dp*(xlo + xhi)
   end do

   if(.not.enable_qed) q_tab = 1.0_dp

   if((myrank.eq.0).and.trim(load_particle_profile).eq.'distribution')&
   &write(*,*) "Load particle energies from: load_particle.dat"

   if((myrank.eq.0).and.calculate_radiation)&
   &write(*,*) 'Produce radiation'

   if((myrank.eq.0).and.output_pairs)&
   &write(*,*) 'Produce pairs'

   return
end subroutine initialize_simulation
!-----------------------
subroutine initialize_beam()
!-----------------------
!   Load the electrons with the routine selected by load_particle_profile:
!     single        one electron on the axis (electron_energy)
!     gaussian      Gaussian bunch: x, y, z with rms beam_size, momentum
!                   electron_energy with relative rms spreads beam_sigma_x/y/z
!     uniform       point source, kinetic energy flat in (0, electron_energy]
!     maxwellian    point source, kinetic energy ~ exp(-E/temperature),
!                   truncated at electron_energy
!     distribution  point source, kinetic energy sampled from load_particle.dat
!   The beam is centred at z = -initial_position*L and moves along +z;
!   incident_angle tilts it about the focus in the z-x plane. The point
!   sources get the transverse momentum spreads beam_sigma_x/y (relative to
!   each particle's momentum). Macro-particles are equally weighted:
!   wight = 1/(itotal*nprocs), so the weights of all ranks sum to 1 and
!   wight*electron_number is the number of electrons a macro-particle carries.
!   Each rank draws its own itotal = particle_sample/nprocs particles.
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use omp_lib
   use out_common
   use diagnostic_common
   implicit none
   integer :: i, ihead

   seed = 20200720
   if(use_load_seed) seed = loadseed
   seed = int(mod(int(seed,8)*(1 + myrank),2147483647_8))   ! no int32 overflow
   if(seed.eq.0) seed = 1
   call rand_init(seed)
   write(log_file_unit,*) " "
   write(log_file_unit,*) 'loading seed =', seed, '(rank r: seed of rank 0 x (1 + r))'
   write(log_file_unit,*) " "

   inc_ang = inc_ang/180.0_dp*pi
   ihead = 0

   select case (trim(load_particle_profile))
   case ('single')
      call load_single
   case ('gaussian')
      call load_gaussian(ihead)
   case ('uniform', 'maxwellian', 'distribution')
      call load_point_source
   end select

   ! sample_per_proc particles, evenly spaced over this rank's itotal;
   ! written to trajectory<i>/data.<node>
   allocate(ne_sample(sample_per_proc))
   do i = 1,sample_per_proc
      ne_sample(i) = (itotal/(sample_per_proc + 1))*i + 1
      write(log_file_unit,*) "sampling electron number", i, ne_sample(i)
   end do
   ! Gaussian bunch: trajectory1 of rank 0 follows the particle closest
   ! to the beam axis
   if((ihead.gt.0).and.(myrank.eq.0)) then
      ne_sample(1) = ihead
      write(log_file_unit,*) "sample 1 of rank 0 = particle closest to the axis", ihead
   end if

   ! phtn feeds the spectra of the deterministic pushers (radiation). The
   ! Stochastic pusher writes photons/data.<node> instead and bins the
   ! photon energies into emitt3 for the Bethe-Heitler pairs.
   if(calculate_radiation .and. trim(pusher) /= 'stochastic') then
      allocate(phtn(6,ksmax,itotal))
      phtn = 0.0_dp
   end if
   if(trim(pusher) == 'stochastic') then
      allocate(emitt3(emitgrid))
      emitt3 = 0.0_dp
   end if

   if(myrank.eq.0) then
      write(*,*) "Set beam OK"
      write(*,*) "Total particle", itotal*nprocs
      write(log_file_unit,*) "Total particle", itotal*nprocs
   end if

   if(trim(pusher) == 'stochastic') then
      seed = 20201129
      if(use_qed_seed) seed = qedseed
      ! integer(8) product reduced mod 2**31-1: a default-integer product
      ! overflows from about rank 106. Unchanged for smaller ranks.
      seed = int(mod(int(seed,8)*(1 + myrank),2147483647_8))
      if(seed.eq.0) seed = 1
      call rand_init(seed)
      write(log_file_unit,*) " "
      write(log_file_unit,*) 'QED seed =', seed, '(rank r: seed of rank 0 x (1 + r))'
      write(log_file_unit,*) " "
   end if

   return
end subroutine initialize_beam
!-----------------------
subroutine load_single
!-----------------------
!   One electron on the axis at z = -initial_position*L, moving along +z
!   with electron_energy, tilted by the incident angle in the z-x plane.
   use sim_common
   use r_common
   implicit none

   enum = 1.0_dp
   write(log_file_unit,*) "single electron"
   write(log_file_unit,*) "electron number per shot = 1  "
   itotal = 1
   jj = 0
   allocate(re(11,1),wight(1))
   re(1,1)  = wp*xinit*sin(inc_ang)
   re(2,1)  = 0.0_dp
   re(3,1)  = 0.0_dp - wp*xinit*cos(inc_ang)
   re(4,1)  = vz*(-1.0_dp)*sin(inc_ang)
   re(5,1)  = 0.0_dp
   re(6,1)  = vz*cos(inc_ang)
   wight(1) = 1.0_dp

   return
end subroutine load_single
!-----------------------
subroutine load_gaussian(ihead)
!-----------------------
!   Gaussian bunch: x, y, z - z0 each normal with rms beam_size (wb),
!   z0 = -initial_position*L; pz = |u0|(1 + beam_sigma_z N),
!   px = |u0| beam_sigma_x N, py = |u0| beam_sigma_y N with N standard
!   normal and |u0| from electron_energy. Returns in ihead the index of the
!   particle closest to the axis (before the tilt).
   use sim_common
   use r_common
   implicit none
   integer,intent(out) :: ihead
   integer :: i
   real(dp) :: r2, r2min

   call allocate_beam
   write(log_file_unit,*) "rms beam size, x y z   [m]", alpha
   write(log_file_unit,*) "electron number per shot  ", enum
   write(log_file_unit,*) "incident angle    [degree]", inc_ang*180.0_dp/pi

   r2min = huge(1.0_dp)
   ihead = 1
   do i = 1,itotal
      re(1,i) = wb*gauss_random()
      re(2,i) = wb*gauss_random()
      re(3,i) = 0.0_dp - wp*xinit + wb*gauss_random()
      re(4,i) = sigmax*vz*gauss_random()
      re(5,i) = sigmay*vz*gauss_random()
      re(6,i) = vz + sigmaz*vz*gauss_random()
      r2 = re(1,i)**2 + re(2,i)**2
      if(r2.lt.r2min) then
         r2min = r2
         ihead = i
      end if
      call tilt_particle(i)
   end do

   return
end subroutine load_gaussian
!-----------------------
subroutine load_point_source
!-----------------------
!   All particles start at x = y = 0, z = -initial_position*L. The kinetic
!   energy E (in mc^2) is drawn by load_particle_profile:
!     uniform       E = em u                             flat in (0, em]
!     maxwellian    E = -T ln(1 - u (1 - exp(-em/T)))     exp(-E/T), E <= em
!     distribution  inverse CDF of load_particle.dat (load_from_distribution)
!   with u uniform in (0,1), em from electron_energy and T from temperature.
!   The momentum |u| = sqrt((E + 1)^2 - 1) points along +z, plus transverse
!   spreads |u| beam_sigma_x N and |u| beam_sigma_y N.
   use sim_common
   use r_common
   implicit none
   integer :: i
   real(dp) :: random, ekin, umom, tnorm, keep

   call allocate_beam
   write(log_file_unit,*) "point source"
   write(log_file_unit,*) "electron number per shot  ", enum
   write(log_file_unit,*) "incident angle    [degree]", inc_ang*180.0_dp/pi

   tnorm = temperature/(0.511e6_dp*rmass)
   keep = 1.0_dp
   ! fraction of the exponential kept below the cutoff; exp underflows to
   ! 0 for a cutoff far above T, the untruncated limit
   if(trim(load_particle_profile).eq.'maxwellian') keep = 1.0_dp - exp(-em/tnorm)

   do i = 1,itotal
      select case (trim(load_particle_profile))
      case ('uniform')
         ekin = em*random()
      case ('maxwellian')
         ekin = -tnorm*log(1.0_dp - random()*keep)
      case default
         ekin = load_from_distribution()
      end select
      umom = sqrt(max((ekin + 1.0_dp)**2 - 1.0_dp, 0.0_dp))
      re(1,i) = 0.0_dp
      re(2,i) = 0.0_dp
      re(3,i) = 0.0_dp - wp*xinit
      re(4,i) = sigmax*umom*gauss_random()
      re(5,i) = sigmay*umom*gauss_random()
      re(6,i) = umom
      call tilt_particle(i)
   end do

   return
end subroutine load_point_source
!-----------------------
subroutine allocate_beam
!-----------------------
!   itotal = particle_sample/nprocs particles per rank, equal weights
!   1/(itotal*nprocs); jj is the rank's offset in the global numbering.
   use sim_common
   use mpi_common
   use r_common
   implicit none

   itotal = particle_sample/nprocs
   jj = myrank*itotal
   allocate(re(11,itotal),wight(itotal))
   re = 0.0_dp
   wight = 1.0_dp/real(itotal*nprocs,dp)
   if((myrank.eq.0).and.(itotal*nprocs.ne.particle_sample))&
   &write(*,*) 'WARNING: particle_sample is not a multiple of the rank number; using', itotal*nprocs
   write(log_file_unit,*) "particle_sample                   ", particle_sample
   write(log_file_unit,*) "total process number, nprocs      ", nprocs
   write(log_file_unit,*) "particle number per rank, itotal  ", itotal
   write(log_file_unit,*) "rank r pushes particles r*itotal + 1 to (r + 1)*itotal"

   return
end subroutine allocate_beam
!-----------------------
subroutine tilt_particle(i)
!-----------------------
!   Rotate position (about the focus) and momentum of particle i by the
!   incident angle in the z-x plane.
   use sim_common
   implicit none
   integer,intent(in) :: i
   real(dp) :: zz, xx

   zz = re(3,i) ; xx = re(1,i)
   re(3,i) = zz*cos(inc_ang) + xx*sin(inc_ang)
   re(1,i) = xx*cos(inc_ang) - zz*sin(inc_ang)
   zz = re(6,i) ; xx = re(4,i)
   re(6,i) = zz*cos(inc_ang) + xx*sin(inc_ang)
   re(4,i) = xx*cos(inc_ang) - zz*sin(inc_ang)

   return
end subroutine tilt_particle
!-----------------------
function gauss_random()
!-----------------------
!   Standard normal deviate (Box-Muller, one of the pair).
   use sim_common, only: pi
   implicit none
   real(dp) :: gauss_random, random

   gauss_random = sqrt(-2.0_dp*log(random()))*cos(2.0_dp*pi*random())

   return
end function gauss_random
!---------------------------
function load_from_distribution()
!---------------------------
!   Kinetic energy (in mc^2) of one macro-particle sampled from
!   load_particle.dat (column 1: kinetic energy [eV], ascending; column 2:
!   distribution per point, any normalisation). The file is read once; the
!   cumulative distribution is built with the trapezoid rule and normalised
!   to 1, and the energy is interpolated linearly in it (piecewise-constant
!   pdf between the file points). Sets em to the largest energy in the
!   file (used for the spectrum range).
   use sim_common
   use out_common
   implicit none
   real(dp) :: load_from_distribution
   integer :: ip, ios, lo, hi, mid
   real(dp) :: e1, f1, random, u, frac
   real(dp),allocatable,dimension(:),save :: ex_axis, cdf
   integer,save :: np_load = 0

   if(np_load.eq.0) then
      open(loadfile_unit,file=trim(data_file)//&
      &'load_particle.dat',status='OLD')
      do
         read(loadfile_unit,*,iostat=ios) e1, f1
         if(ios.ne.0) exit
         np_load = np_load + 1
      end do
      if(np_load.lt.2) then
         write(*,*) '*** ERROR *** load_particle.dat needs at least 2 lines'
         stop
      end if
      allocate(ex_axis(np_load), cdf(np_load))
      rewind(loadfile_unit)
      do ip = 1,np_load
         read(loadfile_unit,*) ex_axis(ip), cdf(ip)
      end do
      close(loadfile_unit)
      ex_axis = ex_axis/(0.511e6_dp*rmass)
      ! cdf holds the distribution here; turn it into the cumulative sum
      f1 = cdf(1)
      cdf(1) = 0.0_dp
      do ip = 2,np_load
         e1 = cdf(ip)
         cdf(ip) = cdf(ip - 1) + 0.5_dp*(f1 + e1)*(ex_axis(ip) - ex_axis(ip - 1))
         f1 = e1
      end do
      if(cdf(np_load).le.0.0_dp) then
         write(*,*) '*** ERROR *** load_particle.dat: distribution is zero'
         stop
      end if
      cdf = cdf/cdf(np_load)
      em = maxval(ex_axis)
      write(log_file_unit,*) "load_particle.dat points       ", np_load
      write(log_file_unit,*) "largest kinetic energy [eV]    ", em*0.511e6_dp*rmass
   end if

   u = random()
   ! bisection: cdf(lo) <= u < cdf(hi)
   lo = 1
   hi = np_load
   do while(hi - lo.gt.1)
      mid = (lo + hi)/2
      if(cdf(mid).le.u) then
         lo = mid
      else
         hi = mid
      end if
   end do
   frac = (u - cdf(lo))/(cdf(hi) - cdf(lo))
   load_from_distribution = ex_axis(lo) + frac*(ex_axis(hi) - ex_axis(lo))

   return
end function load_from_distribution
!-------------------------
subroutine pair_init
!-------------------------
!   cross section of Bremsstrahlung & pair production (Bethe-Heitler)
   use random_common
   use mpi_common
   use out_common
   implicit none
   integer :: i,j
   real(dp) :: pi,pi2
   real(dp) :: totalmin,totalmin2,corrct
   real(dp) :: kx,k0,dk,kk,k,e0,p0,e,p,el,ec,ee,ppi,p3i,p3j
   real(dp) :: d1,d2,d3,d4,d5,fd,fd0,fd1,v0,v1,cor0,cor1,cor2
   real(dp) :: ele,red,totl
   real(dp),dimension(le0,lpx) :: resulth
   real(dp),dimension(le0,lpx) :: resulti
   real(dp),dimension(le0,lpx) :: resultj
   real(dp),dimension(le0,lpx) :: resultk

   pi  = 4.0_dp*atan(1.0_dp)
   pi2 = pi*2.0_dp

   totalmin = log(183.0_dp/zcm3)
   totalmin2 = 0.925_dp*(zcom/alpha_inv)**2 ! for high Z
!     totalmin2 = 1.200d0*(zcom/alpha_inv)**2 ! for  low Z
   dp1 = (log(emax)-log(2.0_dp))/bpx
   corrct = 0.6_dp/82.0_dp*zcom

   do j = 1,lpx
      kx = exp(dp1*real(j-1,dp))*2.0_dp   ! initial photonn energy in x
      k0 = sqrt(kx**2)
      dk =(k0 - 2.0_dp)/real(le0,dp)       ! minus 2*mc^2
      kk = 1.0_dp/(k0*k0*k0)
      if(k0.le.2.0_dp) cycle
      do i = 1,le0
         k = dk*(real(i,dp)-0.5_dp) ! ratio of emission positron energy
         e0 = k + 1.0_dp          ! positron energy
         p0 = sqrt(e0**2-1.0_dp)  ! positron momentum

         e = k0 - e0
         p = sqrt(e**2-1.0_dp)

         el = 2.0_dp*log((e*e0 + p*p0 + 1.0_dp)/k0) ! L
         ec = 2.0_dp*log(e0 + p0)                 ! E+
         ee = 2.0_dp*log(e + p)                   ! E-

         ppi = 1.0_dp/(p0*p)
         p3i = 1.0_dp/(p0**3)
         p3j = 1.0_dp/(p**3)

         d1 = -4.0_dp/3.0_dp - 2.0_dp*e*e0*(p**2 + p0**2)*ppi**2
         d2 = ec*e*p3i + ee*e0*p3j - ee*ec*ppi
         d3 = (8.0_dp/3.0_dp*e*e0*ppi)
         d4 = (k0**2*(ppi**3))*((e0*e)**2 + (p0*p)**2)
         d5 = (0.5_dp*k0*ppi)*((e0*e - p0**2)*ec*p3i&
         &+(e0*e - p**2)*ee*p3j + 2.0_dp*k0*e0*e*(ppi**2))
         fd = (p0*p*kk*(d1 + d2 + el*(d4 - d3 - d5)))*(k0 - 2.0_dp)

         resulth(i,j) = fd

!   Relativistic & screening

         el = (e**2 + e0**2 + (2.0_dp/3.0_dp)*e*e0)*totalmin
         ec = e*e0/9.0_dp
         fd0 = 4.0_dp*kk*(el - ec)*(k0 - 2.0_dp)

         resulti(i,j) = fd0

!   Coulomb correction for relativistic case

         el = (e**2 + e0**2 + (2.0_dp/3.0_dp)*e*e0)*totalmin2
         fd1 = -2.0_dp*kk*el*(k0 - 2.0_dp)

         resultj(i,j) = fd1 + fd0

!   Coulomb correction for non relativistic case

         v0 = p0/sqrt(1.0_dp + p0**2)
         v1 = p/sqrt(1.0_dp + p**2)
         cor0 = corrct/v0
         cor1 = corrct/v1
         cor2 = pi2*pi2*cor0*cor1/(exp(pi2*cor0) - 1.0_dp)&
         &/(1.0_dp - exp(-pi2*cor1))
         resultk(i,j) = fd*cor2
      end do
   end do

   resultl = 0.0_dp
   do j = 1,lpx
      kx = exp(dp1*real(j - 1,dp))*2.0_dp  ! initial photonn energy in x
      k0 = sqrt(kx**2)
      dk = (k0 - 2.0_dp)/real(le0,dp)       ! minus 2*mc^2
      kk = 1.0_dp/(k0*k0*k0)

      do i = 1,le0
         k = dk*(real(i,dp)-0.5_dp)  ! ratio of emission positron energy
         e0 = k + 1.0_dp           ! positron energy
         p0 = sqrt(e0**2 - 1.0_dp) ! positron momentum

         e = k0 - e0
         p = sqrt(e**2 - 1.0_dp)

         el = min(e,e0)
         ee = e*e0/k0
         if((ee.gt.8.0_dp).and.(ee.lt.24.0_dp)) then
            ele =(ee - 8.0_dp)/16.0_dp
            red = (1.0_dp - ele)*resulth(i,j) + ele*resultj(i,j)
            resultl(i,j) = red
         else if(ee.ge.24.0_dp) then
            resultl(i,j) = resultj(i,j)
         else if((el.gt.0.1_dp).and.(el.lt.0.6_dp)) then
            ele =( el - 0.1_dp)/0.5_dp
            red = (1.0_dp - ele)*resultk(i,j) + ele*resulth(i,j)
            resultl(i,j) = red
         else if(el.le.0.1_dp) then
            resultl(i,j) = resultk(i,j)
         else
            resultl(i,j) = resulth(i,j)
         end if
      end do
   end do

   do j = 1,lpx
      kx = exp(dp1*real(j - 1,dp))*2.0_dp  ! initial photonn energy in x
      k0 = sqrt(kx**2)
      dk = (k0 - 2.0_dp)/real(le0,dp)       ! MINus 2*mc^2
      totl = 0.0_dp
      do i = 1,le0
         if(k0.gt.2.0_dp) then
            k = dk/(k0 - 2.0_dp)
            totl = totl + resultl(i,j)*k
         end if
      end do
      totalh(j) = totl
   end do
!
   do j = 1,lpx
      totl = 0.0_dp
      do i = 1,le0
         totl = totl + resultl(i,j)/real(le0,dp)
      end do
      totalh2(j) = totl
   end do

   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'Bethe-Heitler', jobno
      open (loadfile_unit,file=fo_name2,form='formatted',status='unknown')
!
      do i = 1,lpx
         write(loadfile_unit,*) i, totalh(i), totalh2(i)
      end do
      close(loadfile_unit)
   end if
444 format(a,i4.4,'.dat')
   return
end subroutine pair_init
!-----------------------------------------------------------------
subroutine log_unit()
!-----------------------------------------------------------------
!  Open the run log LEC.log (one file per run)
!  and record the resolved input parameters and the OpenMP thread count.
!  Only rank 0 writes it; the other ranks send their log_file_unit writes
!  to /dev/null, so the many write(log_file_unit,...) calls need no rank
!  guard. Rank-dependent values are logged by rank 0 as rules.
   use sim_common
   use mpi_common
   use out_common
   implicit none

   if (myrank == 0) then
      open(log_file_unit, file=trim(adjustl(data_file)) // 'LEC.log', &
         form='formatted', status='replace')
   else
      open(log_file_unit, file='/dev/null', form='formatted')
   end if

   call echo_parameters
   write(log_file_unit,*) "MPI ranks=", nprocs, " nodes=", num_nodes
   write(log_file_unit,*) "Check OpenMP"
   write(log_file_unit,*) "total number of threads=", threads

end subroutine log_unit
!-----------------------------------------------------------------
function locate_table(fname) result(location)
!-----------------------------------------------------------------
!  A QED table, in priority order:
!    1. $LEC_TABLE_DIR/<fname>   (environment variable)
!    2. <data_dir>/TABLE/<fname> (run directory)
!    3. ./TABLE/<fname>          (current working directory)
!  Aborts with a clear message if none exists.
   use sim_common, only: exists
   use mpi_common
   use out_common
   use mpi
   implicit none
   character(len=*), intent(in) :: fname
   character(len=512) :: location, table_dir

   call get_environment_variable('LEC_TABLE_DIR', table_dir)
   exists = .false.
   if(len_trim(table_dir).gt.0) then
      location = trim(table_dir)//'/'//trim(fname)
      inquire(file=trim(location),exist=exists)
   end if
   if(.not.exists) then
      location = trim(adjustl(data_dir))//'/TABLE/'//trim(fname)
      inquire(file=trim(location),exist=exists)
   end if
   if(.not.exists) then
      call getcwd(cwd)
      location = trim(cwd)//'/TABLE/'//trim(fname)
      inquire(file=trim(location),exist=exists)
   end if
   if(.not.exists) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Unable to find the QED table ', trim(fname)
         write(*,*) 'Tried: $LEC_TABLE_DIR, '&
         &// trim(adjustl(data_dir)) // '/TABLE/, ./TABLE/'
         write(*,*) 'Set LEC_TABLE_DIR or run from the LEC root.'
      end if
      call mpi_abort(mpi_comm_world,1,ierr)
   end if
end function locate_table
end module setup_common
