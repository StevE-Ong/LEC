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
   integer :: nhead(2)

   pi = 4.d0*datan(1.d0)
   pi2 = pi*2.d0

   vl = 3.d0*1.0d8              ! light speed           [m/s]
   el = 2.74d0*1.0d3*dsqrt(sl)  ! peak electric field   [V/m]
   bl = 9.28d0*1.0d-2*dsqrt(sl) ! peak magnetic field   [Gauss]
   rm = 1.7d0*1.0d1/bl          ! typical Larmor radius [m]
   rd1 = rm/div                 ! grid size             [m]
   rd2 = pw/div2
   rd = min(rd1,rd2)
   rx = rm                      ! unit scale            [m]
   rt = 0.5d0*rd/vl             ! time step             [s]
   rt2 = rt*div                 ! unit time             [s]
   dx = dble(1.d0/div)*rd/rd1   ! normalized grid size
   dt = 0.5d0*dx                ! normalized time step
   em = ev/(0.511d6*rmass)      ! nomalized beam energy
   vx = dsqrt((em + 1.d0)**2 - 1.d0)! normalized 4 - velocity (+x)
   wx = vx/(em + 1.d0)          ! normalized 3 - velocity (+x)
   vy = 0.d0                    ! normalized 4 - velocity (+y)
   vz = 0.d0                    ! normalized 4 - velocity (+z)
   ppt = pp/vl
   ww = pw/rd*dx                ! normalized wavelength
   wk = pi2/ww                  ! normalized wave number
   wp = pp/rd*dx                ! normalized pulse length
   ws = sp/rd*dx                ! normalized waist radius
   wpi = 1.d0/wp
   wsi = 1.d0/ws
   pin = bin/(0.511d6*rmass)    ! normalized bin size
   rin = em/emitgrid            ! reference bin size
   wb = alpha/rd*dx             ! normalized transverse beam size
   pqm = -1.d0/rmass

   if(loadseed.ne.0) use_load_seed = .true.
   if(qedseed.ne.0) use_qed_seed = .true.
   if(background.ne.0) use_background_field = .true.

   write(log_file_unit,*) " "
   write(log_file_unit,*) "Parameters for pulse laser"
   write(log_file_unit,*) " "
   if(ipl.eq.0) then
      write(log_file_unit,*) "Laser polarization: linear"
      polar = 0.d0
   else
      write(log_file_unit,*) "Laser polarization: circular"
      polar = 1.d0
   end if
   write(log_file_unit,*) " "
   if(shape.eq.0) write(log_file_unit,*) "0th order Gaussian beam"
   if(shape.eq.1) write(log_file_unit,*) "5th order Paraxial approximation"
   write(log_file_unit,*) " "
   write(log_file_unit,*) "Laser Intensity           [W/cm2]", sl
   write(log_file_unit,*) "Peak electric field         [V/m]", el
   write(log_file_unit,*) "Peak magnetic field       [Gauss]", bl
   write(log_file_unit,*) "Larmor radius for light speed [m]", rm
   write(log_file_unit,*) "laser wavelength              [m]", pw
   write(log_file_unit,*) "pulse length                  [m]", pp
   write(log_file_unit,*) "pulse duration                [s]", ppt
   write(log_file_unit,*) "pulse duration (FWHM)         [s]", ppt*1.1774d0
   write(log_file_unit,*) "waist radius (1/e2)           [m]", sp

   if(load_particles) then
      write(log_file_unit,*) "Load particles from: load_particle.dat"
      sigmax = 0.d0 ; sigmay = 0.d0 ; sigmaz = 0.d0
      go to 5555
   end if
   write(log_file_unit,*) " "
   write(log_file_unit,*) "Parameters for electron beam"
   write(log_file_unit,*) "initial kinetic energy [eV]", ev
   write(log_file_unit,*) "initital momentum    [p/mc]", vx
   write(log_file_unit,*) "initital 3 - velocity [v/c]", wx
   if(alpha.gt.0) then
      write(log_file_unit,*) "momentum spread x [%]", sigmax*100
      write(log_file_unit,*) "momentum spread y [%]", sigmay*100
      write(log_file_unit,*) "momentum spread z [%]", sigmaz*100
   end if
   write(log_file_unit,*) "number of shot",shot
5555 continue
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

   ! tau0 = 2 r_e/(3 c) [s] and 1/alpha (CODATA 2018). Until 2026-12-16
   ! these were 6.2d-24 (1.1% low) and 137.
   palf = 6.266425d-24
   alf  = palf*dt/rt
   alf2 = alf*alpha_inv*9.d0/4.d0
   comp = palf*alpha_inv*vl*3.d0*pi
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
   pksout = dble(ksoutp)
!     Setup for theoretical cross sections

   emaxv = 1000.d0
   we0 = (log(emaxv) - log(0.001d0))/199.0
   we0i = 1.d0/we0

!     radiation & pair production in strong-field
!     totalR : quantum   total cross section (x energy) ; fcem
!     totalC : classical total cross section (x energy) ; gcem
!     totalP : pair production total cross section      ; dcpr
!     totalS :       quantum   total cross section      ; dcem
!     totalT :       classical total cross section      ; ecem
!     diffC ; classical differential cross section (x energy)
!     diffQ ;   quantum differential cross section (x energy)
!     diffD ; classical differential cross section
!     diffR ;   quantum differential cross section
!     Grids (as written by ELI-NP/modifiedBessel): diff*(i,k) at
!     xi_i = (i-0.5)/3000 and chi = 1e-3 exp(we0 (k-1)); total*(k) at
!     chi = 1e-3 exp(we0 (k-2)), k = 2..200 (k = 1 unused). chi_index
!     (radiation_common) gives the position on these grids.

   table_location = locate_table('vac11.dat')
!     The table is big-endian unformatted; convert= keeps this working
!     without a compiler-wide -fconvert flag (gfortran-only).
   open(table_unit,file=table_location,form='unformatted'&
   &,convert='big_endian')
   read(table_unit) totalr,totalc,totals,totalt
   read(table_unit) diffc,diffq,diffd,diffr
   close(table_unit)

!     Photon-emission table of the Stochastic pusher (same format rules)
   if(trim(pusher) == 'stochastic') then
      table_location = locate_table('qed_sampling.dat')
      open(table_unit,file=table_location,form='unformatted'&
      &,convert='big_endian')
      read(table_unit) nhead
      nchi_samp = nhead(1)
      nu_samp = nhead(2)
      allocate(w_samp(nchi_samp), s_samp(nu_samp,nchi_samp))
      read(table_unit) w_samp
      read(table_unit) s_samp
      close(table_unit)
      if((nchi_samp.ne.200).or.(w_samp(1).ne.w_samp(1))&
      &.or.(maxval(abs(w_samp)).gt.1.d100)) then
         if(myrank.eq.0) then
            write(*,*) '*** ERROR ***'
            write(*,*) 'qed_sampling.dat read garbage or wrong chi grid'
            write(*,*) trim(table_location)
         end if
         call mpi_abort(mpi_comm_world,1,ierr)
      end if
   end if

!     Sanity check: a wrong-endianness read produces absurd magnitudes
   if((maxval(abs(totalr)).gt.1.d100)&
   &.or.(totalr(1).ne.totalr(1))) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'QED table read garbage - endianness problem?'
         write(*,*) trim(table_location)
      end if
      call mpi_abort(mpi_comm_world,1,ierr)
   end if

   if(enable_qed) then
      totalrc = totalr/totalc
   else
      totalrc = 1.d0
   end if

   if((myrank.eq.0).and.load_particles)&
   &write(*,*) "Load particles from: load_particle.dat"

   if((myrank.eq.0).and.calculate_radiation)&
   &write(*,*) 'Produce radiation'

   if((myrank.eq.0).and.output_pairs)&
   &write(*,*) 'Produce pairs'

   return
end subroutine initialize_simulation
!-----------------------
subroutine initialize_beam()
!-----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use omp_lib
   use out_common
   use diagnostic_common
   implicit none
   integer :: i,j
   real(dp) :: aa,random
!     Generate initial electron conditions for incident beam

   seed = 20200720
   if(use_load_seed) seed = loadseed
   seed = seed*(1 + myrank)
   call rand_init(seed)
   write(log_file_unit,*) " "
   write(log_file_unit,*) 'loading seed =', seed, '(rank r: seed of rank 0 x (1 + r))'
   write(log_file_unit,*) " "

   if(alpha.ne.0.d0) then
      sampled = 39 ; sampled2 = sampled/2
      sampled3 = (sampled - 1)**2

      allocate(re(11,sampled3))
      allocate(wight0(sampled3))

      write(log_file_unit,*) "transverse beam size   [m]", alpha
      write(log_file_unit,*) "electron number per shot  ", enum
      write(log_file_unit,*) "incident angle    [degree]", inc_ang
      inc_ang = inc_ang/180.d0*pi

      do j = 1,sampled - 1
         do i = 1,sampled - 1
            kk = (j - 1)*(sampled - 1) + i
            phasex  = (dble(i - sampled2))/(sampled2 - 1)*0.707d0
            phasey  = (dble(j - sampled2))/(sampled2 - 1)*0.707d0
            re(1,kk) = wp*xinit
            re(2,kk) = phasex*wb
            re(3,kk) = phasey*wb
            wight0(kk) = dexp(-phasex**2 - phasey**2)

            if(load_particles) call manual_load

            re(4,kk) = vx*(-1.d0) + sigmax*dcos(2.d0*pi*random())&
            &*vx*dsqrt(-2.d0*log(random()))
            re(5,kk) = sigmay*vx*dcos(2.d0*pi*random())&
            &*dsqrt(-2.d0*log(random()))
            re(6,kk) = sigmaz*vx*dsin(2.d0*pi*random())&
            &*dsqrt(-2.d0*log(random()))
         end do
      end do

      wight00 = 0.d0
      do i = 1,sampled3
         wight00 = wight00 + wight0(i)
      end do
      wight0 = wight0/wight00

      do i = 1,sampled3
         xe = re(1,i)
         ye = re(2,i)
         vx0 = xe*dcos(inc_ang) - ye*dsin(inc_ang)
         vy0 = xe*dsin(inc_ang) + ye*dcos(inc_ang)
         re(1,i) = vx0
         re(2,i) = vy0
      end do

      do i = 1,sampled3
         vx0 = re(4,i)
         vy0 = re(5,i)
         re(4,i) = vx0*dcos(inc_ang) - vy0*dsin(inc_ang)
         re(5,i) = vx0*dsin(inc_ang) + vy0*dcos(inc_ang)
      end do

      itotal = int(sampled3/dble(nprocs))
      allocate(rh(11,itotal))
      allocate(wight(itotal))
      jj = myrank*itotal
      write(log_file_unit,*) "total process number, nprocs      ", nprocs
      write(log_file_unit,*) "particle number per rank, itotal  ", itotal
      write(log_file_unit,*) "rank r pushes particles r*itotal + 1 to (r + 1)*itotal"
      do i = 1,itotal
         rh(1,i) = re(1,i + jj)
         rh(2,i) = re(2,i + jj)
         rh(3,i) = re(3,i + jj)
         rh(4,i) = re(4,i + jj)
         rh(5,i) = re(5,i + jj)
         rh(6,i) = re(6,i + jj)
         wight(i)= wight0(i + jj)
      end do
      re = rh
   else
      sampled3 = 0
      enum = 1.d0
      write(log_file_unit,*) "single electron"
      write(log_file_unit,*) "electron number per shot = 1  "
      allocate(re(11,1),rh(11,1))
      allocate(wight0(1),wight(1))
      itotal = 1
      jj = 0
      xe = wp*xinit
      ye = 0.d0
      ze = 0.d0
      inc_ang = inc_ang/180.d0*pi
      re(1,1)  = xe*dcos(inc_ang) - ye*dsin(inc_ang)
      re(2,1)  = xe*dsin(inc_ang) + ye*dcos(inc_ang)
      re(3,1)  = ze
      re(4,1)  = vx*(-1.d0)*dcos(inc_ang)
      re(5,1)  = vx*(-1.d0)*dsin(inc_ang)
      re(6,1)  = 0.d0
      wight(1) = 1.d0
   end if

   ! sample_per_proc particles, evenly spaced over this rank's itotal;
   ! written to trajectory<i>/data.<myrank>
   allocate(ne_sample(sample_per_proc))
   do i = 1,sample_per_proc
      ne_sample(i) = (itotal/(sample_per_proc + 1))*i + 1
      write(log_file_unit,*) "sampling electron number", i, ne_sample(i)
   end do

   i = int(sampled3/2) + 1
   j = i/itotal + 1
   write(log_file_unit,*) "rank number with head-on collision", j - 1
   if((jj + 1.le.i).and.(jj + itotal.ge.i)) then
      write(log_file_unit,*) "head-on collision case myrank =", myrank
      write(log_file_unit,*) "adjust head-on collision case to sample 1"
      ne_sample(1) = i - jj
   end if

   ! phtn feeds the spectra of the deterministic pushers (radiation). The
   ! Stochastic pusher writes photons/data.<rank> instead and bins the
   ! photon energies into emitt3 for the Bethe-Heitler pairs.
   if(calculate_radiation .and. trim(pusher) /= 'stochastic') then
      allocate(phtn(6,ksmax,itotal))
      phtn = 0.d0
   end if
   if(trim(pusher) == 'stochastic') then
      allocate(emitt3(emitgrid))
      emitt3 = 0.d0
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

444 format(a,i4.4,'.dat')
666 format(3(e14.4,1x))
   return
end subroutine initialize_beam
!---------------------------
subroutine manual_load
!---------------------------
   use random_common
   use sim_common
   use out_common
   implicit none
   integer :: k,ii
   integer :: ip
   integer,parameter :: np_local = 2339, ngrid = 3000
   real(dp) :: gg1,ss,energy,random,energy_max
   real(dp),dimension(ngrid + 1) :: w
   ! The distribution is the same for every particle, so read the file
   ! once (manual_load is called once per macro-particle).
   real(dp),dimension(np_local),save :: ex_axis, dist_fn
   logical,save :: loaded = .false.

   if(.not.loaded) then
      open(loadfile_unit,file=trim(data_file)//&
      &'load_particle.dat',status='OLD')

      do ip = 1,np_local
         read(loadfile_unit,*) ex_axis(ip), dist_fn(ip)
         ex_axis(ip) = ex_axis(ip)/0.511d6
         dist_fn(ip) = dist_fn(ip)*ngrid/256
      end do

      close(loadfile_unit)
      loaded = .true.
   end if

   energy_max = maxval(ex_axis)
   rand = random()

   w = 0.d0
   do k = 1,ngrid
      ii = idnint((k - 0.5d0)*np_local/ngrid + 0.5d0)
      if(ii.gt.(np_local - 1)) exit
      ss = (k - 0.5d0)*np_local/ngrid + 0.5d0 - dble(ii)
      ttt = dist_fn(ii) + ss*(dist_fn(ii + 1) - dist_fn(ii))
      w(k + 1) = w(k) + ttt*np_local/ngrid
      gg1 = w(k + 1)
      if(rand.lt.gg1) then
         enn = k + (rand - w(k))/(w(k + 1) - w(k))
         exit
      end if
   end do

   energy = enn*energy_max/dble(ngrid)
   p_x = dsqrt((energy + 1.d0)**2 - 1.d0)
   vx = p_x
   em = energy_max

   return
end subroutine manual_load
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

   pi  = 4.d0*datan(1.d0)
   pi2 = pi*2.d0

   totalmin = log(183.d0/zcm3)
   totalmin2 = 0.925d0*(zcom/137.d0)**2 ! for high Z
!     totalmin2 = 1.200d0*(Zcom/137.d0)**2 ! for  low Z
   dp1 = (log(emax)-log(2.0d0))/bpx
   corrct = 0.6d0/82.d0*zcom

   do j = 1,lpx
      kx = dexp(dp1*dble(j-1))*2.d0   ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk =(k0 - 2.d0)/dble(le0)       ! minus 2*mc^2
      kk = 1.d0/(k0*k0*k0)
      if(k0.le.2.d0) cycle
      do i = 1,le0
         k = dk*(dble(i)-0.5d0) ! ratio of emission positron energy
         e0 = k + 1.d0          ! positron energy
         p0 = sqrt(e0**2-1.d0)  ! positron momentum

         e = k0 - e0
         p = sqrt(e**2-1.d0)

         el = 2.d0*log((e*e0 + p*p0 + 1.d0)/k0) ! L
         ec = 2.d0*log(e0 + p0)                 ! E+
         ee = 2.d0*log(e + p)                   ! E-

         ppi = 1.d0/(p0*p)
         p3i = 1.d0/(p0**3)
         p3j = 1.d0/(p**3)

         d1 = -4.d0/3.d0 - 2.d0*e*e0*(p**2 + p0**2)*ppi**2
         d2 = ec*e*p3i + ee*e0*p3j - ee*ec*ppi
         d3 = (8.d0/3.d0*e*e0*ppi)
         d4 = (k0**2*(ppi**3))*((e0*e)**2 + (p0*p)**2)
         d5 = (0.5d0*k0*ppi)*((e0*e - p0**2)*ec*p3i&
         &+(e0*e - p**2)*ee*p3j + 2.d0*k0*e0*e*(ppi**2))
         fd = (p0*p*kk*(d1 + d2 + el*(d4 - d3 - d5)))*(k0 - 2.d0)

         resulth(i,j) = fd

!   Relativistic & screening

         el = (e**2 + e0**2 + (2.d0/3.d0)*e*e0)*totalmin
         ec = e*e0/9.d0
         fd0 = 4.d0*kk*(el - ec)*(k0 - 2.d0)

         resulti(i,j) = fd0

!   Coulomb correction for relativistic case

         el = (e**2 + e0**2 + (2.d0/3.d0)*e*e0)*totalmin2
         fd1 = -2.d0*kk*el*(k0 - 2.d0)

         resultj(i,j) = fd1 + fd0

!   Coulomb correction for non relativistic case

         v0 = p0/dsqrt(1.d0 + p0**2)
         v1 = p/dsqrt(1.d0 + p**2)
         cor0 = corrct/v0
         cor1 = corrct/v1
         cor2 = pi2*pi2*cor0*cor1/(dexp(pi2*cor0) - 1.d0)&
         &/(1.d0 - dexp(-pi2*cor1))
         resultk(i,j) = fd*cor2
      end do
   end do

   resultl = 0.d0
   do j = 1,lpx
      kx = dexp(dp1*dble(j - 1))*2.d0  ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk = (k0 - 2.d0)/dble(le0)       ! minus 2*mc^2
      kk = 1.d0/(k0*k0*k0)

      do i = 1,le0
         k = dk*(dble(i)-0.5d0)  ! ratio of emission positron energy
         e0 = k + 1.d0           ! positron energy
         p0 = sqrt(e0**2 - 1.d0) ! positron momentum

         e = k0 - e0
         p = sqrt(e**2 - 1.d0)

         el = min(e,e0)
         ee = e*e0/k0
         if((ee.gt.8.d0).and.(ee.lt.24.d0)) then
            ele =(ee - 8.d0)/16.d0
            red = (1.d0 - ele)*resulth(i,j) + ele*resultj(i,j)
            resultl(i,j) = red
         else if(ee.ge.24.d0) then
            resultl(i,j) = resultj(i,j)
         else if((el.gt.0.1d0).and.(el.lt.0.6d0)) then
            ele =( el - 0.1d0)/0.5d0
            red = (1.d0 - ele)*resultk(i,j) + ele*resulth(i,j)
            resultl(i,j) = red
         else if(el.le.0.1d0) then
            resultl(i,j) = resultk(i,j)
         else
            resultl(i,j) = resulth(i,j)
         end if
      end do
   end do

   do j = 1,lpx
      kx = dexp(dp1*dble(j - 1))*2.d0  ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk = (k0 - 2.d0)/dble(le0)       ! MINus 2*mc^2
      totl = 0.d0
      do i = 1,le0
         if(k0.gt.2.d0) then
            k = dk/(k0 - 2.d0)
            totl = totl + resultl(i,j)*k
         end if
      end do
      totalh(j) = totl
   end do
!
   do j = 1,lpx
      totl = 0.d0
      do i = 1,le0
         totl = totl + resultl(i,j)/dble(le0)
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
!  Open the run log LEC.log (one file per run, like postPIC's posPIC.log)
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
