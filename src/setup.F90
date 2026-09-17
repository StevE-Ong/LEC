MODULE setup_common
   USE io_common
   USE constants_common
   IMPLICIT NONE
CONTAINS
!----------------------
SUBROUTINE setprm
!----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   CHARACTER(LEN=9) :: qed_file = 'vac11.dat'
   CHARACTER(LEN=512) :: table_location
   CHARACTER(LEN=512) :: table_dir

   VL = 3.d0*1.0d8              ! light speed           [m/s]
   EL = 2.74d0*1.0d3*dsqrt(SL)  ! peak electric field   [V/m]
   BL = 9.28d0*1.0d-2*dsqrt(SL) ! peak magnetic field   [Gauss]
   Rm = 1.7d0*1.0d1/BL          ! typical Larmor radius [m]
   Rd1 = Rm/div                 ! grid size             [m]
   Rd2 = pw/div2
   Rd = MIN(Rd1,Rd2)
   Rx = Rm                      ! unit scale            [m]
   Rt = 0.5d0*Rd/VL             ! time step             [s]
   Rt2 = Rt*div                 ! unit time             [s]
   dx = DBLE(1.d0/div)*Rd/Rd1   ! normalized grid size
   dt = 0.5d0*dx                ! normalized time step
   Em = Ev/(0.511d6*rmass)      ! nomalized beam energy
   Vx = dsqrt((Em + 1.d0)**2 - 1.d0)! normalized 4 - velocity (+x)
   Wx = Vx/(Em + 1.d0)          ! normalized 3 - velocity (+x)
   Vy = 0.d0                    ! normalized 4 - velocity (+y)
   Vz = 0.d0                    ! normalized 4 - velocity (+z)
   ppt = pp/VL
   ww = pw/Rd*dx                ! normalized wavelength
   wk = pi2/ww                  ! normalized wave number
   wp = pp/Rd*dx                ! normalized pulse length
   ws = sp/Rd*dx                ! normalized waist radius
   wpi = 1.d0/wp
   wsi = 1.d0/ws
   pin = bin/(0.511d6*rmass)    ! normalized bin size
   rin = Em/emitgrid            ! reference bin size
   wb = alpha/Rd*dx             ! normalized transverse beam size
   PQM = -1.d0/rmass

   IF(loadpar.NE.0) use_load_particle = .TRUE.
   IF(loadseed.NE.0) use_load_seed = .TRUE.
   IF(qedseed.NE.0) use_qed_seed = .TRUE.
   IF(background.NE.0) use_background_field = .TRUE.
   IF(photons.NE.0) produce_photon = .TRUE.

   WRITE(output_unit,*) " "
   WRITE(output_unit,*) "Parameters for pulse laser"
   WRITE(output_unit,*) " "
   IF(ipl.EQ.0) THEN
      WRITE(output_unit,*) "Laser polarization: linear"
      polar = 0.d0
   ELSE
      WRITE(output_unit,*) "Laser polarization: circular"
      polar = 1.d0
   END IF
   WRITE(output_unit,*) " "
   IF(shape.EQ.0) WRITE(output_unit,*) "0th order Gaussian beam"
   IF(shape.EQ.1) WRITE(output_unit,*) "5th order Paraxial approximation"
   WRITE(output_unit,*) " "
   WRITE(output_unit,*) "Laser Intensity           [W/cm2]", SL
   WRITE(output_unit,*) "Peak electric field         [V/m]", EL
   WRITE(output_unit,*) "Peak magnetic field       [Gauss]", BL
   WRITE(output_unit,*) "Larmor radius for light speed [m]", Rm
   WRITE(output_unit,*) "laser wavelength              [m]", pw
   WRITE(output_unit,*) "pulse length                  [m]", pp
   WRITE(output_unit,*) "pulse duration                [s]", ppt
   WRITE(output_unit,*) "pulse duration (FWHM)         [s]", ppt*1.1774d0
   WRITE(output_unit,*) "waist radius (1/e2)           [m]", sp

   IF(use_load_particle) THEN
      WRITE(output_unit,*) "Load particles from: load_particle.dat"
      sigmax = 0.d0 ; sigmay = 0.d0 ; sigmaz = 0.d0
      GO TO 5555
   END IF
   WRITE(output_unit,*) " "
   WRITE(output_unit,*) "Parameters for electron beam"
   WRITE(output_unit,*) "initial kinetic energy [eV]", Ev
   WRITE(output_unit,*) "initital momentum    [p/mc]", Vx
   WRITE(output_unit,*) "initital 3 - velocity [v/c]", Wx
   IF(alpha.GT.0) THEN
      WRITE(output_unit,*) "momentum spread x [%]", sigmax*100
      WRITE(output_unit,*) "momentum spread y [%]", sigmay*100
      WRITE(output_unit,*) "momentum spread z [%]", sigmaz*100
   END IF
   WRITE(output_unit,*) "number of shot",shot
5555 CONTINUE
   WRITE(output_unit,*) " "
   WRITE(output_unit,*) "Parameters for computation"
   WRITE(output_unit,*) " "
   WRITE(output_unit,*) "Larmor radius/grid separation      ", div
   WRITE(output_unit,*) "Laser wavelength/grid separation   ", div2
   WRITE(output_unit,*) "grid separation,Rd1,Rd2         [m]", Rd1, Rd2
   WRITE(output_unit,*) "grid separation,Rd=MIN(Rd1,Rd2) [m]", Rd
   WRITE(output_unit,*) "physical time step interval     [s]", Rt
   WRITE(output_unit,*) "physical unit time              [s]", Rt2
   WRITE(output_unit,*) "energy bin size of spectrum    [eV]", bin

   palf = 6.2d-24
   alf  = palf*dt/Rt
   alf2 = alf*137.d0*9.d0/4.d0
   comp = palf*137.d0*VL*3.d0*PI
   WRITE(output_unit,*) "coefficient for radiation [s]", palf
   WRITE(output_unit,*) "Compton wavelength        [m]", comp
   IF(iconR.EQ.0) THEN
      WRITE(output_unit,*) " "
      WRITE(output_unit,*) "Particle pusher: Lorentz"
      WRITE(output_unit,*) " "
   ELSE IF(iconR.EQ.1) THEN
      WRITE(output_unit,*) " "
      WRITE(output_unit,*) "Particle pusher: Sokolov"
      IF(QED.EQ.1) WRITE(output_unit,*) "QED_assisted"
   ELSE IF(iconR.EQ.2) THEN
      WRITE(output_unit,*) " "
      WRITE(output_unit,*) "Particle pusher: reduced Landau Lifshitz"
      IF(QED.EQ.1) WRITE(output_unit,*) "QED_assisted"
   ELSE IF(iconR.EQ.3) THEN
      WRITE(output_unit,*) " "
      WRITE(output_unit,*) "Particle pusher: Lorentz"
      WRITE(output_unit,*) "        USE QED: Stochastic"
   END IF

   IF(QED.EQ.0)  WRITE(output_unit,*) "Classical"
   WRITE(output_unit,*) " "

   WRITE(output_unit,*) "max time step",ksmax
   ksout = 1
   ksoutP = 1
   IF(ksmax.GE.10000) ksout = ksmax/10000
   IF(ksmax.GE.1000000) ksoutP = ksmax/1000000
   Pksout = DBLE(ksoutP)
!     Setup for theoretical cross sections

   EmaxV = 1000.d0
   we0 = (log(EmaxV) - log(0.001d0))/199.0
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

!     Locate the QED table, in priority order:
!       1. $LEC_TABLE_DIR/vac11.dat   (environment variable)
!       2. <data_dir>/TABLE/vac11.dat (run directory)
!       3. ./TABLE/vac11.dat          (current working directory)
   CALL get_environment_variable('LEC_TABLE_DIR', table_dir)
   IF(LEN_TRIM(table_dir).GT.0) THEN
      table_location = TRIM(table_dir)//'/'//TRIM(ADJUSTL(qed_file))
      INQUIRE(file=TRIM(table_location),exist=exists)
   ELSE
      exists = .FALSE.
   END IF
   IF(.NOT.exists) THEN
      table_location = TRIM(ADJUSTL(data_dir))//'/TABLE/'&
      &//TRIM(ADJUSTL(qed_file))
      INQUIRE(file=TRIM(table_location),exist=exists)
   END IF
   IF(.NOT.exists) THEN
      CALL getcwd(cwd)
      table_location = TRIM(cwd)//'/TABLE/'//TRIM(ADJUSTL(qed_file))
      INQUIRE(file=TRIM(table_location),exist=exists)
   END IF

   IF(.NOT.exists) THEN
      IF(myrank.EQ.0) THEN
         WRITE(*,*) '*** ERROR ***'
         WRITE(*,*) 'Unable to find the QED table ', TRIM(qed_file)
         WRITE(*,*) 'Tried: $LEC_TABLE_DIR, '&
         &// TRIM(ADJUSTL(data_dir)) // '/TABLE/, ./TABLE/'
         WRITE(*,*) 'Set LEC_TABLE_DIR or run from the LEC root.'
      END IF
      CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
   END IF

!     The table is big-endian unformatted; convert= keeps this working
!     without a compiler-wide -fconvert flag (gfortran-only).
   OPEN(table_unit,file=table_location,form='unformatted'&
   &,convert='big_endian')
   READ(table_unit) totalR,totalC,totalS,totalT
   READ(table_unit) diffC,diffQ,diffD,diffR
   CLOSE(table_unit)

!     Sanity check: a wrong-endianness read produces absurd magnitudes
   IF((MAXVAL(ABS(totalR)).GT.1.d100)&
   &.OR.(totalR(1).NE.totalR(1))) THEN
      IF(myrank.EQ.0) THEN
         WRITE(*,*) '*** ERROR ***'
         WRITE(*,*) 'QED table read garbage - endianness problem?'
         WRITE(*,*) TRIM(table_location)
      END IF
      CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
   END IF

   IF(QED.EQ.1) THEN
      totalRC = totalR/totalC
   ELSE
      totalRC = 1.d0
   END IF

   IF((myrank.EQ.0).AND.use_load_particle)&
   &WRITE(*,*) "Load particles from: load_particle.dat"

   IF((myrank.EQ.0).AND.(OutRad.EQ.1))&
   &WRITE(*,*) 'Produce radiation'

   IF((myrank.EQ.0).AND.(OutPairs.EQ.1))&
   &WRITE(*,*) 'Produce pairs'

   RETURN
END SUBROUTINE setprm
!-----------------------
SUBROUTINE setbeam
!-----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE omp_lib
   USE out_common
   USE diagnostic_common
   IMPLICIT NONE
   INTEGER :: i,j
   REAL(dp) :: aa,random
!     Generate initial electron conditions for incident beam

   seed = 20200720
   IF(use_load_seed) seed = loadseed
   seed = seed*(1 + myrank)
   CALL rand_init(seed)
   WRITE(output_unit,*) " "
   WRITE(output_unit,*) 'loading seed =', seed
   WRITE(output_unit,*) " "

   IF(alpha.NE.0.d0) THEN
      sampled = 39 ; sampled2 = sampled/2
      sampled3 = (sampled - 1)**2

      ALLOCATE(Re(11,sampled3))
      ALLOCATE(wight0(sampled3))

      WRITE(output_unit,*) "transverse beam size   [m]", alpha
      WRITE(output_unit,*) "electron number per shot  ", enum
      WRITE(output_unit,*) "incident angle    [degree]", inc_ang
      inc_ang = inc_ang/180.d0*pi

      DO j = 1,sampled - 1
         DO i = 1,sampled - 1
            kk = (j - 1)*(sampled - 1) + i
            phaseX  = (DBLE(i - sampled2))/(sampled2 - 1)*0.707d0
            phaseY  = (DBLE(j - sampled2))/(sampled2 - 1)*0.707d0
            Re(1,kk) = wp*xinit
            Re(2,kk) = phaseX*wb
            Re(3,kk) = phaseY*wb
            wight0(kk) = dexp(-phaseX**2 - phaseY**2)

            IF(use_load_particle) CALL manual_load

            Re(4,kk) = Vx*(-1.d0) + sigmax*dcos(2.d0*pi*random())&
            &*Vx*dsqrt(-2.d0*log(random()))
            Re(5,kk) = sigmay*Vx*dcos(2.d0*pi*random())&
            &*dsqrt(-2.d0*log(random()))
            Re(6,kk) = sigmaz*Vx*dsin(2.d0*pi*random())&
            &*dsqrt(-2.d0*log(random()))
         END DO
      END DO

      wight00 = 0.d0
      DO i = 1,sampled3
         wight00 = wight00 + wight0(i)
      END DO
      wight0 = wight0/wight00

      DO i = 1,sampled3
         Xe = Re(1,i)
         Ye = Re(2,i)
         Vx0 = Xe*dcos(inc_ang) - Ye*dsin(inc_ang)
         Vy0 = Xe*dsin(inc_ang) + Ye*dcos(inc_ang)
         Re(1,i) = Vx0
         Re(2,i) = Vy0
      END DO

      DO i = 1,sampled3
         Vx0 = Re(4,i)
         Vy0 = Re(5,i)
         Re(4,i) = Vx0*dcos(inc_ang) - Vy0*dsin(inc_ang)
         Re(5,i) = Vx0*dsin(inc_ang) + Vy0*dcos(inc_ang)
      END DO

      itotal = INT(sampled3/DBLE(nprocs))
      ALLOCATE(Rh(11,itotal))
      ALLOCATE(wight(itotal))
      jj = myrank*itotal
      WRITE(output_unit,*) "myrank                            ", myrank
      WRITE(output_unit,*) "total process number, nprocs      ", nprocs
      WRITE(output_unit,*) "calculated particle number, itotal", itotal
      WRITE(output_unit,*) "calculated particle number from",&
      &jj + 1, "to", jj + itotal
      DO i = 1,itotal
         Rh(1,i) = Re(1,i + jj)
         Rh(2,i) = Re(2,i + jj)
         Rh(3,i) = Re(3,i + jj)
         Rh(4,i) = Re(4,i + jj)
         Rh(5,i) = Re(5,i + jj)
         Rh(6,i) = Re(6,i + jj)
         wight(i)= wight0(i + jj)
      END DO
      Re = Rh
      CALL histogram
      CALL histogram2d
   ELSE
      sampled3 = 0
      enum = 1.d0
      WRITE(output_unit,*) "single electron"
      WRITE(output_unit,*) "electron number per shot = 1  "
      ALLOCATE(Re(11,1),Rh(11,1))
      ALLOCATE(wight0(1),wight(1))
      itotal = 1
      jj = 0
      Xe = wp*xinit
      Ye = 0.d0
      Ze = 0.d0
      inc_ang = inc_ang/180.d0*pi
      Re(1,1)  = Xe*dcos(inc_ang) - Ye*dsin(inc_ang)
      Re(2,1)  = Xe*dsin(inc_ang) + Ye*dcos(inc_ang)
      Re(3,1)  = Ze
      Re(4,1)  = Vx*(-1.d0)*dcos(inc_ang)
      Re(5,1)  = Vx*(-1.d0)*dsin(inc_ang)
      Re(6,1)  = 0.d0
      wight(1) = 1.d0
   END IF

   DO i = 1,7
      Ne7(i) = (itotal/8)*i + 1
      WRITE(output_unit,*) "sampling electron number", i, Ne7(i)
   END DO

   i = INT(sampled3/2) + 1
   j = i/itotal + 1
   WRITE(output_unit,*) "rank number with head-on collision", j - 1
   IF((jj + 1.LE.i).and.(jj + itotal.GE.i)) THEN
      WRITE(output_unit,*) "head-on collision case myrank =", myrank
      WRITE(output_unit,*) "adjust head-on collision case to Ne7(1)"
      Ne7(1) = i - jj
   END IF

   if(OutRad.EQ.1) THEN
      ALLOCATE(phtn(6,ksmax,itotal))
      phtn = 0.d0
   END IF

   IF(myrank.EQ.0) THEN
      WRITE(*,*) "Set beam OK"
      WRITE(*,*) "Total particle", itotal*nprocs
   END IF

   IF(iconR.EQ.3) THEN
      seed = 20201129
      IF(use_qed_seed) seed = qedseed
      seed = seed*(1 + myrank)
      CALL rand_init(seed)
      WRITE(output_unit,*) " "
      WRITE(output_unit,*) 'QED seed =', seed
      WRITE(output_unit,*) " "
   END IF

444 FORMAT(A,I4.4,'.dat')
666 FORMAT(3(E14.4,1X))
   RETURN
END SUBROUTINE setbeam
!---------------------------
SUBROUTINE manual_load
!---------------------------
   USE random_common
   USE sim_common
   USE out_common
   IMPLICIT NONE
   INTEGER :: k,ii
   INTEGER :: ip
   INTEGER,PARAMETER :: np_local = 2339, ngrid = 3000
   REAL(dp) :: gg1,ss,energy,random,energy_max
   REAL(dp),DIMENSION(ngrid + 1) :: W
   REAL(dp),DIMENSION(np_local) :: Ex_axis, dist_fn

   OPEN(loadfile_unit,file=TRIM(data_file)//&
   &'load_particle.dat',status='OLD')

   DO ip = 1,np_local
      READ(loadfile_unit,*) Ex_axis(ip), dist_fn(ip)
      Ex_axis(ip) = Ex_axis(ip)/0.511d6
      dist_fn(ip) = dist_fn(ip)*ngrid/256
   END DO

   CLOSE(loadfile_unit)
   energy_max = MAXVAL(Ex_axis)
   rand = random()

   W = 0.d0
   DO k = 1,ngrid
      ii = IDNINT((k - 0.5d0)*np_local/ngrid + 0.5d0)
      IF(ii.GT.(np_local - 1)) EXIT
      ss = (k - 0.5d0)*np_local/ngrid + 0.5d0 - DBLE(ii)
      TTT = dist_fn(ii) + ss*(dist_fn(ii + 1) - dist_fn(ii))
      W(k + 1) = W(k) + TTT*np_local/ngrid
      gg1 = W(k + 1)
      IF(rand.LT.gg1) THEN
         ENN = k + (rand - W(k))/(W(k + 1) - W(k))
         EXIT
      END IF
   END DO

   energy = ENN*energy_max/DBLE(ngrid)
   p_x = dsqrt((energy + 1.d0)**2 - 1.d0)
   Vx = p_x
   Em = energy_max

   RETURN
END SUBROUTINE manual_load
!-------------------------
SUBROUTINE pair_init
!-------------------------
!   cross section of Bremsstrahlung & pair production (Bethe-Heitler)
   USE random_common
   USE mpi_common
   USE out_common
   IMPLICIT NONE
   INTEGER :: i,j
   REAL(dp) :: pi,pi2
   REAL(dp) :: totalmin,totalmin2,corrct
   REAL(dp) :: kx,k0,dk,kk,k,E0,p0,E,p,eL,ec,ee,ppi,p3i,p3j
   REAL(dp) :: D1,D2,D3,D4,D5,Fd,Fd0,Fd1,v0,v1,cor0,cor1,cor2
   REAL(dp) :: ele,red,totL
   REAL(dp),DIMENSION(LE0,LPx) :: resultH
   REAL(dp),DIMENSION(LE0,LPx) :: resultI
   REAL(dp),DIMENSION(LE0,LPx) :: resultJ
   REAL(dp),DIMENSION(LE0,LPx) :: resultK

   PI  = 4.D0*DATAN(1.D0)
   PI2 = PI*2.D0

   totalmin = log(183.d0/Zcm3)
   totalmin2 = 0.925d0*(Zcom/137.d0)**2 ! for high Z
!     totalmin2 = 1.200d0*(Zcom/137.d0)**2 ! for  low Z
   dp1 = (log(Emax)-log(2.0d0))/BPx
   corrct = 0.6d0/82.d0*Zcom

   DO j = 1,LPx
      kx = dexp(dp1*DBLE(j-1))*2.d0   ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk =(k0 - 2.d0)/DBLE(LE0)       ! minus 2*mc^2
      kk = 1.d0/(k0*k0*k0)
      IF(k0.LE.2.d0) CYCLE
      DO i = 1,LE0
         k = dk*(DBLE(i)-0.5d0) ! ratio of emission positron energy
         E0 = k + 1.d0          ! positron energy
         p0 = sqrt(E0**2-1.d0)  ! positron momentum

         E = k0 - E0
         p = sqrt(E**2-1.d0)

         eL = 2.d0*log((E*E0 + p*p0 + 1.d0)/k0) ! L
         ec = 2.d0*log(E0 + P0)                 ! E+
         ee = 2.d0*log(E + p)                   ! E-

         ppi = 1.d0/(p0*p)
         p3i = 1.d0/(p0**3)
         p3j = 1.d0/(p**3)

         D1 = -4.d0/3.d0 - 2.d0*E*E0*(p**2 + p0**2)*ppi**2
         D2 = ec*E*p3i + ee*E0*p3j - ee*ec*ppi
         D3 = (8.d0/3.d0*E*E0*ppi)
         D4 = (k0**2*(ppi**3))*((E0*E)**2 + (p0*p)**2)
         D5 = (0.5d0*k0*ppi)*((E0*E - p0**2)*ec*p3i&
         &+(E0*E - p**2)*ee*p3j + 2.d0*k0*E0*E*(ppi**2))
         Fd = (p0*p*kk*(D1 + D2 + eL*(D4 - D3 - D5)))*(k0 - 2.d0)

         resultH(i,j) = Fd

!   Relativistic & screening

         eL = (E**2 + E0**2 + (2.d0/3.d0)*E*E0)*totalmin
         ec = E*E0/9.d0
         Fd0 = 4.d0*kk*(eL - ec)*(k0 - 2.d0)

         resultI(i,j) = Fd0

!   Coulomb correction for relativistic case

         eL = (E**2 + E0**2 + (2.d0/3.d0)*E*E0)*totalmin2
         Fd1 = -2.d0*kk*eL*(k0 - 2.d0)

         resultJ(i,j) = Fd1 + Fd0

!   Coulomb correction for non relativistic case

         v0 = p0/dsqrt(1.d0 + p0**2)
         v1 = p/dsqrt(1.d0 + p**2)
         cor0 = corrct/v0
         cor1 = corrct/v1
         cor2 = pi2*pi2*cor0*cor1/(dexp(pi2*cor0) - 1.d0)&
         &/(1.d0 - dexp(-pi2*cor1))
         resultK(i,j) = Fd*cor2
      END DO
   END DO

   resultL = 0.d0
   DO j = 1,LPx
      kx = dexp(dp1*DBLE(j - 1))*2.d0  ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk = (k0 - 2.d0)/DBLE(LE0)       ! minus 2*mc^2
      kk = 1.d0/(k0*k0*k0)

      DO i = 1,LE0
         k = dk*(DBLE(i)-0.5d0)  ! ratio of emission positron energy
         E0 = k + 1.d0           ! positron energy
         p0 = sqrt(E0**2 - 1.d0) ! positron momentum

         E = k0 - E0
         p = sqrt(E**2 - 1.d0)

         eL = MIN(E,E0)
         ee = E*E0/k0
         IF((ee.GT.8.d0).AND.(ee.LT.24.d0)) THEN
            ele =(ee - 8.d0)/16.d0
            red = (1.d0 - ele)*resultH(i,j) + ele*resultJ(i,j)
            resultL(i,j) = red
         ELSE IF(ee.GE.24.d0) THEN
            resultL(i,j) = resultJ(i,j)
         ELSE IF((eL.GT.0.1d0).AND.(eL.LT.0.6d0)) THEN
            ele =( eL - 0.1d0)/0.5d0
            red = (1.d0 - ele)*resultK(i,j) + ele*resultH(i,j)
            resultL(i,j) = red
         ELSE IF(eL.LE.0.1d0) THEN
            resultL(i,j) = resultK(i,j)
         ELSE
            resultL(i,j) = resultH(i,j)
         END IF
      END DO
   END DO

   DO j = 1,LPx
      kx = dexp(dp1*DBLE(j - 1))*2.d0  ! initial photonn energy in x
      k0 = dsqrt(kx**2)
      dk = (k0 - 2.d0)/DBLE(LE0)       ! MINus 2*mc^2
      totL = 0.d0
      DO i = 1,LE0
         IF(k0.GT.2.d0) THEN
            k = dk/(k0 - 2.d0)
            totL = totL + resultL(i,j)*k
         END IF
      END DO
      totalH(j) = totL
   END DO
!
   DO j = 1,LPx
      totL = 0.d0
      DO i = 1,LE0
         totL = totL + resultL(i,j)/DBLE(LE0)
      END DO
      totalH2(j) = totL
   END DO

   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'Bethe-Heitler', jobno
      OPEN (loadfile_unit,file=fo_name2,form='formatted',status='unknown')
!
      DO i = 1,LPx
         WRITE(loadfile_unit,*) i, totalH(i), totalH2(i)
      END DO
      CLOSE(loadfile_unit)
   END IF
444 FORMAT(A,I4.4,'.dat')
   RETURN
END SUBROUTINE pair_init
END MODULE setup_common
