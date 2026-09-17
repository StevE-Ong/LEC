MODULE radiation_common
   USE io_common
   USE constants_common
   USE mpi
   IMPLICIT NONE
CONTAINS
!-------------------------
SUBROUTINE radiation
!-------------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,j,k,L,ii,Lall
   REAL(dp),DIMENSION(:),ALLOCATABLE :: total
   REAL(dp),DIMENSION(:,:),ALLOCATABLE :: diff1,diff2

   IF(myrank.EQ.0) WRITE(*,*) "calculating radiation"

   ALLOCATE(wmit3(icpu),vmit3(icpu))
   ALLOCATE(emit3(emitgrid,icpu))
   ALLOCATE(fmit3(emitgrid,icpu))
   ALLOCATE(emitT3(emitgrid)) ; ALLOCATE(fmitT3(emitgrid))
   ALLOCATE(emitTT(emitgrid)) ; ALLOCATE(fmitTT(emitgrid))
   ALLOCATE(total(emitgrid))
   ALLOCATE(diff1(0:3000 + 1,200))
   ALLOCATE(diff2(0:3000 + 1,200))

   IF(QED.EQ.1) THEN
      total = totalR
      diff1 = diffR
      diff2 = diffQ
   ELSE IF(QED.EQ.0) THEN
      total = totalC
      diff1 = diffD
      diff2 = diffC
   END IF

!     Distribute electron energy reduction onto emission energy spectrum
   CALL system_clock(tcurr0)
!$omp workshare
   ENEh = 1.0d0*Em
   ENEd = ENEh/emitgrid
   Lall = int(ksmax/icpu)
   emit3 = 0.d0 ; fmit3 = 0.d0
   wmit3 = 0.d0 ; vmit3 = 0.d0
!$omp end workshare

!     diffC ; classical differential cross section (x energy)
!     diffQ ;   quantum differential cross section (x energy)
!     diffD ; classical differential cross section
!     diffR ;   quantum differential cross section

!$omp parallel do private(LP,IPTSS,IPTFF,j,L,Xi &
!$omp   ,ENE,Um,hh,kk,ff,FF1,gg,k,ENE0,Xe,TTT,PXS) &
!$omp shared(we0i,phtn,PKsout,total,wight &
!$omp   ,emit3,fmit3,diffR,diffQ,wmit3,vmit3)
   DO LP = 1,icpu             ! parallelization loop
      IPTSS = (LP - 1)*Lall + 1
      IPTFF = LP*Lall
      DO j = IPTSS,IPTFF         ! timestep loop
         DO L = 1,itotal            ! particle loop
            Xi = phtn(1,j,L)        ! quantum PARAMETER
            ENE = phtn(2,j,L)       ! energy
            Um = phtn(4,j,L)*Pksout ! energy defference
            hh = phtn(5,j,L)*Pksout ! energy defference
            IF(XI.GT.0.001d0) THEN
               kk = MIN(IDNINT(log(XI*1000.d0)*we0i + 1.5d0),200)
!          Integration of total cross section
               ff = total(kk)*3000.d0
!          Coefficient
               FF1 = ENE/3000.d0
               gg = Um/ff*ENEd/FF1*wight(L)
               DO k = 1,emitgrid
                  ENE0 = (DBLE(k) - 0.5d0)*ENEd
                  ii = IDNINT(ENE0/ENE*3000.d0 + 0.5d0)
                  Xe = ENE0/ENE*3000.d0 + 0.5d0 - DBLE(ii)
                  IF(ii.GT.2999) EXIT
                  TTT = diff1(ii,kk) + Xe*(diff1(ii + 1,kk) - diff1(ii,kk))
                  PXS = diff2(ii,kk) + Xe*(diff2(ii + 1,kk) - diff2(ii,kk))
                  emit3(k,LP) = emit3(k,LP) + TTT*gg/ENE
                  fmit3(k,LP) = fmit3(k,LP) + PXS*gg
               END DO
            END IF
            wmit3(LP) = wmit3(LP) + Um*wight(L)
            vmit3(LP) = vmit3(LP) + hh*wight(L)
         END DO
      END DO
   END DO
!$omp end parallel do

!$omp parallel do private(i,k,Tm,ff) &
!$omp       shared(emit3,fmit3,emitT3,fmitT3)
   DO i = 1,emitgrid
      Tm = 0.d0
      ff = 0.d0
      DO k = 1,icpu,4
         Tm = Tm + emit3(i,k) + emit3(i,k + 1)&
         &+ emit3(i,k + 2) + emit3(i,k + 3)
         ff = ff + fmit3(i,k) + fmit3(i,k + 1)&
         &+ fmit3(i,k + 2) + fmit3(i,k + 3)
      END DO
      emitT3(i) = Tm
      fmitT3(i) = ff
   END DO
!$omp end parallel do

   wmitT3 = 0.d0
   vmitT3 = 0.d0
!$omp parallel do private(k) shared(wmit3,vmit3) &
!$omp          reduction(+:wmitT3,vmitT3)
   DO k = 1,icpu,4
      wmitT3 = wmitT3 + wmit3(k) + wmit3(k + 1)&
      &+ wmit3(k + 2) + wmit3(k + 3)
      vmitT3 = vmitT3 + vmit3(k) + vmit3(k + 1)&
      &+ vmit3(k + 2) + vmit3(k + 3)
   END DO
!$omp end parallel do

   CALL system_clock(tcurr1)
   tcurr = tcurr + tcurr1 - tcurr0

   IF(kstep.NE.ksmax) RETURN

   CALL system_clock(trdct0)
!     Summation in MPI processes
   vmitT3  = ABS(vmitT3)
   CALL mpi_allreduce(emitT3,emitTT,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   CALL mpi_allreduce(fmitT3,fmitTT,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   CALL mpi_allreduce(wmitT3,wmitTT,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   CALL mpi_allreduce(vmitT3,vmitTT,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   CALL system_clock(trdct1)
   trdct = trdct + trdct1 - trdct0

!     End distribute onto emission energy spectum

   WRITE(output_unit,*) "energy reduction(EM work) [J]",&
   &vmitTT*enum*0.511d6*1.6d-19
   WRITE(output_unit,*) "energy reduction (radiation) [J]",&
   &wmitTT*enum*0.511d6*1.6d-19

!     Output photon spectrum data

   const = pin/rin*shot*enum
   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'phtne',jobno
      OPEN (phtne_unit,file=fo_name2,form='formatted',status='unknown')
      DO i = 1,emitgrid
         ENE0 = (DBLE(i)-0.5d0)*ENEd
         WRITE(phtne_unit,*) ENE0*0.511d6, emitTT(i)*const, fmitTT(i)*const
      END DO
      CLOSE(phtne_unit)
   END IF

   ff = 0.d0
!$omp parallel do private(i) shared(fmit3) reduction(+:ff)
   DO i = 1,emitgrid
      ff = ff + fmitTT(i)*enum
   END DO
!$omp end parallel do

   WRITE(output_unit,*) "total reduction energy [J]", ff*0.511d6*1.6d-19

   DEALLOCATE(wmit3,vmit3)
   DEALLOCATE(emitTT,fmitTT)
   DEALLOCATE(emit3,fmit3,fmitT3)
   DEALLOCATE(total,diff1,diff2)
444 FORMAT(A,I3.3,'.dat')
   RETURN
END SUBROUTINE radiation
!----------------------
SUBROUTINE phemit
!----------------------
   USE random_common
   USE sim_common
   USE mpi
   IMPLICIT NONE
   REAL(dp) :: det1,det2,redcomp,ss,random

   redcomp = comp/(2.d0*PI)
   det1 = 1.d0/(PI*dsqrt(3.d0))
   det2 = 1.d0/(137.d0*redcomp) ! probability coefficient

   ff = totalS(kk)*3000
   ss = totalS(kk)*det1*det2*Rt*VL*1.d0/ENE0

   IF(ss.GE.1.d-3) THEN
      WRITE(*,*) " W*dt > 1 --- Probability of emission > 1"
      WRITE(*,*) " Please reduce time step, "
      WRITE(*,*) " i.e. increase div in input.dat"
      photon = -1
      stop
   END IF

   rand = random()

   IF(rand.LT.ss) THEN
      emmits = .TRUE.
   ELSE
      emmits = .FALSE.
   END IF

   RETURN
END SUBROUTINE phemit
!----------------------
SUBROUTINE qmemit
!----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE mpi
   IMPLICIT NONE
   INTEGER :: k,ii
   REAL(dp) :: gg1,ss,random
   REAL(dp),DIMENSION(6001) :: W

   rand = random()

   ENEd = 0.5d0

   DO k = 1,6000
      ii = IDNINT((k - 0.5d0)*ENEd + 0.5d0)
      ss = (k - 0.5d0)*ENEd + 0.5d0 - DBLE(ii)
      IF(ii.GT.2999) exit
      TTT = diffR(ii,kk)&
      &+ ss*(diffR(ii + 1,kk) - diffR(ii,kk))
      W(k + 1) = W(k) + TTT*ENEd/ff
      gg1 = W(k + 1)

      IF(gg1.GE.rand) THEN
         ENN = k + (rand - W(k))/(W(k + 1) - W(k))
         EXIT
      END IF
   END DO

   RETURN
END SUBROUTINE qmemit
!------------------------
SUBROUTINE qedemmit
!------------------------
   USE sim_common
   USE mpi_common
   USE R_common
   USE P_common
   USE omp_lib
   USE laser_common
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,itotal0
   LOGICAL :: move_photons
   IF(.NOT.ASSOCIATED(species_list)) THEN
      ALLOCATE(species_list(1))
      species_list(1)%name = photon_species
      species_list(1)%mass = -1.d0
      species_list(1)%charge = 0.d0
      species_list(1)%weight = 1.d0
      species_list(1)%count = -1
      NULLIFY(species_list(1)%next)
      NULLIFY(species_list(1)%prev)
      species_list(1)%attached_list%count = 0
      species_list(1)%attached_list%id_update = 0
      NULLIFY(species_list(1)%attached_list%head)
      NULLIFY(species_list(1)%attached_list%tail)
      NULLIFY(species_list(1)%attached_list%next)
      NULLIFY(species_list(1)%attached_list%prev)
   END IF

   move_photons = .TRUE.

   IF(QED.EQ.0) THEN
      WRITE(*,*) "QED must be turned on"
      WRITE(*,*) "set QED = 1 in input.dat"
      STOP
   END IF

   itotal0 = INT(itotal/icpu + 1)

!$omp do
   DO LP = 1,icpu
      IPTSS = itotal0*(LP - 1) + 1
      IPTFF = MIN(itotal0*LP,itotal)
      DO i = IPTSS,IPTFF      ! particle loop
         DT1 = PQM*DT*0.5d0
         Xe = Re(1,i)
         Ye = Re(2,i)
         Ze = Re(3,i)
         Vx0 = Re(4,i)
         Vy0 = Re(5,i)
         Vz0 = Re(6,i)
         ENE00 = dsqrt(1.d0 + Vx0**2 + Vy0**2 + Vz0**2)

         IF(shape.EQ.0)THEN
            CALL gaussian
         ELSE
            CALL parax
         END IF

         VX = VX0 + AVEX*DT1
         VY = VY0 + AVEY*DT1
         VZ = VZ0 + AVEZ*DT1
         gg = DT1/SQRT(1.0 + VX*VX + VY*VY + VZ*VZ)

         BXT = AVBX*gg
         BYT = AVBY*gg
         BZT = AVBZ*gg

         PXS = VX +(VY*BZT - VZ*BYT)
         PYS = VY +(VZ*BXT - VX*BZT)
         PZS = VZ +(VX*BYT - VY*BXT)

         ff = 2.0/(1.0+(BXT*BXT + BYT*BYT + BZT*BZT))
         VX = VX + AVEX*DT1 + ff*(PYS*BZT - PZS*BYT)
         VY = VY + AVEY*DT1 + ff*(PZS*BXT - PXS*BZT)
         VZ = VZ + AVEZ*DT1 + ff*(PXS*BYT - PYS*BXT)

         ENE0 = dsqrt(1.d0 + VX*VX  + VY*VY + VZ*VZ)
         GAMMI = 1.d0/ENE0
         Wx0 = Vx*GAMMI
         Wy0 = Vy*GAMMI
         Wz0 = Vz*GAMMI

         DTI = 1.0d0/DT
         BXT = (Vx - Vx0)*DTI ! fVx
         BYT = (Vy - Vy0)*DTI ! fVy
         BZT = (Vz - Vz0)*DTI ! fVz

         Vx0 = Vx
         Vy0 = Vy
         Vz0 = Vz

         ff = BXT*BXT + BYT*BYT + BZT*BZT
         gg = BXT*Wx0 + BYT*Wy0 + BZT*Wz0

         XI = Alf2*ENE0*sqrt(abs(ff - gg**2))*0.66667d0
         IF(XI.GT.0.001d0) THEN
            kk = MIN(IDNINT(log(XI*1000.d0)*we0i + 1.5d0),200)
            ENEh = Alf*totalRC(kk)
!   Calculates whether emission should occur or not
            CALL phemit
            IF(emmits) THEN
               CALL qmemit
               ENN = ENN/6000.d0
!   Update electron momentum due to recoil
               uu = dsqrt(Vx0*Vx0 + Vy0*Vy0 + Vz0*Vz0)
               recoil = (uu - ENN*ENE0)/uu
               Vx = Vx0*(1 - ENN) !recoil
               Vy = Vy0*(1 - ENN) !recoil
               Vz = Vz0*(1 - ENN) !recoil
            ELSE
               ENEh = Alf
               Vx = Vx0
               Vy = Vy0
               Vz = Vz0
            END IF
         ELSE
            ENEh = Alf
            Vx = Vx0
            Vy = Vy0
            Vz = Vz0
         END IF

         IF(produce_photon) CALL create_photon(wight(i))
         IF(move_photons) CALL push_photons

         ENE = SQRT(1.d0 + VX*VX + VY*VY + VZ*VZ)
         GAMMI = 1.d0/ENE
         TTT = AVEX*(Vx*GAMMI)*dt&
         &+ AVEY*(Vy*GAMMI)*dt&
         &+ AVEZ*(Vz*GAMMI)*dt
         Re(1,i) = Xe + Vx*GAMMI*dt
         Re(2,i) = Ye + Vy*GAMMI*dt
         Re(3,i) = Ze + Vz*GAMMI*dt
         Re(4,i) = Vx
         Re(5,i) = Vy
         Re(6,i) = Vz
         Re(7,i) = TTT
         Re(8,i) = (ENE00 - ENE) - TTT
         Re(9,i) = ENN*ENE0 !ENE0 - ENE
         Re(10,i) = Xi
         Re(11,i) = ENE
      END DO
   END DO
!$omp end do
   RETURN
END SUBROUTINE qedemmit
!----------------------
SUBROUTINE angdis
!----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,j,k,L,ii,Lall
   INTEGER,PARAMETER :: ang = 1024
   REAL(dp) :: thetay,thetaz,ang2
   REAL(dp),DIMENSION(:,:),ALLOCATABLE :: emitT2,emitTT2
   REAL(dp),DIMENSION(:,:,:),ALLOCATABLE :: emit2

   ang2 = DBLE(ang/2)
   ALLOCATE(emit2(ang,ang,icpu))
   ALLOCATE(emitT2(ang,ang))
   ALLOCATE(emitTT2(ang,ang))

   IF(myrank.EQ.0) WRITE(*,*) "Calculating angular distribution..."

!$omp workshare
   Lall = int(ksmax/icpu)
   emit2 = 0.d0
!$omp end workshare

!$omp parallel do private(LP,IPTSS,IPTFF,j,L,Xi &
!$omp   ,Um,TmY,TmZ,ii,jj) &
!$omp shared(phtn,PKsout,wight,emit2)
   DO LP = 1,icpu
      IPTSS = (LP - 1)*Lall + 1
      IPTFF = LP*Lall
      DO j = IPTSS,IPTFF
         DO L = 1,itotal
            Xi = phtn(1,j,L)        ! quantum PARAMETER
            TmY = phtn(3,j,L)
            TmZ = phtn(6,j,L)
            Um = phtn(4,j,L)*Pksout ! energy defference
            IF(XI.GT.0.001) THEN
               ii = MIN(IDNINT(TmZ/(pi)*ang2 + 0.5d0 + ang2),ang)
               jj = MIN(IDNINT(TmY/(pi)*ang2 + 0.5d0 + ang2),ang)
               emit2(ii,jj,LP) = emit2(ii,jj,LP) + Um*wight(L)
            END IF
         END DO
      END DO
   END DO
!$omp end parallel do

!$omp parallel do private(j,i,Tm,k) shared(emit2,emitT2)
   DO j = 1,ang
      DO i = 1,ang
         Tm = 0.d0
         DO k = 1,icpu,4
            Tm = Tm + emit2(i,j,k ) + emit2(i,j,k + 1)&
            &+ emit2(i,j,k + 2) + emit2(i,j,k + 3)
         END DO
         emitT2(i,j) = Tm
      END DO
   END DO
!$omp end parallel do

!     Summation in MPI processes

   IF(kstep.NE.ksmax) RETURN

   CALL mpi_allreduce(emitT2,emitTT2,ang*ang,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

!     End distribute onto emission energy spectum

!     Output photon spectrum data
   const = pin/rin*shot*enum

   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'phtnTe', jobno
      OPEN (angdist_unit,file=fo_name2,form='formatted',status='unknown')
      DO j = 1,ang
         DO i = 1,ang
            thetaz=(i - 0.5 - INT(ang2))/INT(ang2)*(pi)
            thetay=(j - 0.5 - INT(ang2))/INT(ang2)*(pi)
            WRITE(angdist_unit,666) thetaz, thetay, emitTT2(i,j)
         END DO
      END DO
      CLOSE(angdist_unit)
   END IF

   DEALLOCATE(emit2,emitT2,emitTT2)

444 FORMAT(A,I3.3,'.dat')
666 FORMAT(3(E14.4,1X))
   RETURN
END SUBROUTINE angdis
END MODULE radiation_common
