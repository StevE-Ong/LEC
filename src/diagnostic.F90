MODULE diagnostic_common
   USE io_common
   USE constants_common
   USE mpi
   IMPLICIT NONE
CONTAINS
!-----------------------
SUBROUTINE outphtn
!-----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: i,j
   REAL(dp) :: TTY,TTZ

   IF(MOD(kstep,ksoutP).EQ.0) THEN
      j = kstep/ksoutP
      IF(j.LE.1000000) THEN
         DO i = 1,itotal
            Vx = Re(4,i)
            Vy = Re(5,i)
            Vz = Re(6,i)
            ff = Re(7,i)
            TTT = Re(9,i)
            Xi = Re(10,i)
            ENE = Re(11,i)
            TTY = dsqrt(Vx**2 + Vy**2)
            TmY = acos(Vx*(-1.d0)/TTY)
            IF(Vy.LT.0.d0) TmY = (-1.d0)*TmY
            TTZ = dsqrt(Vx**2 + Vz**2)
            TmZ = acos(Vx*(-1.d0)/TTZ)
            IF(Vz.LT.0.d0) TmZ=(-1.d0)*TmZ   ! direction angleZ
            phtn(1,j,i) = Xi
            phtn(2,j,i) = ENE
            phtn(3,j,i) = TmY
            phtn(4,j,i) = TTT
            phtn(5,j,i) = ff
            phtn(6,j,i) = TmZ
         END DO
      END IF
   END IF
   RETURN
END SUBROUTINE outphtn
!------------------------
SUBROUTINE outorbit
!------------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE mpi
   IMPLICIT NONE
   INTEGER :: i,k

   IF(MOD(kstep,ksout).EQ.0) THEN
      DO i = 1,7
         k = Ne7(i)
         Vx = Re(4,k)
         Vy = Re(5,k)
         Vz = Re(6,k)
         ENE = dsqrt(1.d0 + Vx**2 + Vy**2 + Vz**2)
         WRITE(orbit_unit_base + i,666) t*Rt2, Re(1,k)*Rx, Re(2,k)*Rx, Re(3,k)*Rx& !t, x, y, z
         &,Re(4,k), Re(5,k), (ENE)*0.511d6, Xi !px, py, K.E, Xi
      END DO
   END IF
666 FORMAT(11(E16.6,1X))
   RETURN
END SUBROUTINE outorbit
!----------------------
SUBROUTINE avgene
!----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,L,itotal0
   INTEGER :: num_p,num_n,num_pp,num_nn
   INTEGER,DIMENSION(icpu) :: num_pos, num_neg
   REAL(dp) :: SIG_neg,SIG_pos&
   &,SIGE_pos,SIGE_neg,sss
   REAL(dp),DIMENSION(icpu) :: SE,SE_pos,SE_neg

   SE = 0.d0
   itotal0 = INT(itotal/icpu + 1)
   DO LP = 1,icpu
      IPTSS = itotal0*(LP - 1) + 1
      IPTFF = MIN(itotal0*LP,itotal)
      DO L = IPTSS,IPTFF
         Vx = Re(4,L)
         Vy = Re(5,L)
         Vz = Re(6,L)
         GAMM = sqrt(1.d0 + Vx*Vx + Vy*Vy + Vz*Vz)
         SE(LP) = SE(LP) + GAMM
      END DO
   END DO

   GAMM = 0.d0
   DO LP = 1,icpu,4
      GAMM = GAMM + SE(LP) + SE(LP + 1)&
      &+ SE(LP + 2) + SE(LP + 3)
   END DO

   EKK = 0.d0

   CALL mpi_allreduce(GAMM,EKK,1,MPI_REAL8,MPI_SUM&
   &,mpi_comm_world ,ierr)

   EKK = EKK/(itotal*nprocs)

   SE_neg = 0.d0 ; SE_pos = 0.d0
   num_pos = 0 ; num_neg = 0
   DO LP = 1, icpu
      IPTSS = itotal0*(LP - 1) + 1
      IPTFF = MIN(itotal0*LP,itotal)
      DO L = IPTSS,IPTFF
         Vx  = Re(4,L)
         Vy  = Re(5,L)
         Vz  = Re(6,L)
         GAMM = dsqrt(1.d0 + Vx*Vx + Vy*Vy + Vz*Vz)
         sss = GAMM - EKK
         IF(sss.LT.0.d0) THEN
            SE_neg(LP) = SE_neg(LP) + abs(sss)
            num_neg(LP) = num_neg(LP) + 1
         ELSE
            SE_pos(LP) = SE_pos(LP) + abs(sss)
            num_pos(LP) = num_pos(LP) + 1
         END IF
      END DO
   END DO

   SIG_pos = 0.d0 ; SIG_neg = 0.d0
   num_p = 0 ; num_n = 0
   DO LP = 1,icpu,4
      SIG_pos = SIG_pos + SE_pos(LP)  + SE_pos(LP + 1)&
      &+ SE_pos(LP + 2) + SE_pos(LP + 3)
      SIG_neg = SIG_neg + SE_neg(LP)  + SE_neg(LP + 1)&
      &+ SE_neg(LP + 2) + SE_neg(LP + 3)
      num_p = num_p + num_pos(LP) + num_pos(LP + 1)&
      &+ num_pos(LP + 2) + num_pos(LP + 3)
      num_n = num_n + num_neg(LP) + num_neg(LP + 1)&
      &+ num_neg(LP + 2) + num_neg(LP + 3)
   END DO

   SIGE_pos = 0.d0 ; SIGE_neg = 0.d0
   num_pp = 0 ; num_nn = 0
   CALL mpi_allreduce(SIG_pos,SIGE_pos,1,MPI_REAL8,MPI_SUM&
   &,mpi_comm_world,ierr)
   CALL mpi_allreduce(SIG_neg,SIGE_neg,1,MPI_REAL8,MPI_SUM&
   &,mpi_comm_world,ierr)
   CALL mpi_allreduce(num_p,num_pp,1,MPI_INTEGER,MPI_SUM&
   &,mpi_comm_world,ierr)
   CALL mpi_allreduce(num_n,num_nn,1,MPI_INTEGER,MPI_SUM&
   &,mpi_comm_world,ierr)

   SIGE_pos = SIGE_pos/num_pp
   SIGE_neg = SIGE_neg/num_nn

   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'AveEne', jobno
      OPEN (avgene_unit,file=fo_name2,form='formatted',status='unknown')
      WRITE(avgene_unit,666) t*Rt2, EKK*0.511d6&
      &, (EKK + SIGE_pos)*0.511d6&
      &, (EKK - SIGE_neg)*0.511d6
   END IF

444 FORMAT(A,I3.3,'.dat')
666 FORMAT(11(E16.6,1X))
   RETURN
END SUBROUTINE avgene
!-------------------------
SUBROUTINE histogram
!-------------------------
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,k,itotal0
   INTEGER :: enegrid
   REAL(dp) :: b4,b5,b6,enediv,aa,sigma,ffsum
   REAL(dp),DIMENSION(:),ALLOCATABLE :: his,his_sum

   enegrid = 256
   ALLOCATE(his(enegrid))
   ALLOCATE(his_sum(enegrid))

   sigma = MAX(sigmax,sigmay,sigmaz)
!$omp workshare
   enediv = 1/Em
   his = 0.d0
   his_sum = 0.d0
!$omp end workshare

   itotal0 = INT(itotal/icpu) + 1
!$omp do
   DO LP = 1,icpu
      IPTSS = itotal0*(LP - 1) + 1
      IPTFF = MIN(itotal0*LP,itotal)
      DO k = IPTSS,IPTFF      ! particle loop
         b4 = Re(4,k) ; b5 = Re(5,k) ; b6 = Re(6,k)
         ENE = dsqrt(1.d0 + b4**2 + b5**2 + b6**2) - 1.d0
         i = MAX(IDNINT(ENE*enediv*enegrid),1)
         i = MIN(enegrid,i)
         his(i) = his(i) + wight(k)
      END DO
   END DO
!$omp end do

   ff = 0.d0
   DO i = 1,enegrid
      ff = ff + his(i)
   END DO

   CALL mpi_allreduce(his,his_sum,enegrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   CALL mpi_allreduce(ff,ffsum,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   const = (bin/0.511d6)/(Em/enegrid)
   IF(myrank.EQ.0) THEN

      WRITE(fo_name2,444) TRIM(data_file)//'dist_fn'&
      &, kstep/100000, jobno
      OPEN (hist_unit,file = fo_name2,form='formatted',status='unknown')
      DO i = 1,enegrid
         WRITE(hist_unit,666) i/(enegrid*enediv)*0.511d6&
         &, his_sum(i)
      END DO
      CLOSE(hist_unit)
   END IF

   IF(kstep.EQ.0) WRITE(output_unit,*) 'Total init. particle', ffsum
   IF(kstep.EQ.ksmax) WRITE(output_unit,*) 'Total final. particle', ffsum
   DEALLOCATE(his,his_sum)

444 FORMAT(A,I4.4,I4.4,'.dat')
666 FORMAT(2(E14.4,1X))
   RETURN
END SUBROUTINE histogram
!--------------------------
SUBROUTINE photon_his
!--------------------------
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,j,k,L,Lall
   REAL(dp) :: b4,b5,b6,enediv,aa,sigma

   ALLOCATE(emit3(emitgrid,icpu))
   ALLOCATE(emitT3(emitgrid))
   ALLOCATE(emitTT(emitgrid))

   CALL system_clock(tcurr0)

!$omp workshare
   Lall = int(ksmax/icpu)
   emit3 = 0.d0
   emitT3 = 0.d0
   ENEh = 1.d0*Em
   ENEd = ENEh/emitgrid
!$omp end workshare

!$omp do
   DO LP = 1,icpu               ! parallelization loop
      IPTSS = (LP - 1)*Lall + 1
      IPTFF = LP*Lall
      DO j = IPTSS,IPTFF             ! timestep loop
         DO L = 1,itotal              ! particle loop
            ENE = phtn(4,j,L)
            i = MAX(IDNINT(ENE/ENEd + 0.5d0),1)
            i = MIN(emitgrid,i)
            emit3(i,LP) = emit3(i,LP) + wight(L)
         END DO
      END DO
   END DO
!$omp end do

   DO i = 1,emitgrid
      ff = 0.d0
      DO k = 1,icpu
         ff = ff + emit3(i,k)
      END DO
      emitT3(i) = ff
   END DO

   CALL system_clock(tcurr1)
   tcurr = tcurr + tcurr1 - tcurr0

   CALL system_clock(trdct0)

   emitTT = 0.d0
   CALL mpi_allreduce(emitT3,emitTT,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   CALL system_clock(trdct1)
   trdct = trdct + trdct1 - trdct0

   const = pin/(ENEd)*enum
   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'dist_ph', jobno
      OPEN (pair_unit,file=fo_name2,form='formatted',status='unknown')
      DO i = 1,emitgrid
         ENE0 = (i - 0.5d0)*ENEd
         WRITE(pair_unit,*) ENE0*0.511d6, emitTT(i)*const
      END DO
      CLOSE(pair_unit)
   END IF
   DEALLOCATE(emit3,emitTT)
444 FORMAT(A,I4.4,'.dat')
   RETURN
END SUBROUTINE photon_his
!---------------------------
SUBROUTINE histogram2d
!---------------------------
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,j,k,itotal0
   INTEGER :: grid1, grid2
   REAL(dp) :: b1,b4,b5,b6,momdiv1,momdiv2,aa
   REAL(dp),DIMENSION(:,:),ALLOCATABLE :: his,his_sum

   grid1 = 64
   grid2 = 64
   ALLOCATE(his(grid1,grid2))
   ALLOCATE(his_sum(grid1,grid2))

   Vx = dsqrt((Em + 1.d0)**2-1.d0)
!$omp workshare
   momdiv1 = 1.d0/(0.15*Vx)
   momdiv2 = momdiv1
   his = 0.d0
!$omp end workshare

   itotal0 = INT(itotal/icpu + 1)
!$omp do
   DO LP = 1,icpu
      IPTSS = itotal0*(LP - 1) + 1
      IPTFF = MIN(itotal0*LP,itotal)
      DO k = IPTSS,IPTFF      ! particle loop
         b4 = Re(4,k) ; b5=Re(5,k) ; b6 = Re(6,k)
         b5 = -1.d0*b4*dsin(inc_ang) + b5*dcos(inc_ang)
         i = MAX(IDNINT(b5*momdiv1*32.d0) + 32,1)
         j = MAX(IDNINT(b6*momdiv2*32.d0) + 32,1)
         i = MIN(grid1,i)
         j = MIN(grid2,j)
         his(i,j) = his(i,j) + wight(k)
      END DO
   END DO
!$omp end do

   his_sum = 0.d0
   CALL mpi_allreduce(his,his_sum,grid1*grid2,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'dist_fn2d'&
      &, kstep/100000, jobno
      OPEN (hist2d_unit,file=fo_name2,form='formatted',status='unknown')

      DO i = 1,grid1
         DO j = 1,grid2
            WRITE(hist2d_unit,666) (i - 32)/(32*momdiv1)&   !py
            &, (j - 32)/(32*momdiv2)&   !pz
            &, his_sum(i,j)
         END DO
      END DO

      CLOSE(hist2d_unit)
   END IF

   DEALLOCATE(his,his_sum)
444 FORMAT(A,I4.4,I4.4,'.dat')
666 FORMAT(3(E14.4,1X))
   RETURN
END SUBROUTINE histogram2d
END MODULE diagnostic_common
