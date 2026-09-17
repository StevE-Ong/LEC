MODULE pairs_common
   USE io_common
   USE constants_common
   USE mpi
   IMPLICIT NONE
CONTAINS
!---------------------
SUBROUTINE pairs
!---------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE setup_common
   USE mpi
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,k,ii,Lall

   IF(OutRad.EQ.0) RETURN

!     setup for theoretical cross sections
   CALL pair_init

   IF(myrank.EQ.0) WRITE(*,*) "Convert Pairs"

   ALLOCATE(qmit3(emitgrid,30))
   ALLOCATE(qmitT3(emitgrid) )
   ALLOCATE(qmitTT(emitgrid) )

   ENEh = 1.d0*Em
   ENEd = ENEh/emitgrid
   Lall = emitgrid/30
   qmit3 = 0.d0
   DO LP = 1,30
      IPTSS = (LP - 1)*Lall + 1
      IPTFF = LP*Lall
      DO i = IPTSS,IPTFF
         ENE0 = (DBLE(i) - 0.5d0)*ENEd
         IF(ENE0.GE.2.d0) THEN
            kk = min(IDNINT(log(ENE0*0.5d0)/dp1 + 1.d0),LPx)
            ff = totalH(kk)
            ENE = (1.d0 - dexp(-3.d-5*ff))*emitT3(i)
!          Integration of total cross section
            ff = totalH2(kk)*1000.d0
!          coefficient
            FF1 = ENE0/1000.d0
            gg = ENE/ff*ENEd/FF1

            DO k = 1,emitgrid
               ENEA = (DBLE(k)-0.5d0)*ENEd
               ii = IDNINT(ENEA/ENE0*1000.d0 + 0.5d0)
               Xe = ENEA/ENE0*1000.d0 + 0.5d0 - DBLE(ii)
               IF(ii.GE.1000) EXIT
               IF(ii.GE.1) THEN
                  TTT = resultL(ii,kk)&
                  &+ Xe*(resultL(ii + 1,kk) - resultL(ii,kk))
                  qmit3(k,LP) = qmit3(k,LP) + TTT*gg
               END IF
            END DO
         END IF
      END DO
   END DO

   DO i = 1,emitgrid
      ff = 0.d0
      DO k = 1,30
         ff = ff + qmit3(i,k)
      END DO
      qmitT3(i)=ff
   END DO

!     End convert to the positron track data using material filter
!     Summation in MPI processes
   CALL mpi_allreduce(qmitT3,qmitTT,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

!     Output positron spectrum data

   const = pin/rin*shot*enum
   IF(myrank.EQ.0) THEN
      WRITE(fo_name2,444) TRIM(data_file)//'pairTT', jobno
      OPEN (pair_unit,file=fo_name2,form='formatted',status='unknown')
      DO i = 1,emitgrid
         ENE0 = (DBLE(i)-0.5d0)*ENEd
         WRITE(pair_unit,*) ENE0*0.511d6, qmitTT(i)*const
      END DO
   END IF

   CLOSE(pair_unit)

   DEALLOCATE(emitT3,qmit3,qmitT3,qmitTT)
444 FORMAT(A,I3.3,'.dat')
   RETURN
END SUBROUTINE pairs
END MODULE pairs_common
