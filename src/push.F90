MODULE pusher_common
   USE constants_common
   IMPLICIT NONE
CONTAINS
!-----------------------
SUBROUTINE lorentz
!-----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE omp_lib
   USE laser_common
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,itotal0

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

         PXS = VX + (VY*BZT - VZ*BYT)
         PYS = VY + (VZ*BXT - VX*BZT)
         PZS = VZ + (VX*BYT - VY*BXT)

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
         PXS = (BXT - Wx0*gg)*Alf
         PYS = (BYT - Wy0*gg)*Alf
         PZS = (BZT - Wz0*gg)*Alf
         RRR = ENE0**2*(BXT*PXS + BYT*PYS + BZT*PZS)*dt
         TTT = AVEX*(Vx*GAMMI)*dt&
         &+ AVEY*(Vy*GAMMI)*dt&
         &+ AVEZ*(Vz*GAMMI)*dt
         Re(1,i) = Xe + Wx0*dt
         Re(2,i) = Ye + Wy0*dt
         Re(3,i) = Ze + Wz0*dt
         Re(4,i) = Vx
         Re(5,i) = Vy
         Re(6,i) = Vz
         Re(7,i) = TTT
         Re(8,i) = (ENE00 - ENE) - TTT
         Re(9,i) = RRR
         Re(10,i) = Xi
         Re(11,i) = ENE0
      END DO
   END DO     ! END particle loop
!$omp end do
   RETURN
END SUBROUTINE lorentz
!-----------------------
SUBROUTINE Sokolov
!-----------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE omp_lib
   USE laser_common
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,itotal0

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

         IF(shape.EQ.0) THEN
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

         PXS = VX + (VY*BZT - VZ*BYT)
         PYS = VY + (VZ*BXT - VX*BZT)
         PZS = VZ + (VX*BYT - VY*BXT)

         ff  = 2.0/(1.0 + (BXT*BXT + BYT*BYT + BZT*BZT))
         VX  = VX + AVEX*DT1 + ff*(PYS*BZT - PZS*BYT)
         VY  = VY + AVEY*DT1 + ff*(PZS*BXT - PXS*BZT)
         VZ  = VZ + AVEZ*DT1 + ff*(PXS*BYT - PYS*BXT)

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
!
         ff = BXT*BXT + BYT*BYT + BZT*BZT
         gg = BXT*Wx0 + BYT*Wy0 + BZT*Wz0

         XI = Alf2*ENE0*sqrt(abs(ff - gg**2))*0.66667d0
         IF(XI.GT.0.001d0) THEN
            kk = MIN(IDNINT(log(XI*1000.d0)*we0i + 1.5d0),200)
            ENEh = Alf*totalRC(kk)
         ELSE
            ENEh = Alf
         END IF

         GAMMI = ENEh/(1.0 + ENEh*gg)
         PXS = (BXT - Wx0*gg)*GAMMI
         PYS = (BYT - Wy0*gg)*GAMMI
         PZS = (BZT - Wz0*gg)*GAMMI

         GAMMI = (BXT*PXS + BYT*PYS + BZT*PZS)*(ENE0**2)
         Vx = Vx0 - ((PYS*AVBZ - PZS*AVBY) + Wx0*GAMMI)*dt
         Vy = Vy0 - ((PZS*AVBX - PXS*AVBZ) + Wy0*GAMMI)*dt
         Vz = Vz0 - ((PXS*AVBY - PYS*AVBX) + Wz0*GAMMI)*dt

         ENE = SQRT(1.d0 + VX*VX + VY*VY + VZ*VZ)
         GAMMI = 1.d0/ENE
         TTT = AVEX*(Vx*GAMMI + PXS)*dt&
         &+ AVEY*(Vy*GAMMI + PYS)*dt&
         &+ AVEZ*(Vz*GAMMI + PZS)*dt
         RRR = ENE0**2*(BXT*PXS + BYT*PYS + BZT*PZS)*dt
         Re(1,i) = Xe + Vx*GAMMI*dt + PXS*dt
         Re(2,i) = Ye + Vy*GAMMI*dt + PYS*dt
         Re(3,i) = Ze + Vz*GAMMI*dt + PZS*dt
         Re(4,i) = Vx
         Re(5,i) = Vy
         Re(6,i) = Vz
         Re(7,i) = TTT
         Re(8,i) = (ENE00 - ENE) - TTT
         Re(9,i) = RRR
         Re(10,i) = Xi
         Re(11,i) = ENE
      END DO
   END DO
!$omp end do
   RETURN
END SUBROUTINE Sokolov
!-------------------------------
SUBROUTINE Landau_Lifshitz
!-------------------------------
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE omp_lib
   USE laser_common
   IMPLICIT NONE
   INTEGER :: LP,IPTSS,IPTFF,i,itotal0
   REAL(dp) :: BXK,BYK,BZK
   REAL(dp) :: LLT2X,LLT2Y,LLT2Z,LL3TX,LL3TY,LL3TZ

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

         ff  = 2.0/(1.0+(BXT*BXT + BYT*BYT + BZT*BZT))
         VX  = VX + AVEX*DT1 + ff*(PYS*BZT - PZS*BYT)
         VY  = VY + AVEY*DT1 + ff*(PZS*BXT - PXS*BZT)
         VZ  = VZ + AVEZ*DT1 + ff*(PXS*BYT - PYS*BXT)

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
         ELSE
            ENEh = Alf
         END IF

         GAMMI = ENEh
         PXS   = (BXT - Wx0*gg)*GAMMI
         PYS   = (BYT - Wy0*gg)*GAMMI
         PZS   = (BZT - Wz0*gg)*GAMMI

         BXK = BYT*AVBZ - BZT*AVBY
         BYK = - (BXT*AVBZ - BZT*AVBX)
         BZK = BXT*AVBY - BYT*AVBX

         LLT2X = ENEh*(BXK + gg*AVEX)
         LLT2Y = ENEh*(BYK + gg*AVEY)
         LLT2Z = ENEh*(BZK + gg*AVEZ)

         GAMMI = (BXT*PXS + BYT*PYS + BZT*PZS)*(ENE0**2)
         LL3TX = Wx0*GAMMI
         LL3TY = Wy0*GAMMI
         LL3TZ = Wz0*GAMMI

         Vx = Vx0 + dt*(LLT2X - LL3TX)
         Vy = Vy0 + dt*(LLT2Y - LL3TY)
         Vz = Vz0 + dt*(LLT2Z - LL3TZ)

         ENE = SQRT(1.d0 + VX*VX + VY*VY + VZ*VZ)
         GAMMI = 1.d0/ENE
         TTT = AVEX*(Vx*GAMMI)*dt&
         &+ AVEY*(Vy*GAMMI)*dt&
         &+ AVEZ*(Vz*GAMMI)*dt
         RRR = ENE0**2*(BXT*PXS + BYT*PYS + BZT*PZS)*dt
         Re(1,i) = Xe + Vx*GAMMI*dt
         Re(2,i) = Ye + Vy*GAMMI*dt
         Re(3,i) = Ze + Vz*GAMMI*dt
         Re(4,i) = Vx
         Re(5,i) = Vy
         Re(6,i) = Vz
         Re(7,i) = TTT
         Re(8,i) = (ENE00 - ENE) - TTT
         Re(9,i) = RRR
         Re(10,i) = Xi
         Re(11,i) = ENE
      END DO
   END DO
!$omp end do
   RETURN
END SUBROUTINE Landau_Lifshitz
END MODULE pusher_common
