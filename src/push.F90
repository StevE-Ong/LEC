MODULE pusher_common
   USE constants_common
   IMPLICIT NONE
CONTAINS
#ifdef GPU
!-----------------------------------------------------------------
SUBROUTINE update_device_parameters
!-----------------------------------------------------------------
!  Push the scalar/table parameters used by the device kernels.
   USE sim_common
   IMPLICIT NONE
!$omp target update to(T,DT,PQM,Alf,Alf2,we0i,totalRC,shape &
!$omp   ,wk,ws,wsi,wpi,wp,polar,background,use_background_field)
END SUBROUTINE update_device_parameters
#endif
!-----------------------
SUBROUTINE lorentz
!-----------------------
   USE sim_common
   USE R_common
   IMPLICIT NONE
   INTEGER :: i
   REAL(dp) :: ene_start
   ene_start = ENE
#ifdef GPU
   CALL update_device_parameters
!$omp target teams distribute parallel do map(tofrom:Re)
#else
!$omp parallel do
#endif
   DO i = 1,itotal      ! particle loop
      CALL lorentz_particle(Re(:,i), ene_start)
   END DO
   ! Globals that later diagnostics read (outorbit writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   Xi = Re(10,itotal)
END SUBROUTINE lorentz
!-----------------------
SUBROUTINE Sokolov
!-----------------------
   USE sim_common
   USE R_common
   IMPLICIT NONE
   INTEGER :: i

#ifdef GPU
   CALL update_device_parameters
!$omp target teams distribute parallel do map(tofrom:Re)
#else
!$omp parallel do
#endif
   DO i = 1,itotal      ! particle loop
      CALL Sokolov_particle(Re(:,i))
   END DO
   ! Globals that later diagnostics read (outorbit writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   Xi = Re(10,itotal)
   ENE = Re(11,itotal)
END SUBROUTINE Sokolov
!-----------------------
SUBROUTINE Landau_Lifshitz
!-----------------------
   USE sim_common
   USE R_common
   IMPLICIT NONE
   INTEGER :: i

#ifdef GPU
   CALL update_device_parameters
!$omp target teams distribute parallel do map(tofrom:Re)
#else
!$omp parallel do
#endif
   DO i = 1,itotal      ! particle loop
      CALL Landau_Lifshitz_particle(Re(:,i))
   END DO
   ! Globals that later diagnostics read (outorbit writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   Xi = Re(10,itotal)
   ENE = Re(11,itotal)
END SUBROUTINE Landau_Lifshitz
!-----------------------------------------------------------------
SUBROUTINE lorentz_particle(re_col, ENE)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   USE sim_common, ONLY: PQM, DT, Alf, Alf2
   USE laser_common, ONLY: laser_field
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),DIMENSION(11),INTENT(INOUT) :: re_col
   REAL(dp),INTENT(IN) :: ENE   ! global ENE at step start (read-only here)
   REAL(dp) :: DT1,Xe,Ye,Ze,Vx0,Vy0,Vz0,ENE00
   REAL(dp) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   REAL(dp) :: VX,VY,VZ,gg,ff,BXT,BYT,BZT,PXS,PYS,PZS
   REAL(dp) :: ENE0,GAMMI,Wx0,Wy0,Wz0,DTI,XI,RRR,TTT

   DT1 = PQM*DT*0.5d0
   Xe = re_col(1)
   Ye = re_col(2)
   Ze = re_col(3)
   Vx0 = re_col(4)
   Vy0 = re_col(5)
   Vz0 = re_col(6)
   ENE00 = dsqrt(1.d0 + Vx0**2 + Vy0**2 + Vz0**2)

   CALL laser_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)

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
   re_col(1) = Xe + Wx0*dt
   re_col(2) = Ye + Wy0*dt
   re_col(3) = Ze + Wz0*dt
   re_col(4) = Vx
   re_col(5) = Vy
   re_col(6) = Vz
   re_col(7) = TTT
   re_col(8) = (ENE00 - ENE) - TTT
   re_col(9) = RRR
   re_col(10) = Xi
   re_col(11) = ENE0
END SUBROUTINE lorentz_particle
!-----------------------------------------------------------------
SUBROUTINE Sokolov_particle(re_col)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   USE sim_common, ONLY: PQM, DT, Alf, Alf2, we0i, totalRC
   USE laser_common, ONLY: laser_field
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),DIMENSION(11),INTENT(INOUT) :: re_col
   REAL(dp) :: ENE
   REAL(dp) :: DT1,Xe,Ye,Ze,Vx0,Vy0,Vz0,ENE00
   REAL(dp) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   REAL(dp) :: VX,VY,VZ,gg,ff,BXT,BYT,BZT,PXS,PYS,PZS
   REAL(dp) :: ENE0,GAMMI,Wx0,Wy0,Wz0,DTI,XI,RRR,TTT
   INTEGER :: kk
   REAL(dp) :: ENEh
   DT1 = PQM*DT*0.5d0
   Xe = re_col(1)
   Ye = re_col(2)
   Ze = re_col(3)
   Vx0 = re_col(4)
   Vy0 = re_col(5)
   Vz0 = re_col(6)
   ENE00 = dsqrt(1.d0 + Vx0**2 + Vy0**2 + Vz0**2)

   CALL laser_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)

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
   re_col(1) = Xe + Vx*GAMMI*dt + PXS*dt
   re_col(2) = Ye + Vy*GAMMI*dt + PYS*dt
   re_col(3) = Ze + Vz*GAMMI*dt + PZS*dt
   re_col(4) = Vx
   re_col(5) = Vy
   re_col(6) = Vz
   re_col(7) = TTT
   re_col(8) = (ENE00 - ENE) - TTT
   re_col(9) = RRR
   re_col(10) = Xi
   re_col(11) = ENE
END SUBROUTINE Sokolov_particle
!-----------------------------------------------------------------
SUBROUTINE Landau_Lifshitz_particle(re_col)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   USE sim_common, ONLY: PQM, DT, Alf, Alf2, we0i, totalRC
   USE laser_common, ONLY: laser_field
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),DIMENSION(11),INTENT(INOUT) :: re_col
   REAL(dp) :: ENE
   REAL(dp) :: DT1,Xe,Ye,Ze,Vx0,Vy0,Vz0,ENE00
   REAL(dp) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   REAL(dp) :: VX,VY,VZ,gg,ff,BXT,BYT,BZT,PXS,PYS,PZS
   REAL(dp) :: ENE0,GAMMI,Wx0,Wy0,Wz0,DTI,XI,RRR,TTT
   INTEGER :: kk
   REAL(dp) :: ENEh
   REAL(dp) :: BXK,BYK,BZK
   REAL(dp) :: LLT2X,LLT2Y,LLT2Z,LL3TX,LL3TY,LL3TZ
   DT1 = PQM*DT*0.5d0
   Xe = re_col(1)
   Ye = re_col(2)
   Ze = re_col(3)
   Vx0 = re_col(4)
   Vy0 = re_col(5)
   Vz0 = re_col(6)
   ENE00 = dsqrt(1.d0 + Vx0**2 + Vy0**2 + Vz0**2)

   CALL laser_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)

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
   re_col(1) = Xe + Vx*GAMMI*dt
   re_col(2) = Ye + Vy*GAMMI*dt
   re_col(3) = Ze + Vz*GAMMI*dt
   re_col(4) = Vx
   re_col(5) = Vy
   re_col(6) = Vz
   re_col(7) = TTT
   re_col(8) = (ENE00 - ENE) - TTT
   re_col(9) = RRR
   re_col(10) = Xi
   re_col(11) = ENE
END SUBROUTINE Landau_Lifshitz_particle
END MODULE pusher_common
