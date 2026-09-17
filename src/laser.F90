MODULE laser_common
   USE constants_common
   IMPLICIT NONE
CONTAINS
!-----------------------------------------------------------------
SUBROUTINE laser_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
!-----------------------------------------------------------------
!  Laser E and B at (Xe,Ye,Ze) and time T, selected by pulse_shape.
   USE sim_common, ONLY: shape
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),INTENT(IN)  :: Xe,Ye,Ze
   REAL(dp),INTENT(OUT) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   IF(shape.EQ.0) THEN
      CALL gaussian_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
   ELSE
      CALL parax_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
   END IF
END SUBROUTINE laser_field
!-----------------------------------------------------------------
SUBROUTINE parax_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
!-----------------------------------------------------------------
!  5th-order beyond-paraxial fields.
   USE sim_common, ONLY: T, wk, ws, wsi, wpi, wp, background, use_background_field
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),INTENT(IN)  :: Xe,Ye,Ze
   REAL(dp),INTENT(OUT) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   REAL(dp) :: xr,eps,r,xxi,nu,zeta,eta,rho,w,g,eta0
   REAL(dp) :: PsiP,PsiG,PsiR,Psi0,Psi
   REAL(dp) :: S0,S2,S3,S4,S5,S6,C1,C2,C3,C4,C5,C6,C7,C8
   REAL(dp) :: TermE1,TermE2,TermE3,TermE4,TermE5
   REAL(dp) :: TermB1,TermB2,TermB3,TermB4
   REAL(dp) :: E1temp,E2temp,E3temp,B1temp,B2temp,B3temp
   REAL(dp) :: BXT,Wx0
!
   xr = wk*ws*ws/2.d0
   eps = ws/xr
!
   r = dsqrt(Ye**2 + Ze**2)
   xxi = Ye*wsi
   nu = Ze*wsi
   zeta = Xe/xr
!
   rho = r/ws
!
   eta0 = 0.d0

   Wx0 = (T - Xe)
!
   w = ws*sqrt(1.d0 + Xe*Xe/(xr*xr))
!
   g = 1.d0/cosh(Wx0*wpi)
!
   PsiP = (T - Xe)*Wk;
   PsiG = atan(zeta);
   PsiR = 0.5d0*wk*Xe*r*r/(Xe*Xe + xr*xr)
   Psi0 = 0.0d0;
   Psi = Psi0 + PsiP - PsiR + PsiG;
!
   BXT = ws/w*g*exp(-r*r/(w*w))
!
   S0 = sin(Psi)
   S2 = (ws/w)**2.d0*sin(Psi + 2.d0*PsiG)
   S3 = (ws/w)**3.d0*sin(Psi + 3.d0*PsiG)
   S4 = (ws/w)**4.d0*sin(Psi + 4.d0*PsiG)
   S5 = (ws/w)**5.d0*sin(Psi + 5.d0*PsiG)
   S6 = (ws/w)**6.d0*sin(Psi + 6.d0*PsiG)
!
   C1 = (ws/w)*cos(Psi + PsiG)
   C2 = (ws/w)**2.d0*cos(Psi + 2.d0*PsiG)
   C3 = (ws/w)**3.d0*cos(Psi + 3.d0*PsiG)
   C4 = (ws/w)**4.d0*cos(Psi + 4.d0*PsiG)
   C5 = (ws/w)**5.d0*cos(Psi + 5.d0*PsiG)
   C6 = (ws/w)**6.d0*cos(Psi + 6.d0*PsiG)
   C7 = (ws/w)**7.d0*cos(Psi + 7.d0*PsiG)
!
   TermE1 = xxi*xxi*S2 - rho**4.d0*S3/4.d0
   TermE2 = S2/8.d0 - rho*rho*S3/4.d0&
   &- rho*rho*(rho*rho - 16.d0*xxi*xxi)*S4/16.d0&
   &- rho**4.d0*(rho*rho + 2.d0*xxi*xxi)*S5/8.d0&
   &+ rho**8.d0*S6/32.d0
   TermE3 = rho**2.d0*S4 - rho**4.d0*S5/4.d0
   TermE4 = -C2/2.d0 + rho*rho*C3 - rho**4.d0*C4/4.d0
   TermE5 = -3.d0*C3/8.d0 - 3.d0*rho*rho*C4/8.d0&
   &+ 17.d0*rho**4.d0*C5/16.d0&
   &- 3.d0*rho**6.d0*C6/8.d0&
   &+ rho**8.d0*C7/32.d0
   TermB1 = rho*rho*S2/2.d0 - rho**4.d0*S3/4.d0
   TermB2 = -S2/8.d0 + rho*rho*S3/4.d0&
   &+ 5.d0*rho**4.d0*S4/16.d0&
   &- rho**6.d0*S5/4.d0 + rho**8.d0*S6/32.d0
   TermB3 = C2/2.d0 + rho**2.d0*C3/2.d0 - rho**4.d0*C4/4.d0
   TermB4 = 3.d0*C3/8.d0 + 3.d0*rho**2.d0*C4/8.d0&
   &+ 3*rho**4.d0*C5/16.d0 - rho**6.d0*C6/4.d0&
   &+ rho**8.d0*C7/32.d0
!
   E1temp = xxi*(eps*C1 + eps**3.d0*(TermE4)&
   &+ eps**5.d0*(TermE5))
   E2temp = S0 + eps**2.d0*(TermE1)&
   &+ eps**4.d0*(TermE2)
   E3temp = xxi*nu*(eps**2.d0*S2 + eps**4.d0*(TermE3))
   B1temp = nu*(eps*C1 + eps**3.d0*(TermB3)&
   &+ eps**5.d0*(TermB4))
   B2temp = 0.d0
   B3temp = S0 + eps*eps*(TermB1) + eps**4.d0*(TermB2)
!
   AVEX = BXT*E1temp
   AVEY = BXT*E2temp
   AVEZ = BXT*E3temp
   AVBX = BXT*B1temp
   AVBY = BXT*B2temp
!
   IF(use_background_field) THEN
      AVBZ = BXT*B3temp + background/(1 + dexp(0.5*(Xe + 0.5*wp)))
   ELSE
      AVBZ = BXT*B3temp
   END IF
!
END SUBROUTINE parax_field
!-----------------------------------------------------------------
SUBROUTINE gaussian_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
!-----------------------------------------------------------------
!  0th-order Gaussian beam.
   USE sim_common, ONLY: T, wk, wsi, wpi, wp, polar, background, use_background_field
   IMPLICIT NONE
#ifdef GPU
!$omp declare target
#endif
   REAL(dp),INTENT(IN)  :: Xe,Ye,Ze
   REAL(dp),INTENT(OUT) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   REAL(dp) :: Wx0,ff,BXT,BYT,BZT
!
   Wx0 = (T - Xe)                  ! wk = normalized wave number
!
   ff = (Ye*wsi)**2 + (Ze*wsi)**2
   BXT = dexp( -((Wx0*wpi)**2 + ff)) ! initial amplitude of pulse laser
!
   Wx0 = Wx0*wk
!
   BYT = dsin(Wx0)*BXT
   BZT = dcos(Wx0)*BXT
!
   AVEX = 0.d0
   AVEY = BYT
   AVEZ = polar*BZT
   AVBX = 0.d0
   AVBY = -1.d0*AVEZ

   IF(use_background_field) THEN
      AVBZ = AVEY + background/(1 + dexp(0.5*(Xe + 0.5*wp)))
   ELSE
      AVBZ = AVEY
   END IF
!
END SUBROUTINE gaussian_field
!-----------------------------------------------------------------
SUBROUTINE gaussian
!-----------------------------------------------------------------
!  Host wrapper on the sim_common globals, used by qedemmit.
   USE sim_common, ONLY: Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   IMPLICIT NONE
   CALL gaussian_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
END SUBROUTINE gaussian
!-----------------------------------------------------------------
SUBROUTINE parax
!-----------------------------------------------------------------
!  Host wrapper on the sim_common globals, used by qedemmit.
   USE sim_common, ONLY: Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ
   IMPLICIT NONE
   CALL parax_field(Xe,Ye,Ze,AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ)
END SUBROUTINE parax
END MODULE laser_common
