module laser_common
   use constants_common
   implicit none
contains
!-----------------------------------------------------------------
subroutine laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  Laser E and B at (Xe,Ye,Ze) and time T, selected by pulse_shape.
   use sim_common, only: shape
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   if(shape.eq.0) then
      call gaussian_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
   else
      call parax_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
   end if
end subroutine laser_field
!-----------------------------------------------------------------
subroutine parax_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  5th-order beyond-paraxial fields.
   use sim_common, only: t, wk, ws, wsi, wpi, wp, background, use_background_field
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: xr,eps,r,xxi,nu,zeta,eta,rho,w,g,eta0
   real(dp) :: psip,psig,psir,psi0,psi
   real(dp) :: s0,s2,s3,s4,s5,s6,c1,c2,c3,c4,c5,c6,c7,c8
   real(dp) :: terme1,terme2,terme3,terme4,terme5
   real(dp) :: termb1,termb2,termb3,termb4
   real(dp) :: e1temp,e2temp,e3temp,b1temp,b2temp,b3temp
   real(dp) :: bxt,wx0
!
   xr = wk*ws*ws/2.d0
   eps = ws/xr
!
   r = dsqrt(ye**2 + ze**2)
   xxi = ye*wsi
   nu = ze*wsi
   zeta = xe/xr
!
   rho = r/ws
!
   eta0 = 0.d0

   wx0 = (t - xe)
!
   w = ws*sqrt(1.d0 + xe*xe/(xr*xr))
!
   g = 1.d0/cosh(wx0*wpi)
!
   psip = (t - xe)*wk;
   psig = atan(zeta);
   psir = 0.5d0*wk*xe*r*r/(xe*xe + xr*xr)
   psi0 = 0.0d0;
   psi = psi0 + psip - psir + psig;
!
   bxt = ws/w*g*exp(-r*r/(w*w))
!
   s0 = sin(psi)
   s2 = (ws/w)**2.d0*sin(psi + 2.d0*psig)
   s3 = (ws/w)**3.d0*sin(psi + 3.d0*psig)
   s4 = (ws/w)**4.d0*sin(psi + 4.d0*psig)
   s5 = (ws/w)**5.d0*sin(psi + 5.d0*psig)
   s6 = (ws/w)**6.d0*sin(psi + 6.d0*psig)
!
   c1 = (ws/w)*cos(psi + psig)
   c2 = (ws/w)**2.d0*cos(psi + 2.d0*psig)
   c3 = (ws/w)**3.d0*cos(psi + 3.d0*psig)
   c4 = (ws/w)**4.d0*cos(psi + 4.d0*psig)
   c5 = (ws/w)**5.d0*cos(psi + 5.d0*psig)
   c6 = (ws/w)**6.d0*cos(psi + 6.d0*psig)
   c7 = (ws/w)**7.d0*cos(psi + 7.d0*psig)
!
   terme1 = xxi*xxi*s2 - rho**4.d0*s3/4.d0
   terme2 = s2/8.d0 - rho*rho*s3/4.d0&
   &- rho*rho*(rho*rho - 16.d0*xxi*xxi)*s4/16.d0&
   &- rho**4.d0*(rho*rho + 2.d0*xxi*xxi)*s5/8.d0&
   &+ rho**8.d0*s6/32.d0
   terme3 = rho**2.d0*s4 - rho**4.d0*s5/4.d0
   terme4 = -c2/2.d0 + rho*rho*c3 - rho**4.d0*c4/4.d0
   terme5 = -3.d0*c3/8.d0 - 3.d0*rho*rho*c4/8.d0&
   &+ 17.d0*rho**4.d0*c5/16.d0&
   &- 3.d0*rho**6.d0*c6/8.d0&
   &+ rho**8.d0*c7/32.d0
   termb1 = rho*rho*s2/2.d0 - rho**4.d0*s3/4.d0
   termb2 = -s2/8.d0 + rho*rho*s3/4.d0&
   &+ 5.d0*rho**4.d0*s4/16.d0&
   &- rho**6.d0*s5/4.d0 + rho**8.d0*s6/32.d0
   termb3 = c2/2.d0 + rho**2.d0*c3/2.d0 - rho**4.d0*c4/4.d0
   termb4 = 3.d0*c3/8.d0 + 3.d0*rho**2.d0*c4/8.d0&
   &+ 3*rho**4.d0*c5/16.d0 - rho**6.d0*c6/4.d0&
   &+ rho**8.d0*c7/32.d0
!
   e1temp = xxi*(eps*c1 + eps**3.d0*(terme4)&
   &+ eps**5.d0*(terme5))
   e2temp = s0 + eps**2.d0*(terme1)&
   &+ eps**4.d0*(terme2)
   e3temp = xxi*nu*(eps**2.d0*s2 + eps**4.d0*(terme3))
   b1temp = nu*(eps*c1 + eps**3.d0*(termb3)&
   &+ eps**5.d0*(termb4))
   b2temp = 0.d0
   b3temp = s0 + eps*eps*(termb1) + eps**4.d0*(termb2)
!
   avex = bxt*e1temp
   avey = bxt*e2temp
   avez = bxt*e3temp
   avbx = bxt*b1temp
   avby = bxt*b2temp
!
   if(use_background_field) then
      avbz = bxt*b3temp + background/(1 + dexp(0.5*(xe + 0.5*wp)))
   else
      avbz = bxt*b3temp
   end if
!
end subroutine parax_field
!-----------------------------------------------------------------
subroutine gaussian_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  0th-order Gaussian beam.
   use sim_common, only: t, wk, wsi, wpi, wp, polar, background, use_background_field
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: wx0,ff,bxt,byt,bzt
!
   wx0 = (t - xe)                  ! wk = normalized wave number
!
   ff = (ye*wsi)**2 + (ze*wsi)**2
   bxt = dexp( -((wx0*wpi)**2 + ff)) ! initial amplitude of pulse laser
!
   wx0 = wx0*wk
!
   byt = dsin(wx0)*bxt
   bzt = dcos(wx0)*bxt
!
   avex = 0.d0
   avey = byt
   avez = polar*bzt
   avbx = 0.d0
   avby = -1.d0*avez

   if(use_background_field) then
      avbz = avey + background/(1 + dexp(0.5*(xe + 0.5*wp)))
   else
      avbz = avey
   end if
!
end subroutine gaussian_field
!-----------------------------------------------------------------
subroutine gaussian
!-----------------------------------------------------------------
!  Host wrapper on the sim_common globals, used by the stochastic pusher.
   use sim_common, only: xe,ye,ze,avex,avey,avez,avbx,avby,avbz
   implicit none
   call gaussian_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
end subroutine gaussian
!-----------------------------------------------------------------
subroutine parax
!-----------------------------------------------------------------
!  Host wrapper on the sim_common globals, used by the stochastic pusher.
   use sim_common, only: xe,ye,ze,avex,avey,avez,avbx,avby,avbz
   implicit none
   call parax_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
end subroutine parax
end module laser_common
