module laser_common
   use constants_common
   implicit none
contains
!-----------------------------------------------------------------
subroutine laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  Laser E and B at (xe,ye,ze) and time t, selected by laser_pulse
!  ('wavepacket', 'gaussian_beam' or 'paraxial'; check_parameters rejects
!  other values).
!  Frame: the laser propagates along -z with its focus at
!  the origin, linear polarisation has E along x; the electrons move
!  along +z.
   use sim_common, only: laser_pulse
   implicit none
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   select case (trim(laser_pulse))
   case ('wavepacket')    ! plane wave with Gaussian envelopes
      call wavepacket_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
   case ('gaussian_beam') ! focused paraxial Gaussian beam
      call gaussian_beam(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
   case ('paraxial')      ! 5th-order beyond-paraxial fields
      call parax_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
   end select
end subroutine laser_field
!-----------------------------------------------------------------
subroutine parax_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  5th-order fields beyond the paraxial approximation (Salamin & Keitel,
!  PRL 88, 095005 (2002)) of a beam propagating along -z, polarised along
!  x, with the temporal envelope sech((t + z)/L). In Salamin's notation
!  xxi = x/w0 (polarisation direction), nu = y/w0 and zp = -z, the
!  distance from the focus along the propagation direction. The phase
!  psi = psi_P - psi_R + psi_G has psi_P = k(t + z).
   use sim_common, only: t, wk, ws, wsi, wpi
   implicit none
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: xr,eps,r,xxi,nu,zeta,eta,rho,w,g,eta0
   real(dp) :: psip,psig,psir,psi0,psi
   real(dp) :: s0,s2,s3,s4,s5,s6,c1,c2,c3,c4,c5,c6,c7,c8
   real(dp) :: terme1,terme2,terme3,terme4,terme5
   real(dp) :: termb1,termb2,termb3,termb4
   real(dp) :: e1temp,e2temp,e3temp,b1temp,b2temp,b3temp
   real(dp) :: bxt,wx0,zp
!
   xr = wk*ws*ws/2.0_dp
   eps = ws/xr
!
   zp = 0.0_dp - ze
   r = sqrt(xe**2 + ye**2)
   xxi = xe*wsi
   nu = ye*wsi
   zeta = zp/xr
!
   rho = r/ws
!
   eta0 = 0.0_dp

   wx0 = (t + ze)
!
   w = ws*sqrt(1.0_dp + zp*zp/(xr*xr))
!
   g = 1.0_dp/cosh(wx0*wpi)
!
   psip = (t + ze)*wk;
   psig = atan(zeta);
   psir = 0.5_dp*wk*zp*r*r/(zp*zp + xr*xr)
   psi0 = 0.0_dp;
   psi = psi0 + psip - psir + psig;
!
   bxt = ws/w*g*exp(-r*r/(w*w))
!
   s0 = sin(psi)
   s2 = (ws/w)**2.0_dp*sin(psi + 2.0_dp*psig)
   s3 = (ws/w)**3.0_dp*sin(psi + 3.0_dp*psig)
   s4 = (ws/w)**4.0_dp*sin(psi + 4.0_dp*psig)
   s5 = (ws/w)**5.0_dp*sin(psi + 5.0_dp*psig)
   s6 = (ws/w)**6.0_dp*sin(psi + 6.0_dp*psig)
!
   c1 = (ws/w)*cos(psi + psig)
   c2 = (ws/w)**2.0_dp*cos(psi + 2.0_dp*psig)
   c3 = (ws/w)**3.0_dp*cos(psi + 3.0_dp*psig)
   c4 = (ws/w)**4.0_dp*cos(psi + 4.0_dp*psig)
   c5 = (ws/w)**5.0_dp*cos(psi + 5.0_dp*psig)
   c6 = (ws/w)**6.0_dp*cos(psi + 6.0_dp*psig)
   c7 = (ws/w)**7.0_dp*cos(psi + 7.0_dp*psig)
!
   terme1 = xxi*xxi*s2 - rho**4.0_dp*s3/4.0_dp
   terme2 = s2/8.0_dp - rho*rho*s3/4.0_dp&
   &- rho*rho*(rho*rho - 16.0_dp*xxi*xxi)*s4/16.0_dp&
   &- rho**4.0_dp*(rho*rho + 2.0_dp*xxi*xxi)*s5/8.0_dp&
   &+ rho**8.0_dp*s6/32.0_dp
   terme3 = rho**2.0_dp*s4 - rho**4.0_dp*s5/4.0_dp
   terme4 = -c2/2.0_dp + rho*rho*c3 - rho**4.0_dp*c4/4.0_dp
   terme5 = -3.0_dp*c3/8.0_dp - 3.0_dp*rho*rho*c4/8.0_dp&
   &+ 17.0_dp*rho**4.0_dp*c5/16.0_dp&
   &- 3.0_dp*rho**6.0_dp*c6/8.0_dp&
   &+ rho**8.0_dp*c7/32.0_dp
   termb1 = rho*rho*s2/2.0_dp - rho**4.0_dp*s3/4.0_dp
   termb2 = -s2/8.0_dp + rho*rho*s3/4.0_dp&
   &+ 5.0_dp*rho**4.0_dp*s4/16.0_dp&
   &- rho**6.0_dp*s5/4.0_dp + rho**8.0_dp*s6/32.0_dp
   termb3 = c2/2.0_dp + rho**2.0_dp*c3/2.0_dp - rho**4.0_dp*c4/4.0_dp
   termb4 = 3.0_dp*c3/8.0_dp + 3.0_dp*rho**2.0_dp*c4/8.0_dp&
   &+ 3*rho**4.0_dp*c5/16.0_dp - rho**6.0_dp*c6/4.0_dp&
   &+ rho**8.0_dp*c7/32.0_dp
!
!  e1: along the propagation (-z), e2: along x, e3: along y
   e1temp = xxi*(eps*c1 + eps**3.0_dp*(terme4)&
   &+ eps**5.0_dp*(terme5))
   e2temp = s0 + eps**2.0_dp*(terme1)&
   &+ eps**4.0_dp*(terme2)
   e3temp = xxi*nu*(eps**2.0_dp*s2 + eps**4.0_dp*(terme3))
   b1temp = nu*(eps*c1 + eps**3.0_dp*(termb3)&
   &+ eps**5.0_dp*(termb4))
   b2temp = 0.0_dp
   b3temp = s0 + eps*eps*(termb1) + eps**4.0_dp*(termb2)
!
   avex = bxt*e2temp
   avey = bxt*e3temp
   avez = -bxt*e1temp
   avbx = bxt*b2temp
   avby = -bxt*b3temp
   avbz = bxt*b1temp
!
end subroutine parax_field
!-----------------------------------------------------------------
subroutine wavepacket_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  Wave packet: a plane wave along -z with Gaussian temporal and
!  transverse envelopes, without diffraction, wavefront curvature, Gouy
!  phase or longitudinal fields, E_x = g sin(phi), E_y = -P g cos(phi),
!  B_x = E_y, B_y = -E_x, phi = k(t + z), g = exp(-((t + z)/L)^2 -
!  (x^2 + y^2)/w0^2), P = polar (0 linear, 1 circular).
   use sim_common, only: t, wk, wsi, wpi, polar
   implicit none
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: wx0,ff,bxt,byt,bzt
!
   wx0 = (t + ze)                  ! wk = normalized wave number
!
   ff = (xe*wsi)**2 + (ye*wsi)**2
   bxt = exp( -((wx0*wpi)**2 + ff)) ! initial amplitude of pulse laser
!
   wx0 = wx0*wk
!
   byt = sin(wx0)*bxt
   bzt = cos(wx0)*bxt
!
   avex = byt
   avey = -polar*bzt
   avez = 0.0_dp
   avbx = avey
   avby = -avex
   avbz = 0.0_dp
!
end subroutine wavepacket_field
!-----------------------------------------------------------------
subroutine gaussian_beam(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)
!-----------------------------------------------------------------
!  Focused Gaussian beam (lowest-order paraxial TEM00 mode) propagating
!  along -z with its focus at the origin, E along x (P = polar: 0 linear,
!  1 circular), and a Gaussian temporal envelope in t + z.
!  With zp = -z (distance from the focus along the propagation), the
!  Rayleigh length zr = k w0^2/2, w = w0 sqrt(1 + zp^2/zr^2) and
!  1/R = zp/(zp^2 + zr^2):
!    A   = (w0/w) exp(-r^2/w^2) exp(-((t + z)/L)^2)
!    phi = k(t + z) - k r^2/(2R) + atan(zp/zr)        (Gouy phase)
!  In the right-handed frame (x', y', z') = (x, -y, zp), in which the
!  beam moves along +z':
!    E_x' = A sin(phi),  E_y' = P A cos(phi),  B_x' = -E_y',  B_y' = E_x'
!  and the longitudinal components follow from div E = div B = 0 to
!  first order in 1/(k w0) (envelope derivatives neglected):
!    E_z' = A [ (2x'/(k w^2)) cos(phi) - (x'/R) sin(phi)
!             - P ((2y'/(k w^2)) sin(phi) + (y'/R) cos(phi)) ]
!    B_z' = A [ (2y'/(k w^2)) cos(phi) - (y'/R) sin(phi)
!             + P ((2x'/(k w^2)) sin(phi) + (x'/R) cos(phi)) ]
!  Lab frame: (E_x, E_y, E_z) = (E_x', -E_y', -E_z'), same for B. Near the
!  axis it reduces to the wave packet (wavepacket_field) when zp << zr.
   use sim_common, only: t, wk, ws, wpi, polar
   implicit none
   real(dp),intent(in)  :: xe,ye,ze
   real(dp),intent(out) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: zp,zr,w2,rinv,r2,amp,phi,s,c,xp,yp,ax,ay
   real(dp) :: ext,eyt,ezt,bxt,byt,bzt
!
   zp = -ze
   xp = xe
   yp = -ye
   zr = 0.5_dp*wk*ws*ws
   w2 = ws*ws*(1.0_dp + (zp/zr)**2)
   rinv = zp/(zp*zp + zr*zr)
   r2 = xe*xe + ye*ye
!
   amp = ws/sqrt(w2)*exp(-r2/w2 - ((t + ze)*wpi)**2)
   phi = wk*(t + ze) - 0.5_dp*wk*r2*rinv + atan(zp/zr)
   s = amp*sin(phi)
   c = amp*cos(phi)
!
   ax = 2.0_dp/(wk*w2)
   ext = s
   eyt = polar*c
   bxt = -eyt
   byt = ext
   ezt = ax*xp*c - rinv*xp*s - polar*(ax*yp*s + rinv*yp*c)
   bzt = ax*yp*c - rinv*yp*s + polar*(ax*xp*s + rinv*xp*c)
!
   avex = ext
   avey = -eyt
   avez = -ezt
   avbx = bxt
   avby = -byt
   avbz = -bzt
!
end subroutine gaussian_beam
end module laser_common
