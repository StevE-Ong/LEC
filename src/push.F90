module pusher_common
   use constants_common
   implicit none
contains
!-----------------------------------------------------------------
subroutine push_particles()
!-----------------------------------------------------------------
!  Advance all particles one step with the pusher selected in input.dat.
   use sim_common, only: pusher
   use radiation_common, only: stochastic
   implicit none

   select case (trim(pusher))
   case ('lorentz')
      call lorentz
   case ('sokolov')
      call sokolov
   case ('landau_lifshitz')
      call landau_lifshitz
   case ('stochastic')
      call stochastic
   end select

end subroutine push_particles
#ifdef GPU
!-----------------------------------------------------------------
subroutine update_device_parameters
!-----------------------------------------------------------------
!  Push the scalar/table parameters used by the device kernels.
   use sim_common
   implicit none
!$omp target update to(t,dt,pqm,alf,alf2,we0i,totalrc,shape &
!$omp   ,wk,ws,wsi,wpi,wp,polar,background,use_background_field)
end subroutine update_device_parameters
#endif
!-----------------------
subroutine lorentz
!-----------------------
   use sim_common
   use r_common
   implicit none
   integer :: i
   real(dp) :: ene_start
   ene_start = ene
#ifdef GPU
   call update_device_parameters
!$omp target teams distribute parallel do map(tofrom:re)
#else
!$omp parallel do
#endif
   do i = 1,itotal      ! particle loop
      call lorentz_particle(re(:,i), ene_start)
   end do
   ! Globals that later diagnostics read (output_trajectory writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   xi = re(10,itotal)
end subroutine lorentz
!-----------------------
subroutine sokolov
!-----------------------
   use sim_common
   use r_common
   implicit none
   integer :: i

#ifdef GPU
   call update_device_parameters
!$omp target teams distribute parallel do map(tofrom:re)
#else
!$omp parallel do
#endif
   do i = 1,itotal      ! particle loop
      call sokolov_particle(re(:,i))
   end do
   ! Globals that later diagnostics read (output_trajectory writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   xi = re(10,itotal)
   ene = re(11,itotal)
end subroutine sokolov
!-----------------------
subroutine landau_lifshitz
!-----------------------
   use sim_common
   use r_common
   implicit none
   integer :: i

#ifdef GPU
   call update_device_parameters
!$omp target teams distribute parallel do map(tofrom:re)
#else
!$omp parallel do
#endif
   do i = 1,itotal      ! particle loop
      call landau_lifshitz_particle(re(:,i))
   end do
   ! Globals that later diagnostics read (output_trajectory writes Xi) keep the
   ! value of the last particle, as with the former serial loop.
   xi = re(10,itotal)
   ene = re(11,itotal)
end subroutine landau_lifshitz
!-----------------------------------------------------------------
subroutine lorentz_particle(re_col, ene)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   use sim_common, only: pqm, dt, alf, alf2
   use laser_common, only: laser_field
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),dimension(11),intent(inout) :: re_col
   real(dp),intent(in) :: ene   ! global ENE at step start (read-only here)
   real(dp) :: dt1,xe,ye,ze,vx0,vy0,vz0,ene00
   real(dp) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: vx,vy,vz,gg,ff,bxt,byt,bzt,pxs,pys,pzs
   real(dp) :: ene0,gammi,wx0,wy0,wz0,dti,xi,rrr,ttt

   dt1 = pqm*dt*0.5d0
   xe = re_col(1)
   ye = re_col(2)
   ze = re_col(3)
   vx0 = re_col(4)
   vy0 = re_col(5)
   vz0 = re_col(6)
   ene00 = dsqrt(1.d0 + vx0**2 + vy0**2 + vz0**2)

   call laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)

   vx = vx0 + avex*dt1
   vy = vy0 + avey*dt1
   vz = vz0 + avez*dt1
   gg = dt1/sqrt(1.0 + vx*vx + vy*vy + vz*vz)

   bxt = avbx*gg
   byt = avby*gg
   bzt = avbz*gg

   pxs = vx + (vy*bzt - vz*byt)
   pys = vy + (vz*bxt - vx*bzt)
   pzs = vz + (vx*byt - vy*bxt)

   ff = 2.0/(1.0+(bxt*bxt + byt*byt + bzt*bzt))
   vx = vx + avex*dt1 + ff*(pys*bzt - pzs*byt)
   vy = vy + avey*dt1 + ff*(pzs*bxt - pxs*bzt)
   vz = vz + avez*dt1 + ff*(pxs*byt - pys*bxt)

   ene0 = dsqrt(1.d0 + vx*vx  + vy*vy + vz*vz)
   gammi = 1.d0/ene0
   wx0 = vx*gammi
   wy0 = vy*gammi
   wz0 = vz*gammi

   dti = 1.0d0/dt
   bxt = (vx - vx0)*dti ! fVx
   byt = (vy - vy0)*dti ! fVy
   bzt = (vz - vz0)*dti ! fVz

   vx0 = vx
   vy0 = vy
   vz0 = vz

   ff = bxt*bxt + byt*byt + bzt*bzt
   gg = bxt*wx0 + byt*wy0 + bzt*wz0

   xi = alf2*ene0*sqrt(abs(ff - gg**2))*(2.d0/3.d0)
   pxs = (bxt - wx0*gg)*alf
   pys = (byt - wy0*gg)*alf
   pzs = (bzt - wz0*gg)*alf
   rrr = ene0**2*(bxt*pxs + byt*pys + bzt*pzs)*dt
   ttt = avex*(vx*gammi)*dt&
   &+ avey*(vy*gammi)*dt&
   &+ avez*(vz*gammi)*dt
   re_col(1) = xe + wx0*dt
   re_col(2) = ye + wy0*dt
   re_col(3) = ze + wz0*dt
   re_col(4) = vx
   re_col(5) = vy
   re_col(6) = vz
   re_col(7) = ttt
   re_col(8) = (ene00 - ene) - ttt
   re_col(9) = rrr
   re_col(10) = xi
   re_col(11) = ene0
end subroutine lorentz_particle
!-----------------------------------------------------------------
subroutine sokolov_particle(re_col)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   use sim_common, only: pqm, dt, alf, alf2, we0i, totalrc
   use laser_common, only: laser_field
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),dimension(11),intent(inout) :: re_col
   real(dp) :: ene
   real(dp) :: dt1,xe,ye,ze,vx0,vy0,vz0,ene00
   real(dp) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: vx,vy,vz,gg,ff,bxt,byt,bzt,pxs,pys,pzs
   real(dp) :: ene0,gammi,wx0,wy0,wz0,dti,xi,rrr,ttt
   integer :: kk
   real(dp) :: eneh, aq
   dt1 = pqm*dt*0.5d0
   xe = re_col(1)
   ye = re_col(2)
   ze = re_col(3)
   vx0 = re_col(4)
   vy0 = re_col(5)
   vz0 = re_col(6)
   ene00 = dsqrt(1.d0 + vx0**2 + vy0**2 + vz0**2)

   call laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)

   vx = vx0 + avex*dt1
   vy = vy0 + avey*dt1
   vz = vz0 + avez*dt1
   gg = dt1/sqrt(1.0 + vx*vx + vy*vy + vz*vz)

   bxt = avbx*gg
   byt = avby*gg
   bzt = avbz*gg

   pxs = vx + (vy*bzt - vz*byt)
   pys = vy + (vz*bxt - vx*bzt)
   pzs = vz + (vx*byt - vy*bxt)

   ff  = 2.0/(1.0 + (bxt*bxt + byt*byt + bzt*bzt))
   vx  = vx + avex*dt1 + ff*(pys*bzt - pzs*byt)
   vy  = vy + avey*dt1 + ff*(pzs*bxt - pxs*bzt)
   vz  = vz + avez*dt1 + ff*(pxs*byt - pys*bxt)

   ene0 = dsqrt(1.d0 + vx*vx  + vy*vy + vz*vz)
   gammi = 1.d0/ene0
   wx0 = vx*gammi
   wy0 = vy*gammi
   wz0 = vz*gammi

   dti = 1.0d0/dt
   bxt = (vx - vx0)*dti ! fVx
   byt = (vy - vy0)*dti ! fVy
   bzt = (vz - vz0)*dti ! fVz

   vx0 = vx
   vy0 = vy
   vz0 = vz
!
   ff = bxt*bxt + byt*byt + bzt*bzt
   gg = bxt*wx0 + byt*wy0 + bzt*wz0

   xi = alf2*ene0*sqrt(abs(ff - gg**2))*(2.d0/3.d0)
   if(xi.gt.0.001d0) then
      ! g(chi) = totalR/totalC, linear in ln chi; totals hold chi_n =
      ! 1e-3 exp(we0 n) in column n+2 (see chi_index in radiation_common)
      aq = min(log(xi*1000.d0)*we0i, 198.d0)
      kk = int(aq)
      aq = aq - kk
      eneh = alf*(totalrc(kk + 2) + aq*(totalrc(min(kk + 3, 200)) - totalrc(kk + 2)))
   else
      eneh = alf
   end if

   gammi = eneh/(1.0 + eneh*gg)
   pxs = (bxt - wx0*gg)*gammi
   pys = (byt - wy0*gg)*gammi
   pzs = (bzt - wz0*gg)*gammi

   gammi = (bxt*pxs + byt*pys + bzt*pzs)*(ene0**2)
   vx = vx0 - ((pys*avbz - pzs*avby) + wx0*gammi)*dt
   vy = vy0 - ((pzs*avbx - pxs*avbz) + wy0*gammi)*dt
   vz = vz0 - ((pxs*avby - pys*avbx) + wz0*gammi)*dt

   ene = sqrt(1.d0 + vx*vx + vy*vy + vz*vz)
   gammi = 1.d0/ene
   ttt = avex*(vx*gammi + pxs)*dt&
   &+ avey*(vy*gammi + pys)*dt&
   &+ avez*(vz*gammi + pzs)*dt
   rrr = ene0**2*(bxt*pxs + byt*pys + bzt*pzs)*dt
   re_col(1) = xe + vx*gammi*dt + pxs*dt
   re_col(2) = ye + vy*gammi*dt + pys*dt
   re_col(3) = ze + vz*gammi*dt + pzs*dt
   re_col(4) = vx
   re_col(5) = vy
   re_col(6) = vz
   re_col(7) = ttt
   re_col(8) = (ene00 - ene) - ttt
   re_col(9) = rrr
   re_col(10) = xi
   re_col(11) = ene
end subroutine sokolov_particle
!-----------------------------------------------------------------
subroutine landau_lifshitz_particle(re_col)
!-----------------------------------------------------------------
!  Per-particle kernel. The body is kept textually identical to the
!  former loop body so results stay bitwise-identical; temporaries that
!  used to be module globals are locals here (thread/device safe).
   use sim_common, only: pqm, dt, alf, alf2, we0i, totalrc
   use laser_common, only: laser_field
   implicit none
#ifdef GPU
!$omp declare target
#endif
   real(dp),dimension(11),intent(inout) :: re_col
   real(dp) :: ene
   real(dp) :: dt1,xe,ye,ze,vx0,vy0,vz0,ene00
   real(dp) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: vx,vy,vz,gg,ff,bxt,byt,bzt,pxs,pys,pzs
   real(dp) :: ene0,gammi,wx0,wy0,wz0,dti,xi,rrr,ttt
   integer :: kk
   real(dp) :: eneh, aq
   real(dp) :: bxk,byk,bzk
   real(dp) :: llt2x,llt2y,llt2z,ll3tx,ll3ty,ll3tz
   dt1 = pqm*dt*0.5d0
   xe = re_col(1)
   ye = re_col(2)
   ze = re_col(3)
   vx0 = re_col(4)
   vy0 = re_col(5)
   vz0 = re_col(6)
   ene00 = dsqrt(1.d0 + vx0**2 + vy0**2 + vz0**2)

   call laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)

   vx = vx0 + avex*dt1
   vy = vy0 + avey*dt1
   vz = vz0 + avez*dt1
   gg = dt1/sqrt(1.0 + vx*vx + vy*vy + vz*vz)

   bxt = avbx*gg
   byt = avby*gg
   bzt = avbz*gg

   pxs = vx +(vy*bzt - vz*byt)
   pys = vy +(vz*bxt - vx*bzt)
   pzs = vz +(vx*byt - vy*bxt)

   ff  = 2.0/(1.0+(bxt*bxt + byt*byt + bzt*bzt))
   vx  = vx + avex*dt1 + ff*(pys*bzt - pzs*byt)
   vy  = vy + avey*dt1 + ff*(pzs*bxt - pxs*bzt)
   vz  = vz + avez*dt1 + ff*(pxs*byt - pys*bxt)

   ene0 = dsqrt(1.d0 + vx*vx  + vy*vy + vz*vz)
   gammi = 1.d0/ene0
   wx0 = vx*gammi
   wy0 = vy*gammi
   wz0 = vz*gammi

   dti = 1.0d0/dt
   bxt = (vx - vx0)*dti ! fVx
   byt = (vy - vy0)*dti ! fVy
   bzt = (vz - vz0)*dti ! fVz

   vx0 = vx
   vy0 = vy
   vz0 = vz

   ff = bxt*bxt + byt*byt + bzt*bzt
   gg = bxt*wx0 + byt*wy0 + bzt*wz0

   xi = alf2*ene0*sqrt(abs(ff - gg**2))*(2.d0/3.d0)
   if(xi.gt.0.001d0) then
      ! g(chi) = totalR/totalC, linear in ln chi; totals hold chi_n =
      ! 1e-3 exp(we0 n) in column n+2 (see chi_index in radiation_common)
      aq = min(log(xi*1000.d0)*we0i, 198.d0)
      kk = int(aq)
      aq = aq - kk
      eneh = alf*(totalrc(kk + 2) + aq*(totalrc(min(kk + 3, 200)) - totalrc(kk + 2)))
   else
      eneh = alf
   end if

   gammi = eneh
   pxs   = (bxt - wx0*gg)*gammi
   pys   = (byt - wy0*gg)*gammi
   pzs   = (bzt - wz0*gg)*gammi

   bxk = byt*avbz - bzt*avby
   byk = - (bxt*avbz - bzt*avbx)
   bzk = bxt*avby - byt*avbx

   llt2x = eneh*(bxk + gg*avex)
   llt2y = eneh*(byk + gg*avey)
   llt2z = eneh*(bzk + gg*avez)

   gammi = (bxt*pxs + byt*pys + bzt*pzs)*(ene0**2)
   ll3tx = wx0*gammi
   ll3ty = wy0*gammi
   ll3tz = wz0*gammi

   vx = vx0 + dt*(llt2x - ll3tx)
   vy = vy0 + dt*(llt2y - ll3ty)
   vz = vz0 + dt*(llt2z - ll3tz)

   ene = sqrt(1.d0 + vx*vx + vy*vy + vz*vz)
   gammi = 1.d0/ene
   ttt = avex*(vx*gammi)*dt&
   &+ avey*(vy*gammi)*dt&
   &+ avez*(vz*gammi)*dt
   rrr = ene0**2*(bxt*pxs + byt*pys + bzt*pzs)*dt
   re_col(1) = xe + vx*gammi*dt
   re_col(2) = ye + vy*gammi*dt
   re_col(3) = ze + vz*gammi*dt
   re_col(4) = vx
   re_col(5) = vy
   re_col(6) = vz
   re_col(7) = ttt
   re_col(8) = (ene00 - ene) - ttt
   re_col(9) = rrr
   re_col(10) = xi
   re_col(11) = ene
end subroutine landau_lifshitz_particle
end module pusher_common
