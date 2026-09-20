module radiation_common
   use profile_common
   use io_common
   use constants_common
   use mpi
   implicit none
contains
!-------------------------
subroutine radiation
!-------------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,l,ii,lall
   real(dp),dimension(:),allocatable :: total
   real(dp),dimension(:,:),allocatable :: diff1,diff2

   if(myrank.eq.0) write(*,*) "calculating radiation"

   allocate(wmit3(icpu),vmit3(icpu))
   allocate(emit3(emitgrid,icpu))
   allocate(fmit3(emitgrid,icpu))
   allocate(emitt3(emitgrid)) ; allocate(fmitt3(emitgrid))
   allocate(emittt(emitgrid)) ; allocate(fmittt(emitgrid))
   allocate(total(emitgrid))
   allocate(diff1(0:3000 + 1,200))
   allocate(diff2(0:3000 + 1,200))

   if(enable_qed) then
      total = totalr
      diff1 = diffr
      diff2 = diffq
   else
      total = totalc
      diff1 = diffd
      diff2 = diffc
   end if

!     Distribute electron energy reduction onto emission energy spectrum
!$omp workshare
   eneh = 1.0d0*em
   ened = eneh/emitgrid
   lall = int(ksmax/icpu)
   emit3 = 0.d0 ; fmit3 = 0.d0
   wmit3 = 0.d0 ; vmit3 = 0.d0
!$omp end workshare

!     diffC ; classical differential cross section (x energy)
!     diffQ ;   quantum differential cross section (x energy)
!     diffD ; classical differential cross section
!     diffR ;   quantum differential cross section

!$omp parallel do private(lp,iptss,iptff,j,l,xi &
!$omp   ,ene,um,hh,kk,ff,ff1,gg,k,ene0,xe,ttt,pxs) &
!$omp shared(we0i,phtn,pksout,total,wight &
!$omp   ,emit3,fmit3,diffr,diffq,wmit3,vmit3)
   do lp = 1,icpu             ! parallelization loop
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do j = iptss,iptff         ! timestep loop
         do l = 1,itotal            ! particle loop
            xi = phtn(1,j,l)        ! quantum PARAMETER
            ene = phtn(2,j,l)       ! energy
            um = phtn(4,j,l)*pksout ! energy defference
            hh = phtn(5,j,l)*pksout ! energy defference
            if(xi.gt.0.001d0) then
               kk = min(idnint(log(xi*1000.d0)*we0i + 1.5d0),200)
!          Integration of total cross section
               ff = total(kk)*3000.d0
!          Coefficient
               ff1 = ene/3000.d0
               gg = um/ff*ened/ff1*wight(l)
               do k = 1,emitgrid
                  ene0 = (dble(k) - 0.5d0)*ened
                  ii = idnint(ene0/ene*3000.d0 + 0.5d0)
                  xe = ene0/ene*3000.d0 + 0.5d0 - dble(ii)
                  if(ii.gt.2999) exit
                  ttt = diff1(ii,kk) + xe*(diff1(ii + 1,kk) - diff1(ii,kk))
                  pxs = diff2(ii,kk) + xe*(diff2(ii + 1,kk) - diff2(ii,kk))
                  emit3(k,lp) = emit3(k,lp) + ttt*gg/ene
                  fmit3(k,lp) = fmit3(k,lp) + pxs*gg
               end do
            end if
            wmit3(lp) = wmit3(lp) + um*wight(l)
            vmit3(lp) = vmit3(lp) + hh*wight(l)
         end do
      end do
   end do
!$omp end parallel do

!$omp parallel do private(i,k,tm,ff) &
!$omp       shared(emit3,fmit3,emitt3,fmitt3)
   do i = 1,emitgrid
      tm = 0.d0
      ff = 0.d0
      do k = 1,icpu,4
         tm = tm + emit3(i,k) + emit3(i,k + 1)&
         &+ emit3(i,k + 2) + emit3(i,k + 3)
         ff = ff + fmit3(i,k) + fmit3(i,k + 1)&
         &+ fmit3(i,k + 2) + fmit3(i,k + 3)
      end do
      emitt3(i) = tm
      fmitt3(i) = ff
   end do
!$omp end parallel do

   wmitt3 = 0.d0
   vmitt3 = 0.d0
!$omp parallel do private(k) shared(wmit3,vmit3) &
!$omp          reduction(+:wmitt3,vmitt3)
   do k = 1,icpu,4
      wmitt3 = wmitt3 + wmit3(k) + wmit3(k + 1)&
      &+ wmit3(k + 2) + wmit3(k + 3)
      vmitt3 = vmitt3 + vmit3(k) + vmit3(k + 1)&
      &+ vmit3(k + 2) + vmit3(k + 3)
   end do
!$omp end parallel do


   if(kstep.ne.ksmax) return

   call start_comm_timer()
!     Summation in MPI processes
   vmitt3  = abs(vmitt3)
   call mpi_allreduce(emitt3,emittt,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(fmitt3,fmittt,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(wmitt3,wmittt,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(vmitt3,vmittt,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   call end_comm_timer(kstep)

!     End distribute onto emission energy spectum

   write(log_file_unit,*) "energy reduction(EM work) [J]",&
   &vmittt*enum*0.511d6*1.6d-19
   write(log_file_unit,*) "energy reduction (radiation) [J]",&
   &wmittt*enum*0.511d6*1.6d-19

!     Output photon spectrum data

   const = pin/rin*shot*enum
   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'phtne',jobno
      open (phtne_unit,file=fo_name2,form='formatted',status='unknown')
      do i = 1,emitgrid
         ene0 = (dble(i)-0.5d0)*ened
         write(phtne_unit,*) ene0*0.511d6, emittt(i)*const, fmittt(i)*const
      end do
      close(phtne_unit)
   end if

   ff = 0.d0
!$omp parallel do private(i) shared(fmit3) reduction(+:ff)
   do i = 1,emitgrid
      ff = ff + fmittt(i)*enum
   end do
!$omp end parallel do

   write(log_file_unit,*) "total reduction energy [J]", ff*0.511d6*1.6d-19

   deallocate(wmit3,vmit3)
   deallocate(emittt,fmittt)
   deallocate(emit3,fmit3,fmitt3)
   deallocate(total,diff1,diff2)
444 format(a,i3.3,'.dat')
   return
end subroutine radiation
!----------------------
subroutine phemit
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use mpi
   implicit none
   real(dp) :: det1,det2,redcomp,ss,random

   redcomp = comp/(2.d0*pi)
   det1 = 1.d0/(pi*dsqrt(3.d0))
   det2 = 1.d0/(137.d0*redcomp) ! probability coefficient

   ff = totals(kk)*3000
   ss = totals(kk)*det1*det2*rt*vl*1.d0/ene0

   if(ss.ge.1.d-3) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) " W*dt > 1 --- Probability of emission > 1"
         write(*,*) " Please reduce time step, "
         write(*,*) " i.e. increase div in input.dat"
      end if
      photon = -1
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if

   rand = random()

   if(rand.lt.ss) then
      emmits = .true.
   else
      emmits = .false.
   end if

   return
end subroutine phemit
!----------------------
subroutine qmemit
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use mpi
   implicit none
   integer :: k,ii
   real(dp) :: gg1,ss,random
   real(dp),dimension(6001) :: w

   rand = random()

   ened = 0.5d0

   do k = 1,6000
      ii = idnint((k - 0.5d0)*ened + 0.5d0)
      ss = (k - 0.5d0)*ened + 0.5d0 - dble(ii)
      if(ii.gt.2999) exit
      ttt = diffr(ii,kk)&
      &+ ss*(diffr(ii + 1,kk) - diffr(ii,kk))
      w(k + 1) = w(k) + ttt*ened/ff
      gg1 = w(k + 1)

      if(gg1.ge.rand) then
         enn = k + (rand - w(k))/(w(k + 1) - w(k))
         exit
      end if
   end do

   return
end subroutine qmemit
!------------------------
subroutine qedemmit
!------------------------
   use sim_common
   use mpi_common
   use r_common
   use p_common
   use omp_lib
   use laser_common
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,itotal0
   if(.not.associated(species_list)) then
      allocate(species_list(1))
      species_list(1)%name = photon_species
      species_list(1)%mass = -1.d0
      species_list(1)%charge = 0.d0
      species_list(1)%weight = 1.d0
      species_list(1)%count = -1
      nullify(species_list(1)%next)
      nullify(species_list(1)%prev)
      species_list(1)%attached_list%count = 0
      species_list(1)%attached_list%id_update = 0
      nullify(species_list(1)%attached_list%head)
      nullify(species_list(1)%attached_list%tail)
      nullify(species_list(1)%attached_list%next)
      nullify(species_list(1)%attached_list%prev)
   end if

   if(.not.enable_qed) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) "QED must be turned on"
         write(*,*) "set enable_qed = true in input.dat"
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if

   itotal0 = int(itotal/icpu + 1)

!$omp do
   do lp = 1,icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do i = iptss,iptff      ! particle loop
         dt1 = pqm*dt*0.5d0
         xe = re(1,i)
         ye = re(2,i)
         ze = re(3,i)
         vx0 = re(4,i)
         vy0 = re(5,i)
         vz0 = re(6,i)
         ene00 = dsqrt(1.d0 + vx0**2 + vy0**2 + vz0**2)

         if(shape.eq.0)then
            call gaussian
         else
            call parax
         end if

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

         xi = alf2*ene0*sqrt(abs(ff - gg**2))*0.66667d0
         if(xi.gt.0.001d0) then
            kk = min(idnint(log(xi*1000.d0)*we0i + 1.5d0),200)
            eneh = alf*totalrc(kk)
!   Calculates whether emission should occur or not
            call phemit
            if(emmits) then
               call qmemit
               enn = enn/6000.d0
!   Update electron momentum due to recoil
               uu = dsqrt(vx0*vx0 + vy0*vy0 + vz0*vz0)
               recoil = (uu - enn*ene0)/uu
               vx = vx0*(1 - enn) !recoil
               vy = vy0*(1 - enn) !recoil
               vz = vz0*(1 - enn) !recoil
!   A photon exists only where an emission occurred: qmemit above set its
!   energy fraction enn, and vx0,vy0,vz0 are the emission direction.
               if(produce_photons) call create_photon(wight(i))
            else
               eneh = alf
               vx = vx0
               vy = vy0
               vz = vz0
            end if
         else
            eneh = alf
            vx = vx0
            vy = vy0
            vz = vz0
         end if

         ene = sqrt(1.d0 + vx*vx + vy*vy + vz*vz)
         gammi = 1.d0/ene
         ttt = avex*(vx*gammi)*dt&
         &+ avey*(vy*gammi)*dt&
         &+ avez*(vz*gammi)*dt
         re(1,i) = xe + vx*gammi*dt
         re(2,i) = ye + vy*gammi*dt
         re(3,i) = ze + vz*gammi*dt
         re(4,i) = vx
         re(5,i) = vy
         re(6,i) = vz
         re(7,i) = ttt
         re(8,i) = (ene00 - ene) - ttt
         re(9,i) = enn*ene0 !ENE0 - ENE
         re(10,i) = xi
         re(11,i) = ene
      end do
   end do
!$omp end do

   ! Advance the emitted photons once per step, after the particle loop.
   if(produce_photons) call push_photons

   return
end subroutine qedemmit
!----------------------
subroutine angdis
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,l,ii,lall
   integer,parameter :: ang = 1024
   real(dp) :: thetay,thetaz,ang2
   real(dp),dimension(:,:),allocatable :: emitt2,emittt2
   real(dp),dimension(:,:,:),allocatable :: emit2

   ang2 = dble(ang/2)
   allocate(emit2(ang,ang,icpu))
   allocate(emitt2(ang,ang))
   allocate(emittt2(ang,ang))

   if(myrank.eq.0) write(*,*) "Calculating angular distribution..."

!$omp workshare
   lall = int(ksmax/icpu)
   emit2 = 0.d0
!$omp end workshare

!$omp parallel do private(lp,iptss,iptff,j,l,xi &
!$omp   ,um,tmy,tmz,ii,jj) &
!$omp shared(phtn,pksout,wight,emit2)
   do lp = 1,icpu
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do j = iptss,iptff
         do l = 1,itotal
            xi = phtn(1,j,l)        ! quantum PARAMETER
            tmy = phtn(3,j,l)
            tmz = phtn(6,j,l)
            um = phtn(4,j,l)*pksout ! energy defference
            if(xi.gt.0.001) then
               ii = min(idnint(tmz/(pi)*ang2 + 0.5d0 + ang2),ang)
               jj = min(idnint(tmy/(pi)*ang2 + 0.5d0 + ang2),ang)
               emit2(ii,jj,lp) = emit2(ii,jj,lp) + um*wight(l)
            end if
         end do
      end do
   end do
!$omp end parallel do

!$omp parallel do private(j,i,tm,k) shared(emit2,emitt2)
   do j = 1,ang
      do i = 1,ang
         tm = 0.d0
         do k = 1,icpu,4
            tm = tm + emit2(i,j,k ) + emit2(i,j,k + 1)&
            &+ emit2(i,j,k + 2) + emit2(i,j,k + 3)
         end do
         emitt2(i,j) = tm
      end do
   end do
!$omp end parallel do

!     Summation in MPI processes

   if(kstep.ne.ksmax) return

   call mpi_allreduce(emitt2,emittt2,ang*ang,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

!     End distribute onto emission energy spectum

!     Output photon spectrum data
   const = pin/rin*shot*enum

   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'phtnTe', jobno
      open (angdist_unit,file=fo_name2,form='formatted',status='unknown')
      do j = 1,ang
         do i = 1,ang
            thetaz=(i - 0.5 - int(ang2))/int(ang2)*(pi)
            thetay=(j - 0.5 - int(ang2))/int(ang2)*(pi)
            write(angdist_unit,666) thetaz, thetay, emittt2(i,j)
         end do
      end do
      close(angdist_unit)
   end if

   deallocate(emit2,emitt2,emittt2)

444 format(a,i3.3,'.dat')
666 format(3(e14.4,1x))
   return
end subroutine angdis
!-----------------------------------------------------------------
subroutine output_radiation_spectrum()
!-----------------------------------------------------------------
!  Photon spectra from the stored emission data (phtn).
   use sim_common
   use r_common
   use diagnostic_common, only: photon_his
   implicit none

   if (trim(pusher) == 'stochastic') then
      call photon_his
   else
      call radiation
   end if
   deallocate(phtn)

end subroutine output_radiation_spectrum
end module radiation_common
