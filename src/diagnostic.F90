module diagnostic_common
   use profile_common
   use io_common
   use constants_common
   use mpi
   implicit none
contains
!-----------------------
subroutine outphtn
!-----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use omp_lib
   use mpi
   implicit none
   integer :: i,j
   real(dp) :: tty,ttz

   if(mod(kstep,ksoutp).eq.0) then
      j = kstep/ksoutp
      if(j.le.1000000) then
         do i = 1,itotal
            vx = re(4,i)
            vy = re(5,i)
            vz = re(6,i)
            ff = re(7,i)
            ttt = re(9,i)
            xi = re(10,i)
            ene = re(11,i)
            tty = dsqrt(vx**2 + vy**2)
            tmy = acos(vx*(-1.d0)/tty)
            if(vy.lt.0.d0) tmy = (-1.d0)*tmy
            ttz = dsqrt(vx**2 + vz**2)
            tmz = acos(vx*(-1.d0)/ttz)
            if(vz.lt.0.d0) tmz=(-1.d0)*tmz   ! direction angleZ
            phtn(1,j,i) = xi
            phtn(2,j,i) = ene
            phtn(3,j,i) = tmy
            phtn(4,j,i) = ttt
            phtn(5,j,i) = ff
            phtn(6,j,i) = tmz
         end do
      end if
   end if
   return
end subroutine outphtn
!------------------------
subroutine output_trajectory
!------------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use mpi
   implicit none
   integer :: i,k

   if(mod(kstep,ksout).eq.0) then
      do i = 1,sample_per_proc
         k = ne_sample(i)
         vx = re(4,k)
         vy = re(5,k)
         vz = re(6,k)
         ene = dsqrt(1.d0 + vx**2 + vy**2 + vz**2)
         write(trajectory_unit(i),666) t*rt2, re(1,k)*rx, re(2,k)*rx, re(3,k)*rx& !t, x, y, z
         &,re(4,k), re(5,k), (ene)*0.511d6, xi !px, py, K.E, Xi
      end do
   end if
666 format(11(e16.6,1x))
   return
end subroutine output_trajectory
!----------------------
subroutine avgene
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,l,itotal0
   integer :: num_p,num_n,num_pp,num_nn
   integer,dimension(icpu) :: num_pos, num_neg
   real(dp) :: sig_neg,sig_pos&
   &,sige_pos,sige_neg,sss
   real(dp),dimension(icpu) :: se,se_pos,se_neg

   se = 0.d0
   itotal0 = int(itotal/icpu + 1)
   do lp = 1,icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do l = iptss,iptff
         vx = re(4,l)
         vy = re(5,l)
         vz = re(6,l)
         gamm = sqrt(1.d0 + vx*vx + vy*vy + vz*vz)
         se(lp) = se(lp) + gamm
      end do
   end do

   gamm = 0.d0
   do lp = 1,icpu,4
      gamm = gamm + se(lp) + se(lp + 1)&
      &+ se(lp + 2) + se(lp + 3)
   end do

   ekk = 0.d0

   call mpi_allreduce(gamm,ekk,1,mpi_real8,mpi_sum&
   &,mpi_comm_world ,ierr)

   ekk = ekk/(itotal*nprocs)

   se_neg = 0.d0 ; se_pos = 0.d0
   num_pos = 0 ; num_neg = 0
   do lp = 1, icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do l = iptss,iptff
         vx  = re(4,l)
         vy  = re(5,l)
         vz  = re(6,l)
         gamm = dsqrt(1.d0 + vx*vx + vy*vy + vz*vz)
         sss = gamm - ekk
         if(sss.lt.0.d0) then
            se_neg(lp) = se_neg(lp) + abs(sss)
            num_neg(lp) = num_neg(lp) + 1
         else
            se_pos(lp) = se_pos(lp) + abs(sss)
            num_pos(lp) = num_pos(lp) + 1
         end if
      end do
   end do

   sig_pos = 0.d0 ; sig_neg = 0.d0
   num_p = 0 ; num_n = 0
   do lp = 1,icpu,4
      sig_pos = sig_pos + se_pos(lp)  + se_pos(lp + 1)&
      &+ se_pos(lp + 2) + se_pos(lp + 3)
      sig_neg = sig_neg + se_neg(lp)  + se_neg(lp + 1)&
      &+ se_neg(lp + 2) + se_neg(lp + 3)
      num_p = num_p + num_pos(lp) + num_pos(lp + 1)&
      &+ num_pos(lp + 2) + num_pos(lp + 3)
      num_n = num_n + num_neg(lp) + num_neg(lp + 1)&
      &+ num_neg(lp + 2) + num_neg(lp + 3)
   end do

   sige_pos = 0.d0 ; sige_neg = 0.d0
   num_pp = 0 ; num_nn = 0
   call mpi_allreduce(sig_pos,sige_pos,1,mpi_real8,mpi_sum&
   &,mpi_comm_world,ierr)
   call mpi_allreduce(sig_neg,sige_neg,1,mpi_real8,mpi_sum&
   &,mpi_comm_world,ierr)
   call mpi_allreduce(num_p,num_pp,1,mpi_integer,mpi_sum&
   &,mpi_comm_world,ierr)
   call mpi_allreduce(num_n,num_nn,1,mpi_integer,mpi_sum&
   &,mpi_comm_world,ierr)

   sige_pos = sige_pos/num_pp
   sige_neg = sige_neg/num_nn

   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'AveEne', jobno
      open (avgene_unit,file=fo_name2,form='formatted',status='unknown')
      write(avgene_unit,666) t*rt2, ekk*0.511d6&
      &, (ekk + sige_pos)*0.511d6&
      &, (ekk - sige_neg)*0.511d6
   end if

444 format(a,i3.3,'.dat')
666 format(11(e16.6,1x))
   return
end subroutine avgene
!-------------------------
subroutine histogram
!-------------------------
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,k,itotal0
   integer :: enegrid
   real(dp) :: b4,b5,b6,enediv,aa,sigma,ffsum
   real(dp),dimension(:),allocatable :: his,his_sum

   enegrid = 256
   allocate(his(enegrid))
   allocate(his_sum(enegrid))

   sigma = max(sigmax,sigmay,sigmaz)
!$omp workshare
   enediv = 1/em
   his = 0.d0
   his_sum = 0.d0
!$omp end workshare

   itotal0 = int(itotal/icpu) + 1
!$omp do
   do lp = 1,icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do k = iptss,iptff      ! particle loop
         b4 = re(4,k) ; b5 = re(5,k) ; b6 = re(6,k)
         ene = dsqrt(1.d0 + b4**2 + b5**2 + b6**2) - 1.d0
         i = max(idnint(ene*enediv*enegrid),1)
         i = min(enegrid,i)
         his(i) = his(i) + wight(k)
      end do
   end do
!$omp end do

   ff = 0.d0
   do i = 1,enegrid
      ff = ff + his(i)
   end do

   call mpi_allreduce(his,his_sum,enegrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(ff,ffsum,1,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   const = (bin/0.511d6)/(em/enegrid)
   if(myrank.eq.0) then

      write(fo_name2,444) trim(data_file)//'dist_fn'&
      &, kstep/100000, jobno
      open (hist_unit,file = fo_name2,form='formatted',status='unknown')
      do i = 1,enegrid
         write(hist_unit,666) i/(enegrid*enediv)*0.511d6&
         &, his_sum(i)
      end do
      close(hist_unit)
   end if

   if(kstep.eq.0) write(log_file_unit,*) 'Total init. particle', ffsum
   if(kstep.eq.ksmax) write(log_file_unit,*) 'Total final. particle', ffsum
   deallocate(his,his_sum)

444 format(a,i4.4,i4.4,'.dat')
666 format(2(e14.4,1x))
   return
end subroutine histogram
!--------------------------
subroutine photon_his
!--------------------------
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,l,lall
   real(dp) :: b4,b5,b6,enediv,aa,sigma

   allocate(emit3(emitgrid,icpu))
   allocate(emitt3(emitgrid))
   allocate(emittt(emitgrid))


!$omp workshare
   lall = int(ksmax/icpu)
   emit3 = 0.d0
   emitt3 = 0.d0
   eneh = 1.d0*em
   ened = eneh/emitgrid
!$omp end workshare

!$omp do
   do lp = 1,icpu               ! parallelization loop
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do j = iptss,iptff             ! timestep loop
         do l = 1,itotal              ! particle loop
            ene = phtn(4,j,l)
            i = max(idnint(ene/ened + 0.5d0),1)
            i = min(emitgrid,i)
            emit3(i,lp) = emit3(i,lp) + wight(l)
         end do
      end do
   end do
!$omp end do

   do i = 1,emitgrid
      ff = 0.d0
      do k = 1,icpu
         ff = ff + emit3(i,k)
      end do
      emitt3(i) = ff
   end do


   call start_comm_timer()

   emittt = 0.d0
   call mpi_allreduce(emitt3,emittt,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   call end_comm_timer(kstep)

   const = pin/(ened)*enum
   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'dist_ph', jobno
      open (pair_unit,file=fo_name2,form='formatted',status='unknown')
      do i = 1,emitgrid
         ene0 = (i - 0.5d0)*ened
         write(pair_unit,*) ene0*0.511d6, emittt(i)*const
      end do
      close(pair_unit)
   end if
   deallocate(emit3,emittt)
444 format(a,i4.4,'.dat')
   return
end subroutine photon_his
!---------------------------
subroutine histogram2d
!---------------------------
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,itotal0
   integer :: grid1, grid2
   real(dp) :: b1,b4,b5,b6,momdiv1,momdiv2,aa
   real(dp),dimension(:,:),allocatable :: his,his_sum

   grid1 = 64
   grid2 = 64
   allocate(his(grid1,grid2))
   allocate(his_sum(grid1,grid2))

   vx = dsqrt((em + 1.d0)**2-1.d0)
!$omp workshare
   momdiv1 = 1.d0/(0.15*vx)
   momdiv2 = momdiv1
   his = 0.d0
!$omp end workshare

   itotal0 = int(itotal/icpu + 1)
!$omp do
   do lp = 1,icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do k = iptss,iptff      ! particle loop
         b4 = re(4,k) ; b5=re(5,k) ; b6 = re(6,k)
         b5 = -1.d0*b4*dsin(inc_ang) + b5*dcos(inc_ang)
         i = max(idnint(b5*momdiv1*32.d0) + 32,1)
         j = max(idnint(b6*momdiv2*32.d0) + 32,1)
         i = min(grid1,i)
         j = min(grid2,j)
         his(i,j) = his(i,j) + wight(k)
      end do
   end do
!$omp end do

   his_sum = 0.d0
   call mpi_allreduce(his,his_sum,grid1*grid2,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'dist_fn2d'&
      &, kstep/100000, jobno
      open (hist2d_unit,file=fo_name2,form='formatted',status='unknown')

      do i = 1,grid1
         do j = 1,grid2
            write(hist2d_unit,666) (i - 32)/(32*momdiv1)&   !py
            &, (j - 32)/(32*momdiv2)&   !pz
            &, his_sum(i,j)
         end do
      end do

      close(hist2d_unit)
   end if

   deallocate(his,his_sum)
444 format(a,i4.4,i4.4,'.dat')
666 format(3(e14.4,1x))
   return
end subroutine histogram2d
!-----------------------------------------------------------------
subroutine particle_diagnostic(steps)
!-----------------------------------------------------------------
!  Electron-bunch diagnostics: average energy every ksout steps,
!  energy and momentum histograms at the last step.
   use sim_common
   implicit none
   integer, intent(in) :: steps

   if (alpha <= 0.d0) return

   if (mod(steps, ksout) == 0) call avgene
   if (steps == ksmax) then
      call histogram
      call histogram2d
   end if

end subroutine particle_diagnostic
end module diagnostic_common
