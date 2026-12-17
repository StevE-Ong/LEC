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
!-----------------------------------------------------------------
subroutine particle_diagnostic(steps)
!-----------------------------------------------------------------
!  Particle snapshots particles_<steps>/data.<rank> at step 0, every
!  diagnostic_period steps (0: ksmax/100) and at the last step. The
!  energy histograms, the 2d momentum histogram and the mean-energy
!  evolution (the old dist_fn, dist_fn2d and AveEne files) are made from
!  them by lib/python/plot_particles.py.
   use sim_common
   implicit none
   integer, intent(in) :: steps
   integer :: period

   period = diagnostic_period
   if (period <= 0) period = max(ksmax/100, 1)
   if (steps == 0 .or. mod(steps, period) == 0 .or. steps == ksmax) then
      call output_particles(steps)
   end if

end subroutine particle_diagnostic
!-----------------------------------------------------------------
subroutine output_particles(steps)
!-----------------------------------------------------------------
!  One file per rank, like postPIC's output_particles. Columns:
!  x, y, z [m], px, py, pz [gamma*beta], weight [electrons].
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use mpi
   implicit none
   integer, intent(in) :: steps
   integer :: i, unit_out
   character(len=256) :: dir_path, file_path

   write(dir_path,'(a,i0)') trim(data_file) // 'particles_', steps
   if (myrank == 0) call execute_command_line('mkdir -p "' // trim(dir_path) // '"')
   call mpi_barrier(mpi_comm_world, ierr)

   write(file_path,'(a,a,i0)') trim(dir_path), '/data.', myrank
   open(newunit=unit_out, file=file_path, form='formatted', status='replace')
   write(unit_out,'(a,i0,a,es15.7)') '# step = ', steps, '   t [s] = ', t*rt2
   write(unit_out,'(a)') '# x[m] y[m] z[m] px py pz [gamma*beta] weight[electrons]'
   do i = 1, itotal
      write(unit_out,'(7(es15.7,1x))') re(1,i)*rx, re(2,i)*rx, re(3,i)*rx, &
         re(4,i), re(5,i), re(6,i), wight(i)*enum
   end do
   close(unit_out)

end subroutine output_particles
!-----------------------------------------------------------------
subroutine output_photons
!-----------------------------------------------------------------
!  Stochastic pusher: one row per emitted photon this step, appended to
!  photons/data.<rank> (opened by open_orbit_files). Columns: t [s],
!  x, y, z [m], photon energy [eV], px, py, pz of the emitting electron
!  after the emission [gamma*beta] (the photon moves along it), chi,
!  weight [electrons]. Also bins the photon energies per rank into
!  emitt3, the input of the Bethe-Heitler pairs routine.
   use sim_common
   use r_common
   use out_common
   implicit none
   integer :: i, k
   real(dp) :: dene

   dene = em/emitgrid
   do i = 1, itotal
      if (re(9,i) > 0.d0) then
         write(photon_unit,'(10(es15.7,1x))') t*rt2, re(1,i)*rx, re(2,i)*rx, &
            re(3,i)*rx, re(9,i)*0.511d6, re(4,i), re(5,i), re(6,i), &
            re(10,i), wight(i)*enum
         if (allocated(emitt3)) then
            k = min(max(idnint(re(9,i)/dene + 0.5d0), 1), emitgrid)
            emitt3(k) = emitt3(k) + wight(i)
         end if
      end if
   end do

end subroutine output_photons
end module diagnostic_common
