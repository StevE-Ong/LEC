program main
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use p_common
   use io_common
   use setup_common
   use pusher_common
   use radiation_common
   use pairs_common
   use diagnostic_common
   use mpi
   implicit none

   call system_clock(tmall0)
   call mpi_init(ierr)
   call mpi_comm_size(mpi_comm_world, nprocs, ierr)
   call mpi_comm_rank(mpi_comm_world, myrank, ierr)

   tmove = 0 ; tcurr = 0 ; trdct = 0
   tmall = 0 ; tinit = 0

   pi = 4.d0*datan(1.d0)
   pi2 = pi*2.d0

   call set_default_parameters
   call read_input_parameters

   write(output_unit,*) "Check OpenMP"
!$omp parallel
   threads = omp_get_num_threads()
!$omp end parallel
   write(output_unit,*) "total number of threads=", threads

   call welcome
   call setprm

   call system_clock(tinit0)
   call setbeam
   call open_orbit_files
   call system_clock(tinit)
   tinit = tinit - tinit0

   ! time loop
   t = -wp*xinit
   do kstep = 1, ksmax
      t = t + dt
      call system_clock(tmove0)

      select case (trim(pusher))
      case ('lorentz')
         call lorentz
      case ('sokolov')
         call sokolov
      case ('landau_lifshitz')
         call landau_lifshitz
      case ('stochastic')
         call qedemmit
      end select

      call outorbit
      call system_clock(tmove1)
      tmove = tmove + (tmove1 - tmove0)

      if (calculate_radiation) call outphtn

      if (alpha > 0.d0) then
         if (mod(kstep, ksout) == 0) call avgene
         if (kstep == ksmax) then
            call histogram
            call histogram2d
         end if
      end if

      if (mod(kstep, 1000) == 0 .and. myrank == 0) &
         write(*,*) "Iteration =", kstep, "; Time step =", rt*kstep
   end do
   ! Post-processing below tests kstep == ksmax (the do variable is ksmax+1 here).
   kstep = ksmax

   call close_orbit_files
   deallocate(re, rh)

   if (calculate_radiation) then
      if (trim(pusher) == 'stochastic') then
         call photon_his
      else
         call radiation
      end if
      deallocate(phtn)
   end if

   if (outpairs == 1) call pairs

   deallocate(wight0, wight)

   call system_clock(tmall, t_rate, t_max)
   tmall = tmall - tmall0
   write(output_unit,*) "all      :", dble(tmall)/dble(t_rate)
   write(output_unit,*) "initc    :", dble(tinit)/dble(t_rate)
   write(output_unit,*) "pmove    :", dble(tmove)/dble(t_rate)
   write(output_unit,*) "rad      :", dble(tcurr)/dble(t_rate)
   write(output_unit,*) "reduction(rad):", dble(trdct)/dble(t_rate)
   write(output_unit,*) "others   :", dble(tmall - tinit - tmove - tcurr - trdct)/dble(t_rate)
   close(output_unit)
   call mpi_finalize(ierr)

   if (myrank == 0) write(*,*) "Final runtime =", tmall/t_rate, "seconds"

end program main
