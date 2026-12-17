program main
      use sim_common
      use mpi_common
      use r_common
      use setup_common
      use io_common
      use profile_common
      use diagnostic_common
      use radiation_common
      use pusher_common
      use pairs_common
      use omp_lib
      use mpi
      implicit none

      call mpi_init(ierr)
      call mpi_comm_size(mpi_comm_world,nprocs,ierr)
      call mpi_comm_rank(mpi_comm_world,myrank,ierr)  !initialize mpi

!$omp parallel
      threads = omp_get_num_threads()
!$omp end parallel

#ifdef GPU
      ! Verify that GPU offload is actually executing on device, not falling back to host
      if (myrank == 0) then
!$omp target
          if (omp_is_initial_device()) then
              write(*,*) 'WARNING: OpenMP target is running on host (no GPU found or driver missing)'
          else
              write(*,*) 'GPU offload active: each MPI rank targets one GPU device'
          end if
!$omp end target
      end if
#endif

      call welcome

      ! set default parameters
      call set_default_parameters()
      call read_input_parameters()
      call log_unit()

      ! Initialize profiling
      call initialize_profiling()
      call start_init_timer()

      call initialize_simulation()
      call initialize_beam()
      call open_orbit_files()

      call end_init_timer()

      t = -wp*xinit
      call particle_diagnostic(0)   ! initial particles_0/ snapshot
      kstep = 1
      do while(kstep.le.ksmax)

         call start_step_timer()
         call start_compute_timer()

         t = t + dt
         call push_particles     ! pusher selected in input.dat  [GPU kernel]

         call end_compute_timer(kstep)

         call start_io_timer()
         call output_trajectory  ! output sampled electron orbits
         if (trim(pusher) == 'stochastic') call output_photons   ! photons/data.<rank>
         call end_io_timer(kstep)

         ! store emission data for the spectra of the deterministic pushers
         if (calculate_radiation .and. trim(pusher) /= 'stochastic') call outphtn

         call start_io_timer()
         call particle_diagnostic(kstep)
         call end_io_timer(kstep)

         call end_step_timer(kstep)

         kstep = kstep + 1
      enddo
      ! Post-processing checks kstep == ksmax.
      kstep = ksmax

      call close_orbit_files()

      call start_postprocess_timer()
      if (calculate_radiation) call output_radiation_spectrum()
      if (output_pairs) call pairs
      call end_postprocess_timer()

      call output_profiling_summary()

      call deallocate_array()

      call mpi_finalize(ierr)

end program main
