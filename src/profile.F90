module profile_common
   use constants_common
   use mpi_common
   use io_common
   use mpi
   implicit none

   ! Timing variables
   real(dp) :: total_start_time, total_end_time
   real(dp) :: step_start_time
   real(dp) :: comm_start_time
   real(dp) :: compute_start_time
   real(dp) :: init_start_time
   real(dp) :: io_start_time
   real(dp) :: postprocess_start_time

   ! Accumulated times. Unlike postPIC, no per-step arrays are kept:
   ! max_steps is typically 1e7, which would cost ~320 MB.
   real(dp) :: total_compute_time = 0.0_dp
   real(dp) :: total_comm_time = 0.0_dp
   real(dp) :: total_io_time = 0.0_dp
   real(dp) :: total_init_time = 0.0_dp
   real(dp) :: total_step_time = 0.0_dp
   real(dp) :: total_postprocess_time = 0.0_dp

   ! Profiling flags
   logical :: profiling_enabled = .true.

contains

   subroutine initialize_profiling()
      ! Initialize profiling system
      implicit none

      if (.not. profiling_enabled) return

      total_start_time = mpi_wtime()

      if (myrank == 0) write(*,*) 'Profiling system initialized.'
   end subroutine initialize_profiling

   subroutine start_step_timer()
      ! Start timing for a simulation step
      implicit none

      if (.not. profiling_enabled) return

      step_start_time = mpi_wtime()
   end subroutine start_step_timer

   subroutine end_step_timer(steps)
      ! End timing for a simulation step. Every 5 % of max_steps, report the
      ! iteration, the simulated time (steps x time step) and the wall time
      ! to the screen and to LEC.log.
      use sim_common, only: ksmax, rt
      implicit none
      integer, intent(in) :: steps
      integer :: stride

      if (.not. profiling_enabled) return

      total_step_time = total_step_time + (mpi_wtime() - step_start_time)

      stride = max(1, ksmax/20)
      if (myrank == 0 .and. mod(steps, stride) == 0) then
         write(*,444) nint(100.0_dp*steps/ksmax), steps, rt*steps, &
            mpi_wtime() - total_start_time
         write(log_file_unit,444) nint(100.0_dp*steps/ksmax), steps, rt*steps, &
            mpi_wtime() - total_start_time
      end if
444   format(i3,' % | iteration =',i10,' | time =',es12.4,' s | elapsed =',f10.2,' s')
   end subroutine end_step_timer

   subroutine start_init_timer()
      ! Start timing for initialization
      implicit none

      if (.not. profiling_enabled) return

      init_start_time = mpi_wtime()
   end subroutine start_init_timer

   subroutine end_init_timer()
      ! End timing for initialization
      implicit none

      if (.not. profiling_enabled) return

      total_init_time = mpi_wtime() - init_start_time

      if (myrank == 0) then
         write(*,'(a20,f12.4,a5)') 'Initialization time:', total_init_time*1e3_dp, ' msec'
         write(log_file_unit,'(a20,f12.4,a5)') 'Initialization time:', total_init_time*1e3_dp, ' msec'
      end if
   end subroutine end_init_timer

   subroutine start_compute_timer()
      ! Start timing for computation
      implicit none

      if (.not. profiling_enabled) return

      compute_start_time = mpi_wtime()
   end subroutine start_compute_timer

   subroutine end_compute_timer(steps)
      ! End timing for computation
      implicit none
      integer, intent(in) :: steps

      if (.not. profiling_enabled) return

      total_compute_time = total_compute_time + (mpi_wtime() - compute_start_time)
   end subroutine end_compute_timer

   subroutine start_comm_timer()
      ! Start timing for MPI communication
      implicit none

      if (.not. profiling_enabled) return

      comm_start_time = mpi_wtime()
   end subroutine start_comm_timer

   subroutine end_comm_timer(steps)
      ! End timing for MPI communication
      implicit none
      integer, intent(in) :: steps

      if (.not. profiling_enabled) return

      total_comm_time = total_comm_time + (mpi_wtime() - comm_start_time)
   end subroutine end_comm_timer

   subroutine start_io_timer()
      ! Start timing for I/O operations
      implicit none

      if (.not. profiling_enabled) return

      io_start_time = mpi_wtime()
   end subroutine start_io_timer

   subroutine end_io_timer(steps)
      ! End timing for I/O operations
      implicit none
      integer, intent(in) :: steps

      if (.not. profiling_enabled) return

      total_io_time = total_io_time + (mpi_wtime() - io_start_time)
   end subroutine end_io_timer

   subroutine start_postprocess_timer()
      ! Start timing for post-processing (spectra, pairs)
      implicit none

      if (.not. profiling_enabled) return

      postprocess_start_time = mpi_wtime()
   end subroutine start_postprocess_timer

   subroutine end_postprocess_timer()
      ! End timing for post-processing
      implicit none

      if (.not. profiling_enabled) return

      total_postprocess_time = total_postprocess_time + (mpi_wtime() - postprocess_start_time)
   end subroutine end_postprocess_timer

   subroutine calculate_performance_metrics(steps)
      ! Calculate and write performance metrics to the run log
      implicit none
      integer, intent(in) :: steps
      real(dp) :: avg_step_time, avg_compute_time, avg_io_time
      real(dp) :: total_time, compute_efficiency, comm_efficiency

      if (.not. profiling_enabled .or. steps == 0) return

      total_end_time = mpi_wtime()
      total_time = total_end_time - total_start_time

      ! Calculate averages
      avg_step_time = total_step_time / real(steps, dp)
      avg_compute_time = total_compute_time / real(steps, dp)
      avg_io_time = total_io_time / real(steps, dp)

      ! Calculate efficiency metrics
      compute_efficiency = total_compute_time / total_time * 100.0_dp
      comm_efficiency = total_comm_time / total_time * 100.0_dp

      if (myrank == 0) then
         write(log_file_unit,*) ''
         write(log_file_unit,*) '=============== PERFORMANCE SUMMARY ==============='
         write(log_file_unit,100) ' Total runtime', total_time, 'sec'
         write(log_file_unit,100) ' Initialization time', total_init_time, 'sec'
         write(log_file_unit,100) ' Average step time', avg_step_time, 'sec'
         write(log_file_unit,100) ' Average compute time', avg_compute_time, 'sec'
         write(log_file_unit,100) ' Average I/O time', avg_io_time, 'sec'
         write(log_file_unit,100) ' Post-processing time', total_postprocess_time, 'sec'
         write(log_file_unit,100) ' Total comm time', total_comm_time, 'sec'
         write(log_file_unit,101) ' Compute efficiency', compute_efficiency, ' %'
         write(log_file_unit,101) ' Communication overhead', comm_efficiency, ' %'
         write(log_file_unit,*) '=================================================='
         write(*,*) ' '
         write(*,100) 'calculation simulation time', total_time, 'sec'
         write(*,*) ' '
      end if
100   format(a27,' = ',e10.2,a4)
101   format(a27,' = ',f10.2,a4)
   end subroutine calculate_performance_metrics

   subroutine output_profiling_summary()
      ! Output profiling results
      use sim_common, only: ksmax
      implicit none

      if (.not. profiling_enabled) return

      call calculate_performance_metrics(ksmax)
   end subroutine output_profiling_summary

end module profile_common
