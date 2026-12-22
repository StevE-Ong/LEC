module io_common
   use constants_common
   implicit none
   ! Named I/O unit numbers.
   ! Trajectory files trajectory<i>/data.<node> get units from newunit=
   ! (trajectory_unit(i), i = 1..sample_per_proc).
   integer, parameter :: input_unit      = 8   ! input.dat
   integer, parameter :: log_file_unit   = 9   ! LEC.log run log (rank 0)
   integer, parameter :: phtne_unit      = 19  ! photon spectrum
   integer, parameter :: angdist_unit    = 21  ! angular distribution
   integer, parameter :: loadfile_unit   = 33  ! load_particle.dat
   integer, parameter :: datadir_unit    = 41  ! USE_DATA_DIRECTORY file
   integer, parameter :: table_unit      = 96  ! TABLE/qed_table.dat
   integer, dimension(:), allocatable :: trajectory_unit
   integer :: photon_unit = -1   ! photons/data.<node> (stochastic pusher, node root)
contains
!-----------------------------------------------------------------
subroutine set_default_parameters
!-----------------------------------------------------------------
!  Defaults: an empty input.dat reproduces Data/input.dat.
   use sim_common
   use out_common
   implicit none
   jobno   = 1
   ksmax   = 10000000
   sample_per_proc = 7
   diagnostic_period = 0     ! particle snapshots; 0 = ksmax/100
   div     = 64.0_dp
   div2    = 40.0_dp
   sl      = 1.0e21_dp          ! laser intensity        [W/cm2]
   ev      = 100.0e6_dp          ! electron kinetic energy [eV]
   pw      = 1.0e-6_dp          ! laser wavelength        [m]
   tfwhm   = 98.12e-15_dp        ! pulse duration, FWHM of intensity [s]
   spfwhm  = 2.355e-6_dp         ! spot size, FWHM diameter of intensity [m]
   load_particle_profile = 'single'
   particle_sample = 10000     ! macro-particles (all ranks)
   alpha   = 1.0e-6_dp         ! rms beam size (gaussian) [m]
   temperature = 0.0_dp        ! maxwellian slope        [eV]
   enum    = 1.0_dp            ! electrons per shot
   bin     = 1.0e6_dp            ! spectrum energy bin     [eV]
   shot    = 1
   inc_ang = 0.0_dp            ! incident angle     [degree]
   xinit   = 2.0_dp
   rmass   = 1.0_dp
   sigmax  = 0.01_dp
   sigmay  = 0.01_dp
   sigmaz  = 0.1_dp
   pusher  = 'sokolov'
   enable_qed = .true.
   polarization = 'linear'   ! linear or circular
   laser_pulse = 'wavepacket' ! wavepacket, gaussian_beam or paraxial (5th order)
   calculate_radiation = .true.
   loadseed = 33587
   qedseed = 0
end subroutine set_default_parameters
!-----------------------------------------------------------------
subroutine read_input_parameters
!-----------------------------------------------------------------
!  Reads the run directory (USE_DATA_DIRECTORY file or stdin),
!  parses input.dat as "key = value" lines (# comments) and validates
!  the result. The run log is opened by log_unit (setup_common).
   use sim_common
   use mpi_common
   use out_common
   use mpi
   implicit none
   character(len=512) :: line
   character(len=100) :: keyword, value_str
   integer :: ios, i

   if (myrank == 0) then
      open(unit=datadir_unit, status='old', file=trim(data_dir_file), iostat=ierr)
      if (ierr == 0) then
         read(datadir_unit,'(a)') data_dir
         close(datadir_unit)
         write(*,*) 'Using data directory "' // trim(data_dir) // '"'
      else
         write(*,*) 'Specify output directory'
         read(*,'(a)') data_dir
      end if
   end if

   call mpi_bcast(data_dir, len(data_dir), mpi_character, 0, mpi_comm_world, ierr)

   input_file = trim(adjustl(data_dir)) // '/' // trim(adjustl(filename))
   data_file  = trim(adjustl(data_dir)) // '/'

   inquire(file=input_file, exist=exists)
   if (.not. exists) then
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Input deck file "' // trim(input_file) // '" Does not exist.'
         write(*,*) 'Create the file and rerun the code.'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if

   if (myrank == 0) write(*,*) 'Output directory: ', trim(data_file)

   open(input_unit, status='old', file=trim(input_file), form='formatted')
   do
      read(input_unit,'(a)',iostat=ios) line
      if (ios /= 0) exit
      do i = 1, len_trim(line)   ! tabs and carriage returns count as blanks
         if (line(i:i) == achar(9) .or. line(i:i) == achar(13)) line(i:i) = ' '
      end do
      if (len_trim(line) == 0) cycle
      line = adjustl(line)
      if (line(1:1) == '#') cycle
      if (line(1:1) == '&') then
         if (myrank == 0) then
            write(*,*) '*** ERROR ***'
            write(*,*) 'input.dat still uses the old NAMELIST format.'
            write(*,*) 'Convert it with:'
            write(*,*) '  etc/convert_namelist_input.py old.dat input.dat'
         end if
         call mpi_abort(mpi_comm_world, 1, ierr)
      end if
      call parse_input_line(line, keyword, value_str)
      if (len_trim(keyword) == 0) then
         if (myrank == 0) then
            write(*,*) '*** ERROR ***'
            write(*,*) 'Line without "key = value" in input.dat:'
            write(*,*) '  ', trim(line)
         end if
         call mpi_abort(mpi_comm_world, 1, ierr)
      end if
      call assign_parameter(keyword, value_str)
   end do
   close(input_unit)

   call check_parameters

   jobno = jobno + myrank

   if (myrank == 0) write(*,*) 'Input parameters read successfully'
end subroutine read_input_parameters
!-----------------------------------------------------------------
subroutine parse_input_line(line, keyword, value_str)
!-----------------------------------------------------------------
!  Splits "key = value  # comment". The key is blank if there is no "=".
   character(len=*), intent(in)  :: line
   character(len=*), intent(out) :: keyword, value_str
   integer :: eq_pos, line_end

   line_end = index(line, '#') - 1
   if (line_end < 0) line_end = len(line)
   eq_pos = index(line(1:line_end), '=')
   if (eq_pos > 0) then
      keyword   = adjustl(line(1:eq_pos - 1))
      value_str = adjustl(line(eq_pos + 1:line_end))
   else
      keyword   = ''
      value_str = ''
   end if
end subroutine parse_input_line
!-----------------------------------------------------------------
subroutine assign_parameter(keyword, value_str)
!-----------------------------------------------------------------
!  Keys and text values are case-insensitive. Only the key names below
!  and the listed text values are accepted; anything else stops the run
!  (old NAMELIST decks: convert with etc/convert_namelist_input.py).
   use sim_common
   use mpi_common
   use out_common
   use mpi
   implicit none
   character(len=*), intent(in) :: keyword, value_str
   character(len=32) :: word
   integer :: ios

   word = ' '
   read(value_str,*,iostat=ios) word
   word = to_lower(word)

   select case (to_lower(trim(keyword)))
   case ('job_number')
      call read_integer(keyword, value_str, jobno)
   case ('sample_per_proc')
      call read_integer(keyword, value_str, sample_per_proc)
   case ('diagnostic_period')
      call read_integer(keyword, value_str, diagnostic_period)
   case ('max_steps')
      call read_integer(keyword, value_str, ksmax)
   case ('div')
      call read_real(keyword, value_str, div)
   case ('div2')
      call read_real(keyword, value_str, div2)
   case ('laser_intensity')
      call read_real(keyword, value_str, sl)
   case ('electron_energy')
      call read_real(keyword, value_str, ev)
   case ('laser_wavelength')
      call read_real(keyword, value_str, pw)
   case ('pulse_duration')
      call read_real(keyword, value_str, tfwhm)
   case ('spot_fwhm')
      call read_real(keyword, value_str, spfwhm)
   case ('load_particle_profile')
      select case (trim(word))
      case ('single')       ; load_particle_profile = 'single'
      case ('gaussian')     ; load_particle_profile = 'gaussian'
      case ('uniform')      ; load_particle_profile = 'uniform'
      case ('maxwellian')   ; load_particle_profile = 'maxwellian'
      case ('distribution') ; load_particle_profile = 'distribution'
      case default
         call invalid_value(keyword, value_str, 'single, gaussian, uniform, maxwellian or distribution')
      end select
   case ('particle_sample')
      call read_integer(keyword, value_str, particle_sample)
   case ('temperature')
      call read_real(keyword, value_str, temperature)
   case ('beam_size')
      call read_real(keyword, value_str, alpha)
   case ('electron_number')
      call read_real(keyword, value_str, enum)
   case ('energy_bin')
      call read_real(keyword, value_str, bin)
   case ('num_shots')
      call read_integer(keyword, value_str, shot)
   case ('incident_angle')
      call read_real(keyword, value_str, inc_ang)
   case ('initial_position')
      call read_real(keyword, value_str, xinit)
   case ('mass_ratio')
      call read_real(keyword, value_str, rmass)
   case ('beam_sigma_x')
      call read_real(keyword, value_str, sigmax)
   case ('beam_sigma_y')
      call read_real(keyword, value_str, sigmay)
   case ('beam_sigma_z')
      call read_real(keyword, value_str, sigmaz)
   case ('pusher')
      select case (trim(word))
      case ('lorentz')         ; pusher = 'lorentz'
      case ('sokolov')         ; pusher = 'sokolov'
      case ('landau_lifshitz') ; pusher = 'landau_lifshitz'
      case ('stochastic')      ; pusher = 'stochastic'
      case default
         call invalid_value(keyword, value_str, 'Lorentz, Sokolov, Landau_Lifshitz or Stochastic')
      end select
   case ('enable_qed')
      enable_qed = parse_logical(keyword, value_str)
   case ('polarization')
      select case (trim(word))
      case ('linear')   ; polarization = 'linear'
      case ('circular') ; polarization = 'circular'
      case default
         call invalid_value(keyword, value_str, 'linear or circular')
      end select
   case ('laser_pulse')
      select case (trim(word))
      case ('wavepacket')    ; laser_pulse = 'wavepacket'
      case ('gaussian_beam') ; laser_pulse = 'gaussian_beam'
      case ('paraxial')      ; laser_pulse = 'paraxial'
      case default
         call invalid_value(keyword, value_str, 'wavepacket, gaussian_beam or paraxial')
      end select
   case ('calculate_radiation')
      calculate_radiation = parse_logical(keyword, value_str)
   case ('load_seed')
      call read_integer(keyword, value_str, loadseed)
   case ('qed_seed')
      call read_integer(keyword, value_str, qedseed)
   case default
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Unknown parameter "', trim(keyword), '" in input.dat.'
         write(*,*) 'See docs/source/running.rst for the parameter names.'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end select
end subroutine assign_parameter
!-----------------------------------------------------------------
subroutine read_real(keyword, value_str, x)
!-----------------------------------------------------------------
!  Reads one real number; stops the run if value_str is anything else.
   implicit none
   character(len=*), intent(in) :: keyword, value_str
   real(dp), intent(inout) :: x
   integer :: ios

   ios = verify(trim(value_str), '0123456789+-.eEdD')
   if (len_trim(value_str) == 0) ios = 1
   if (ios == 0) read(value_str,*,iostat=ios) x
   if (ios /= 0) call invalid_value(keyword, value_str, 'one number, e.g. 1.0d21')
end subroutine read_real
!-----------------------------------------------------------------
subroutine read_integer(keyword, value_str, n)
!-----------------------------------------------------------------
!  Reads one integer; stops the run if value_str is anything else.
   implicit none
   character(len=*), intent(in) :: keyword, value_str
   integer, intent(inout) :: n
   integer :: ios

   ios = verify(trim(value_str), '0123456789+-')
   if (len_trim(value_str) == 0) ios = 1
   if (ios == 0) read(value_str,*,iostat=ios) n
   if (ios /= 0) call invalid_value(keyword, value_str, 'one integer, e.g. 1000000')
end subroutine read_integer
!-----------------------------------------------------------------
subroutine invalid_value(keyword, value_str, allowed)
!-----------------------------------------------------------------
!  Stops the run on a value that is not allowed for the key.
   use mpi_common, only: myrank, ierr
   use mpi
   implicit none
   character(len=*), intent(in) :: keyword, value_str, allowed
   if (myrank == 0) then
      write(*,*) '*** ERROR ***'
      write(*,*) 'Invalid value "', trim(value_str), '" for ', trim(keyword), &
         '. Use ', allowed, '.'
   end if
   call mpi_abort(mpi_comm_world, 1, ierr)
end subroutine invalid_value
!-----------------------------------------------------------------
subroutine check_parameters
!-----------------------------------------------------------------
   use sim_common
   use mpi_common
   use mpi
   implicit none
   if (sample_per_proc < 1) then
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'sample_per_proc must be at least 1'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if
   if (diagnostic_period < 0) then
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'diagnostic_period must be >= 0 (0 = max_steps/100)'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if
   if (trim(load_particle_profile) /= 'single' .and. particle_sample < nprocs) then
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'particle_sample must be at least the number of MPI ranks'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if
   if (trim(load_particle_profile) == 'maxwellian' .and. temperature <= 0.0_dp) then
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'load_particle_profile = maxwellian needs a positive temperature [eV]'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if
end subroutine check_parameters
!-----------------------------------------------------------------
subroutine echo_parameters
!-----------------------------------------------------------------
!  Echo the resolved parameter set into the run log (LEC.log).
   use sim_common
   use out_common
   implicit none
#ifdef SINGLE_PRECISION
   write(log_file_unit,*) 'Precision: single (real(4), built with PRECISION=single)'
#else
   write(log_file_unit,*) 'Precision: double (real(8))'
#endif
   write(log_file_unit,*) 'Resolved input parameters:'
   write(log_file_unit,100) 'job_number', jobno
   write(log_file_unit,100) 'max_steps', ksmax
   write(log_file_unit,100) 'sample_per_proc', sample_per_proc
   write(log_file_unit,100) 'diagnostic_period', diagnostic_period
   write(log_file_unit,101) 'div', div
   write(log_file_unit,101) 'div2', div2
   write(log_file_unit,101) 'laser_intensity', sl
   write(log_file_unit,101) 'electron_energy', ev
   write(log_file_unit,101) 'laser_wavelength', pw
   write(log_file_unit,101) 'pulse_duration', tfwhm
   write(log_file_unit,101) 'spot_fwhm', spfwhm
   write(log_file_unit,103) 'load_particle_profile', trim(load_particle_profile)
   write(log_file_unit,100) 'particle_sample', particle_sample
   write(log_file_unit,101) 'beam_size', alpha
   write(log_file_unit,101) 'temperature', temperature
   write(log_file_unit,101) 'electron_number', enum
   write(log_file_unit,101) 'energy_bin', bin
   write(log_file_unit,100) 'num_shots', shot
   write(log_file_unit,101) 'incident_angle', inc_ang
   write(log_file_unit,101) 'initial_position', xinit
   write(log_file_unit,101) 'mass_ratio', rmass
   write(log_file_unit,101) 'beam_sigma_x', sigmax
   write(log_file_unit,101) 'beam_sigma_y', sigmay
   write(log_file_unit,101) 'beam_sigma_z', sigmaz
   write(log_file_unit,103) 'pusher', trim(pusher)
   write(log_file_unit,102) 'enable_qed', enable_qed
   write(log_file_unit,103) 'polarization', trim(polarization)
   write(log_file_unit,103) 'laser_pulse', trim(laser_pulse)
   write(log_file_unit,102) 'calculate_radiation', calculate_radiation
   write(log_file_unit,100) 'load_seed', loadseed
   write(log_file_unit,100) 'qed_seed', qedseed
100 format(1x,a21,' = ',i12)
101 format(1x,a21,' = ',es12.4)
102 format(1x,a21,' = ',l12)
103 format(1x,a21,' = ',a)
end subroutine echo_parameters
!-----------------------------------------------------------------
subroutine open_orbit_files
!-----------------------------------------------------------------
!  trajectory<i>/data.<node> for the sampled particles i = 1..sample_per_proc
!  and, for the Stochastic pusher, photons/data.<node> (output_photons).
!  Only the node-local root opens them: it writes the rows of every rank
!  of its node. Each root creates the directories (mkdir -p is safe when
!  several nodes race).
   use sim_common, only: sample_per_proc, pusher
   use mpi_common, only: node_rank, node_id
   use out_common
   implicit none
   integer :: i
   allocate(trajectory_unit(sample_per_proc))
   trajectory_unit = -1
   if (node_rank /= 0) return
   do i = 1, sample_per_proc
      write(fo_name2,'(a,i0)') trim(data_file) // 'trajectory', i
      call execute_command_line('mkdir -p "' // trim(fo_name2) // '"')
      write(fo_name2,'(a,i0,a,i0)') trim(data_file) // 'trajectory', i, '/data.', node_id
      open(newunit=trajectory_unit(i), file=fo_name2, form='formatted', status='replace')
      write(trajectory_unit(i),'(a)') '# rank t[s] x[m] y[m] z[m] px py pz [gamma*beta]' // &
         ' energy[eV] Xi'
   end do
   if (trim(pusher) == 'stochastic') then
      call execute_command_line('mkdir -p "' // trim(data_file) // 'photons"')
      write(fo_name2,'(a,i0)') trim(data_file) // 'photons/data.', node_id
      open(newunit=photon_unit, file=fo_name2, form='formatted', status='replace')
      write(photon_unit,'(a)') '# t[s] x[m] y[m] z[m] E_photon[eV] px py pz [gamma*beta]' // &
         ' chi weight[electrons]'
   end if
end subroutine open_orbit_files
!-----------------------------------------------------------------
subroutine setup_node_communicator
!-----------------------------------------------------------------
!  Split mpi_comm_world into one communicator per compute node (shared
!  memory) and number the nodes 0, 1, 2, ... in the order of their lowest
!  rank. Output files are data.<node_id>: data.0 holds everything from the
!  ranks of the first node, data.1 from the second, and so on.
   use mpi_common
   use mpi
   implicit none
   integer :: leader_comm, color
   call mpi_comm_split_type(mpi_comm_world, mpi_comm_type_shared, myrank, &
      mpi_info_null, node_comm, ierr)
   call mpi_comm_rank(node_comm, node_rank, ierr)
   call mpi_comm_size(node_comm, node_nprocs, ierr)
   ! The node-local roots form their own communicator; a root's rank there
   ! is the node id, which it hands to the rest of its node.
   color = mpi_undefined
   if (node_rank == 0) color = 0
   call mpi_comm_split(mpi_comm_world, color, myrank, leader_comm, ierr)
   if (node_rank == 0) then
      call mpi_comm_rank(leader_comm, node_id, ierr)
      call mpi_comm_size(leader_comm, num_nodes, ierr)
      call mpi_comm_free(leader_comm, ierr)
   end if
   call mpi_bcast(node_id, 1, mpi_integer, 0, node_comm, ierr)
   call mpi_bcast(num_nodes, 1, mpi_integer, 0, node_comm, ierr)
   ! Global rank of each member: the first column of the merged trajectory
   ! files, so the orbits of the ranks stay separable.
   allocate(node_member_ranks(node_nprocs))
   call mpi_allgather(myrank, 1, mpi_integer, node_member_ranks, 1, &
      mpi_integer, node_comm, ierr)
end subroutine setup_node_communicator
!-----------------------------------------------------------------
subroutine close_orbit_files
!-----------------------------------------------------------------
   implicit none
   integer :: i
   do i = 1, size(trajectory_unit)
      if (trajectory_unit(i) /= -1) close(trajectory_unit(i))
   end do
   deallocate(trajectory_unit)
   if (photon_unit /= -1) then
      close(photon_unit)
      photon_unit = -1
   end if
end subroutine close_orbit_files
!-----------------------------------------------------------------
pure function to_lower(str) result(lower)
!-----------------------------------------------------------------
   character(len=*), intent(in) :: str
   character(len=len(str)) :: lower
   integer :: i, ic
   lower = str
   do i = 1, len(str)
      ic = iachar(str(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) lower(i:i) = achar(ic + 32)
   end do
end function to_lower
!-----------------------------------------------------------------
function parse_logical(keyword, value_str) result(flag)
!-----------------------------------------------------------------
!  Accepts true/false, .true./.false. and t/f; anything else (including
!  0/1) aborts.
   use mpi_common, only: myrank, ierr
   use mpi
   character(len=*), intent(in) :: keyword, value_str
   logical :: flag
   character(len=len(value_str)) :: word
   integer :: ios

   word = ' '
   read(value_str,*,iostat=ios) word
   word = to_lower(word)
   select case (trim(word))
   case ('true', '.true.', 't')
      flag = .true.
   case ('false', '.false.', 'f')
      flag = .false.
   case default
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Invalid value "', trim(value_str), '" for ', trim(keyword), &
            '. Use true or false.'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
      flag = .false.
   end select
end function parse_logical
!-----------------------------------------------------------------
subroutine welcome
!-----------------------------------------------------------------
   use mpi_common
   use sim_common
   implicit none
   if (myrank /= 0) return
   write(*,*) ' '//achar(27)//'[34m'
   write(*,*) ' '//achar(27)//'[1m'
   write(*,*) '       ###L      ########E    #######C      '
   write(*,*) '      ###L      ########E   ##########C        '
   write(*,*) '     ###L      ###E       ###C    ###C    '
   write(*,*) '    ###L      ########E  ###C            '
   write(*,*) '   ###L      ########E  ###C            '
   write(*,*) '  ###L      ###E       ###C    ###C    '
   write(*,*) ' #######L  ########E   ##########C    '
   write(*,*) '#LASER##  ELECTRON#    COLLISION     '
   write(*,*) ' '//achar(27)//'[32m'
   write(*,*) 'Welcome to Laser Electron Collision code (v-3.0.0)'
   write(*,*) ' '//achar(27)//'[0m'
   write(*,*) '*****************************************************'
   write(*,*) "The code is running on", nprocs, " processors"
   write(*,*) "                      ", num_nodes, " nodes"
   write(*,*) "                      ", threads, " threads"
#ifdef SINGLE_PRECISION
   write(*,*) "Precision: single"
#else
   write(*,*) "Precision: double"
#endif
   write(*,*) '*****************************************************'
   write(*,*)
end subroutine welcome
end module io_common
