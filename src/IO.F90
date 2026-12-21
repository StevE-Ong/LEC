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
   integer, parameter :: loadfile_unit   = 33  ! load_particle.dat / Bethe-Heitler
   integer, parameter :: pair_unit       = 34  ! pairTT###.dat (positron spectrum)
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
   pp      = 25.0e-6_dp          ! pulse length            [m]
   sp      = 2.0e-6_dp          ! waist radius (1/e2)     [m]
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
   ipl     = 0               ! 0 linear, 1 circular
   laser_pulse = 'wavepacket' ! wavepacket, gaussian_beam or paraxial (5th order)
   calculate_radiation = .true.
   output_pairs = .false.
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
   integer :: ios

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
      if (len_trim(keyword) == 0) cycle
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
   character(len=*), intent(in)  :: line
   character(len=*), intent(out) :: keyword, value_str
   integer :: eq_pos

   eq_pos = index(line, '=')
   if (eq_pos > 0) then
      keyword   = adjustl(line(1:eq_pos - 1))
      value_str = adjustl(line(eq_pos + 1:))
   else
      keyword   = ''
      value_str = ''
   end if
end subroutine parse_input_line
!-----------------------------------------------------------------
subroutine assign_parameter(keyword, value_str)
!-----------------------------------------------------------------
!  Keys are case-insensitive. The NAMELIST short names are accepted as
!  aliases, and integer pusher_model / output_radiation values are
!  translated.
   use sim_common
   use mpi_common
   use out_common
   use mpi
   implicit none
   character(len=*), intent(in) :: keyword, value_str
   integer :: ios, ival
   real(dp) :: bgval

   select case (to_lower(trim(keyword)))
   case ('job_number', 'jobno')
      read(value_str,*,iostat=ios) jobno
   case ('sample_per_proc')
      read(value_str,*,iostat=ios) sample_per_proc
   case ('diagnostic_period')
      read(value_str,*,iostat=ios) diagnostic_period
   case ('max_steps', 'ksmax')
      read(value_str,*,iostat=ios) ksmax
   case ('div')
      read(value_str,*,iostat=ios) div
   case ('div2')
      read(value_str,*,iostat=ios) div2
   case ('laser_intensity', 'sl')
      read(value_str,*,iostat=ios) sl
   case ('electron_energy', 'ev')
      read(value_str,*,iostat=ios) ev
   case ('laser_wavelength', 'pw')
      read(value_str,*,iostat=ios) pw
   case ('pulse_length', 'pp')
      read(value_str,*,iostat=ios) pp
   case ('spot_size', 'sp')
      read(value_str,*,iostat=ios) sp
   case ('load_particle_profile')
      read(value_str,*,iostat=ios) load_particle_profile
      load_particle_profile = to_lower(load_particle_profile)
   case ('particle_sample')
      read(value_str,*,iostat=ios) particle_sample
   case ('temperature')
      read(value_str,*,iostat=ios) temperature
   case ('beam_size', 'alpha')
      read(value_str,*,iostat=ios) alpha
   case ('electron_number', 'enum')
      read(value_str,*,iostat=ios) enum
   case ('energy_bin', 'bin')
      read(value_str,*,iostat=ios) bin
   case ('num_shots', 'shot')
      read(value_str,*,iostat=ios) shot
   case ('incident_angle', 'inc_ang')
      read(value_str,*,iostat=ios) inc_ang
   case ('initial_position', 'xinit')
      read(value_str,*,iostat=ios) xinit
   case ('mass_ratio', 'rmass')
      read(value_str,*,iostat=ios) rmass
   ! beam_sigma_z is longitudinal (beam along +z). The NAMELIST aliases
   ! refer to a frame with the beam along -x: sigmax is longitudinal,
   ! sigmay / sigmaz are the spreads along x / y.
   case ('beam_sigma_x', 'sigmay')
      read(value_str,*,iostat=ios) sigmax
   case ('beam_sigma_y', 'sigmaz')
      read(value_str,*,iostat=ios) sigmay
   case ('beam_sigma_z', 'sigmax')
      read(value_str,*,iostat=ios) sigmaz
   case ('pusher')
      read(value_str,*,iostat=ios) pusher
      pusher = to_lower(pusher)
   case ('pusher_model', 'iconr')
      read(value_str,*,iostat=ios) ival
      select case (ival)
      case (0) ; pusher = 'lorentz'
      case (1) ; pusher = 'sokolov'
      case (2) ; pusher = 'landau_lifshitz'
      case (3) ; pusher = 'stochastic'
      case default ; pusher = 'invalid'
      end select
   case ('enable_qed', 'qed')
      enable_qed = parse_logical(keyword, value_str)
   case ('polarization', 'ipl')
      read(value_str,*,iostat=ios) ipl
   case ('laser_pulse', 'pulse_shape', 'shape')
      ! wavepacket, gaussian_beam or paraxial. Older decks: key pulse_shape (or
      ! NAMELIST shape) with the integers 0 (wavepacket) and 1 (paraxial)
      read(value_str,*,iostat=ios) laser_pulse
      laser_pulse = to_lower(laser_pulse)
      select case (trim(laser_pulse))
      case ('0') ; laser_pulse = 'wavepacket'
      case ('1') ; laser_pulse = 'paraxial'
      end select
   case ('calculate_radiation', 'output_radiation', 'outrad')
      calculate_radiation = parse_logical(keyword, value_str)
   case ('output_pairs', 'outpairs')
      ! (to do) pair production is disabled in this version: the value is
      ! checked but output_pairs stays false.
      output_pairs = parse_logical(keyword, value_str)
      if (output_pairs .and. myrank == 0) write(*,*) 'WARNING: output_pairs: ', &
         'pair production is disabled in this version (to do); ignored'
      output_pairs = .false.
   case ('produce_photons', 'photons')
      ! Obsolete: the Stochastic pusher always writes every emitted photon
      ! to photons/data.<node>; photons are not tracked after emission.
      if (myrank == 0) write(*,*) 'WARNING: produce_photons is obsolete and ignored; ', &
         'the Stochastic pusher always writes photons/data.<node>'
   case ('load_particles', 'loadpar')
      ! Obsolete: true selects the distribution profile, false is ignored.
      if (parse_logical(keyword, value_str)) then
         load_particle_profile = 'distribution'
         if (myrank == 0) write(*,*) 'WARNING: load_particles is obsolete; ', &
            'use load_particle_profile = distribution'
      else
         if (myrank == 0) write(*,*) 'WARNING: load_particles is obsolete and ignored'
      end if
   case ('load_seed', 'loadseed')
      read(value_str,*,iostat=ios) loadseed
   case ('qed_seed', 'qedseed')
      read(value_str,*,iostat=ios) qedseed
   case ('background_field', 'background')
      ! Not supported: 0 is ignored with a warning, any other value stops
      ! the run rather than silently dropping the field.
      read(value_str,*,iostat=ios) bgval
      if (ios == 0 .and. bgval == 0.0_dp) then
         if (myrank == 0) write(*,*) 'WARNING: background_field is obsolete and ignored'
      else
         if (myrank == 0) write(*,*) '*** ERROR *** background_field has been removed; ', &
            'delete it from the input deck'
         call mpi_abort(mpi_comm_world, 1, ierr)
      end if
   case default
      if (myrank == 0) write(*,*) 'WARNING: unknown parameter: ', trim(keyword)
   end select
end subroutine assign_parameter
!-----------------------------------------------------------------
subroutine check_parameters
!-----------------------------------------------------------------
   use sim_common
   use mpi_common
   use mpi
   implicit none
   select case (trim(laser_pulse))
   case ('wavepacket', 'gaussian_beam', 'paraxial')
   case default
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Unknown laser_pulse "', trim(laser_pulse), '". Use wavepacket, gaussian_beam or paraxial'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end select
   select case (trim(pusher))
   case ('lorentz', 'sokolov', 'landau_lifshitz', 'stochastic')
   case default
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Unknown pusher "', trim(pusher), '". Use one of:'
         write(*,*) '  Lorentz, Sokolov, Landau_Lifshitz, Stochastic'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end select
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
   select case (trim(load_particle_profile))
   case ('single', 'gaussian', 'uniform', 'maxwellian', 'distribution')
   case default
      if (myrank == 0) then
         write(*,*) '*** ERROR ***'
         write(*,*) 'Unknown load_particle_profile "', trim(load_particle_profile), '". Use one of:'
         write(*,*) '  single, gaussian, uniform, maxwellian, distribution'
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end select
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
   write(log_file_unit,101) 'pulse_length', pp
   write(log_file_unit,101) 'spot_size', sp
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
   write(log_file_unit,100) 'polarization', ipl
   write(log_file_unit,103) 'laser_pulse', trim(laser_pulse)
   write(log_file_unit,102) 'calculate_radiation', calculate_radiation
   write(log_file_unit,102) 'output_pairs', output_pairs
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
            '. Use true or false (0/1 is no longer accepted).'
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
