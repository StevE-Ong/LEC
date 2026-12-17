module io_common
   use constants_common
   implicit none
   ! Named I/O unit numbers (values unchanged from the historical literals).
   ! Trajectory files trajectory<i>/data.<rank> get units from newunit=
   ! (trajectory_unit(i), i = 1..sample_per_proc).
   integer, parameter :: input_unit      = 8   ! input.dat
   integer, parameter :: log_file_unit   = 9   ! LEC.log run log (rank 0)
   integer, parameter :: phtne_unit      = 19  ! photon spectrum
   integer, parameter :: angdist_unit    = 21  ! angular distribution
   integer, parameter :: loadfile_unit   = 33  ! load_particle.dat / Bethe-Heitler
   integer, parameter :: pair_unit       = 34  ! pairTT / dist_ph
   integer, parameter :: datadir_unit    = 41  ! USE_DATA_DIRECTORY file
   integer, parameter :: table_unit      = 96  ! TABLE/vac11.dat
   integer, dimension(:), allocatable :: trajectory_unit
   integer :: photon_unit = -1   ! photons/data.<rank> (stochastic pusher)
contains
!-----------------------------------------------------------------
subroutine set_default_parameters
!-----------------------------------------------------------------
!  Defaults chosen so that an empty input.dat reproduces the
!  historical reference case (Data/input.dat as of the NAMELIST era).
   use sim_common
   use out_common
   implicit none
   jobno   = 1
   ksmax   = 10000000
   sample_per_proc = 7
   diagnostic_period = 0     ! particle snapshots; 0 = ksmax/100
   div     = 64.d0
   div2    = 40.d0
   sl      = 1.0d21          ! laser intensity        [W/cm2]
   ev      = 100.d6          ! electron kinetic energy [eV]
   pw      = 1.0d-6          ! laser wavelength        [m]
   pp      = 25.d-6          ! pulse length            [m]
   sp      = 2.0d-6          ! waist radius (1/e2)     [m]
   alpha   = 0.d0            ! transverse beam size    [m]
   enum    = 1.d0            ! electrons per shot
   bin     = 1.d6            ! spectrum energy bin     [eV]
   shot    = 1
   inc_ang = 0.d0            ! incident angle     [degree]
   xinit   = 2.d0
   rmass   = 1.d0
   sigmax  = 0.1d0
   sigmay  = 0.01d0
   sigmaz  = 0.01d0
   pusher  = 'sokolov'
   enable_qed = .true.
   ipl     = 0               ! 0 linear, 1 circular
   shape   = 0               ! 0 Gaussian, 1 paraxial 5th order
   calculate_radiation = .true.
   output_pairs = .false.
   load_particles = .false.
   loadseed = 33587
   qedseed = 0
   background = 0.d0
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
!  Keys are case-insensitive. Old NAMELIST-era short names are accepted
!  as aliases; the old integer pusher_model / output_radiation values are
!  translated.
   use sim_common
   use mpi_common
   use out_common
   implicit none
   character(len=*), intent(in) :: keyword, value_str
   integer :: ios, ival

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
   case ('beam_sigma_x', 'sigmax')
      read(value_str,*,iostat=ios) sigmax
   case ('beam_sigma_y', 'sigmay')
      read(value_str,*,iostat=ios) sigmay
   case ('beam_sigma_z', 'sigmaz')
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
   case ('pulse_shape', 'shape')
      read(value_str,*,iostat=ios) shape
   case ('calculate_radiation', 'output_radiation', 'outrad')
      calculate_radiation = parse_logical(keyword, value_str)
   case ('output_pairs', 'outpairs')
      output_pairs = parse_logical(keyword, value_str)
   case ('produce_photons', 'photons')
      ! Obsolete: the Stochastic pusher always writes every emitted photon
      ! to photons/data.<rank>; photons are not tracked after emission.
      if (myrank == 0) write(*,*) 'WARNING: produce_photons is obsolete and ignored; ', &
         'the Stochastic pusher always writes photons/data.<rank>'
   case ('load_particles', 'loadpar')
      load_particles = parse_logical(keyword, value_str)
   case ('load_seed', 'loadseed')
      read(value_str,*,iostat=ios) loadseed
   case ('qed_seed', 'qedseed')
      read(value_str,*,iostat=ios) qedseed
   case ('background_field', 'background')
      read(value_str,*,iostat=ios) background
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
end subroutine check_parameters
!-----------------------------------------------------------------
subroutine echo_parameters
!-----------------------------------------------------------------
!  Echo the resolved parameter set into the run log (LEC.log).
   use sim_common
   use out_common
   implicit none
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
   write(log_file_unit,101) 'beam_size', alpha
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
   write(log_file_unit,100) 'pulse_shape', shape
   write(log_file_unit,102) 'calculate_radiation', calculate_radiation
   write(log_file_unit,102) 'output_pairs', output_pairs
   write(log_file_unit,102) 'load_particles', load_particles
   write(log_file_unit,100) 'load_seed', loadseed
   write(log_file_unit,100) 'qed_seed', qedseed
   write(log_file_unit,101) 'background_field', background
100 format(1x,a20,' = ',i12)
101 format(1x,a20,' = ',es12.4)
102 format(1x,a20,' = ',l12)
103 format(1x,a20,' = ',a)
end subroutine echo_parameters
!-----------------------------------------------------------------
subroutine open_orbit_files
!-----------------------------------------------------------------
!  trajectory<i>/data.<rank> for the sampled particles i = 1..sample_per_proc,
!  the same layout as postPIC. Each rank creates the directories (mkdir -p
!  is safe when several ranks race). The Stochastic pusher also gets
!  photons/data.<rank>, one row per emitted photon (output_photons).
   use sim_common, only: sample_per_proc, pusher
   use mpi_common, only: myrank
   use out_common
   implicit none
   integer :: i
   allocate(trajectory_unit(sample_per_proc))
   do i = 1, sample_per_proc
      write(fo_name2,'(a,i0)') trim(data_file) // 'trajectory', i
      call execute_command_line('mkdir -p "' // trim(fo_name2) // '"')
      write(fo_name2,'(a,i0,a,i0)') trim(data_file) // 'trajectory', i, '/data.', myrank
      open(newunit=trajectory_unit(i), file=fo_name2, form='formatted', status='replace')
   end do
   if (trim(pusher) == 'stochastic') then
      call execute_command_line('mkdir -p "' // trim(data_file) // 'photons"')
      write(fo_name2,'(a,i0)') trim(data_file) // 'photons/data.', myrank
      open(newunit=photon_unit, file=fo_name2, form='formatted', status='replace')
      write(photon_unit,'(a)') '# t[s] x[m] y[m] z[m] E_photon[eV] px py pz [gamma*beta]' // &
         ' chi weight[electrons]'
   end if
end subroutine open_orbit_files
!-----------------------------------------------------------------
subroutine close_orbit_files
!-----------------------------------------------------------------
   implicit none
   integer :: i
   do i = 1, size(trajectory_unit)
      close(trajectory_unit(i))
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
!  the old 0/1 integer flags) aborts.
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
   write(*,*) 'Welcome to Laser Electron Collision code (v-2.0.0)'
   write(*,*) ' '//achar(27)//'[0m'
   write(*,*) '*****************************************************'
   write(*,*) "The code is running on", nprocs, " processors"
   write(*,*) "                      ", threads, " threads"
   write(*,*) '*****************************************************'
   write(*,*)
end subroutine welcome
end module io_common
