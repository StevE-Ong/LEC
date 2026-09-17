MODULE io_common
   USE constants_common
   IMPLICIT NONE
   ! Named I/O unit numbers (values unchanged from the historical literals).
   ! orbit files use orbit_unit_base+1 .. orbit_unit_base+7; outorbit writes
   ! to orbit_unit_base+i.
   INTEGER,PARAMETER :: input_unit     = 8   ! input.dat
   INTEGER,PARAMETER :: output_unit    = 9   ! output###.dat run log
   INTEGER,PARAMETER :: orbit_unit_base = 9  ! orbt1q..orbt7q -> 10..16
   INTEGER,PARAMETER :: phtne_unit     = 19  ! photon spectrum
   INTEGER,PARAMETER :: avgene_unit    = 20  ! average energy
   INTEGER,PARAMETER :: angdist_unit   = 21  ! angular distribution
   INTEGER,PARAMETER :: hist_unit      = 31  ! energy histogram
   INTEGER,PARAMETER :: hist2d_unit    = 32  ! 2d momentum histogram
   INTEGER,PARAMETER :: loadfile_unit  = 33  ! load_particle.dat / Bethe-Heitler
   INTEGER,PARAMETER :: pair_unit      = 34  ! pairTT / dist_ph / photon
   INTEGER,PARAMETER :: datadir_unit   = 41  ! USE_DATA_DIRECTORY file
   INTEGER,PARAMETER :: table_unit     = 96  ! TABLE/vac11.dat
CONTAINS
!-----------------------------------------------------------------
SUBROUTINE set_default_parameters
!-----------------------------------------------------------------
!  Defaults chosen so that an empty input.dat reproduces the
!  historical reference case (Data/input.dat as of the NAMELIST era).
   USE sim_common
   USE out_common
   jobno   = 1
   ksmax   = 10000000
   div     = 64.d0
   div2    = 40.d0
   SL      = 1.0d21          ! laser intensity        [W/cm2]
   Ev      = 100.d6          ! electron kinetic energy [eV]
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
   iconR   = 1               ! 0 Lorentz, 1 Sokolov, 2 LL, 3 stochastic
   QED     = 1
   ipl     = 0               ! 0 linear, 1 circular
   shape   = 0               ! 0 Gaussian, 1 paraxial 5th order
   OutRad  = 1
   OutPairs = 0
   photons = 0
   loadpar = 0
   loadseed = 33587
   qedseed = 0
   background = 0.d0
END SUBROUTINE set_default_parameters
!-----------------------------------------------------------------
SUBROUTINE read_input_parameters
!-----------------------------------------------------------------
!  Reads the run directory (USE_DATA_DIRECTORY file or stdin),
!  parses input.dat as "key = value" lines (# comments), opens the
!  run log and echoes the resolved parameters into it.
   USE sim_common
   USE mpi_common
   USE out_common
   USE mpi
   IMPLICIT NONE
   CHARACTER(LEN=512) :: line
   CHARACTER(LEN=100) :: keyword, value_str
   INTEGER :: ios

   IF(myrank.EQ.0) THEN
      OPEN(unit=datadir_unit,status='OLD',file=TRIM(data_dir_file)&
      &,iostat=ierr)
      IF(ierr.EQ.0) THEN
         READ(datadir_unit,'(A)') data_dir
         CLOSE(datadir_unit)
         WRITE(*,*) 'Using data directory "'&
         &// TRIM(data_dir) // '"'
      ELSE
         WRITE(*,*) 'Specify output directory'
         READ(*,'(A)') data_dir
      END IF
   END IF

   CALL MPI_BCAST(data_dir,LEN(data_dir),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)

   input_file = TRIM(ADJUSTL(data_dir))//'/'&
   &// TRIM(ADJUSTL(filename))

   data_file = TRIM(ADJUSTL(data_dir))//'/'

   INQUIRE(file=input_file,exist=exists)
   IF(.NOT.exists) THEN
      IF(myrank.EQ.0) THEN
         WRITE(*,*) '*** ERROR ***'
         WRITE(*,*) 'Input deck file "' // TRIM(input_file)&
         &// '" Does not exist.'
         WRITE(*,*) 'Create the file and rerun the code.'
      END IF
      CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
   END IF

   IF(myrank.EQ.0) THEN
      WRITE(*,*) 'Output directory: ', TRIM(data_file)
   END IF

   OPEN(input_unit,status='old',file=TRIM(input_file),form='formatted')
   DO
      READ(input_unit,'(A)',iostat=ios) line
      IF(ios.NE.0) EXIT
      IF(LEN_TRIM(line).EQ.0) CYCLE
      line = ADJUSTL(line)
      IF(line(1:1).EQ.'#') CYCLE
      IF(line(1:1).EQ.'&') THEN
         IF(myrank.EQ.0) THEN
            WRITE(*,*) '*** ERROR ***'
            WRITE(*,*) 'input.dat still uses the old NAMELIST format.'
            WRITE(*,*) 'Convert it to "key = value" lines; see'
            WRITE(*,*) 'docs (running.rst) for the migration table.'
         END IF
         CALL MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      END IF
      CALL parse_input_line(line, keyword, value_str)
      IF(LEN_TRIM(keyword).EQ.0) CYCLE
      CALL assign_parameter(keyword, value_str)
   END DO
   CLOSE(input_unit)

   jobno = jobno + myrank
   WRITE(fo_name2,444) TRIM(ADJUSTL(data_file))//'output', jobno
   OPEN(output_unit,file=fo_name2,form='formatted')
   CALL echo_parameters

   IF(myrank.EQ.0) WRITE(*,*) 'Input parameters read successfully'
444 FORMAT(A,I3.3,'.dat')
END SUBROUTINE read_input_parameters
!-----------------------------------------------------------------
SUBROUTINE parse_input_line(line, keyword, value_str)
!-----------------------------------------------------------------
   CHARACTER(LEN=*),INTENT(IN)  :: line
   CHARACTER(LEN=*),INTENT(OUT) :: keyword, value_str
   INTEGER :: eq_pos

   eq_pos = INDEX(line,'=')
   IF(eq_pos.GT.0) THEN
      keyword   = ADJUSTL(line(1:eq_pos - 1))
      value_str = ADJUSTL(line(eq_pos + 1:))
   ELSE
      keyword   = ''
      value_str = ''
   END IF
END SUBROUTINE parse_input_line
!-----------------------------------------------------------------
SUBROUTINE assign_parameter(keyword, value_str)
!-----------------------------------------------------------------
!  Old NAMELIST-era short names are accepted as aliases.
   USE sim_common
   USE mpi_common
   USE out_common
   IMPLICIT NONE
   CHARACTER(LEN=*),INTENT(IN) :: keyword, value_str
   INTEGER :: ios

   SELECT CASE (TRIM(keyword))
   CASE('job_number','jobno')
      READ(value_str,*,iostat=ios) jobno
   CASE('max_steps','ksmax')
      READ(value_str,*,iostat=ios) ksmax
   CASE('div')
      READ(value_str,*,iostat=ios) div
   CASE('div2')
      READ(value_str,*,iostat=ios) div2
   CASE('laser_intensity','SL')
      READ(value_str,*,iostat=ios) SL
   CASE('electron_energy','Ev')
      READ(value_str,*,iostat=ios) Ev
   CASE('laser_wavelength','pw')
      READ(value_str,*,iostat=ios) pw
   CASE('pulse_length','pp')
      READ(value_str,*,iostat=ios) pp
   CASE('spot_size','sp')
      READ(value_str,*,iostat=ios) sp
   CASE('beam_size','alpha')
      READ(value_str,*,iostat=ios) alpha
   CASE('electron_number','enum')
      READ(value_str,*,iostat=ios) enum
   CASE('energy_bin','bin')
      READ(value_str,*,iostat=ios) bin
   CASE('num_shots','shot')
      READ(value_str,*,iostat=ios) shot
   CASE('incident_angle','inc_ang')
      READ(value_str,*,iostat=ios) inc_ang
   CASE('initial_position','xinit')
      READ(value_str,*,iostat=ios) xinit
   CASE('mass_ratio','rmass')
      READ(value_str,*,iostat=ios) rmass
   CASE('beam_sigma_x','sigmax')
      READ(value_str,*,iostat=ios) sigmax
   CASE('beam_sigma_y','sigmay')
      READ(value_str,*,iostat=ios) sigmay
   CASE('beam_sigma_z','sigmaz')
      READ(value_str,*,iostat=ios) sigmaz
   CASE('pusher_model','iconR')
      READ(value_str,*,iostat=ios) iconR
   CASE('enable_qed','QED')
      READ(value_str,*,iostat=ios) QED
   CASE('polarization','ipl')
      READ(value_str,*,iostat=ios) ipl
   CASE('pulse_shape','shape')
      READ(value_str,*,iostat=ios) shape
   CASE('output_radiation','OutRad')
      READ(value_str,*,iostat=ios) OutRad
   CASE('output_pairs','OutPairs')
      READ(value_str,*,iostat=ios) OutPairs
   CASE('produce_photons','photons')
      READ(value_str,*,iostat=ios) photons
   CASE('load_particles','loadpar')
      READ(value_str,*,iostat=ios) loadpar
   CASE('load_seed','loadseed')
      READ(value_str,*,iostat=ios) loadseed
   CASE('qed_seed','qedseed')
      READ(value_str,*,iostat=ios) qedseed
   CASE('background_field','background')
      READ(value_str,*,iostat=ios) background
   CASE DEFAULT
      IF(myrank.EQ.0)&
      &WRITE(*,*) 'WARNING: unknown parameter: ', TRIM(keyword)
   END SELECT
END SUBROUTINE assign_parameter
!-----------------------------------------------------------------
SUBROUTINE echo_parameters
!-----------------------------------------------------------------
!  Echo the resolved parameter set into the run log (output###.dat).
   USE sim_common
   USE out_common
   IMPLICIT NONE
   WRITE(output_unit,*) 'Resolved input parameters:'
   WRITE(output_unit,100) 'job_number', jobno
   WRITE(output_unit,100) 'max_steps', ksmax
   WRITE(output_unit,101) 'div', div
   WRITE(output_unit,101) 'div2', div2
   WRITE(output_unit,101) 'laser_intensity', SL
   WRITE(output_unit,101) 'electron_energy', Ev
   WRITE(output_unit,101) 'laser_wavelength', pw
   WRITE(output_unit,101) 'pulse_length', pp
   WRITE(output_unit,101) 'spot_size', sp
   WRITE(output_unit,101) 'beam_size', alpha
   WRITE(output_unit,101) 'electron_number', enum
   WRITE(output_unit,101) 'energy_bin', bin
   WRITE(output_unit,100) 'num_shots', shot
   WRITE(output_unit,101) 'incident_angle', inc_ang
   WRITE(output_unit,101) 'initial_position', xinit
   WRITE(output_unit,101) 'mass_ratio', rmass
   WRITE(output_unit,101) 'beam_sigma_x', sigmax
   WRITE(output_unit,101) 'beam_sigma_y', sigmay
   WRITE(output_unit,101) 'beam_sigma_z', sigmaz
   WRITE(output_unit,100) 'pusher_model', iconR
   WRITE(output_unit,100) 'enable_qed', QED
   WRITE(output_unit,100) 'polarization', ipl
   WRITE(output_unit,100) 'pulse_shape', shape
   WRITE(output_unit,100) 'output_radiation', OutRad
   WRITE(output_unit,100) 'output_pairs', OutPairs
   WRITE(output_unit,100) 'produce_photons', photons
   WRITE(output_unit,100) 'load_particles', loadpar
   WRITE(output_unit,100) 'load_seed', loadseed
   WRITE(output_unit,100) 'qed_seed', qedseed
   WRITE(output_unit,101) 'background_field', background
100 FORMAT(1X,A20,' = ',I12)
101 FORMAT(1X,A20,' = ',ES12.4)
END SUBROUTINE echo_parameters
!-----------------------------------------------------------------
SUBROUTINE welcome
!-----------------------------------------------------------------
   USE mpi_common
   USE sim_common
   IF(myrank.NE.0) RETURN
   WRITE(*,*) ' '//achar(27)//'[34m'
   WRITE(*,*) ' '//achar(27)//'[1m'
   WRITE(*,*) '       ###L      ########E    #######C      '
   WRITE(*,*) '      ###L      ########E   ##########C        '
   WRITE(*,*) '     ###L      ###E       ###C    ###C    '
   WRITE(*,*) '    ###L      ########E  ###C            '
   WRITE(*,*) '   ###L      ########E  ###C            '
   WRITE(*,*) '  ###L      ###E       ###C    ###C    '
   WRITE(*,*) ' #######L  ########E   ##########C    '
   WRITE(*,*) '#LASER##  ELECTRON#    COLLISION     '
   WRITE(*,*) ' '//achar(27)//'[32m'
   WRITE(*,*) 'Welcome to Laser Electron Collision code (v-2.0.0)'
   WRITE(*,*) ' '//achar(27)//'[0m'
   WRITE(*,*) '*****************************************************'
   WRITE(*,*) "The code is running on", NPROCS, " processors"
   WRITE(*,*) "                      ", threads, " threads"
   WRITE(*,*) '*****************************************************'
   WRITE(*,*)
   RETURN
END SUBROUTINE welcome
END MODULE io_common
