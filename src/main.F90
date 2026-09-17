PROGRAM main
   USE random_common
   USE sim_common
   USE mpi_common
   USE R_common
   USE out_common
   USE omp_lib
   USE P_common
   USE io_common
   USE setup_common
   USE pusher_common
   USE radiation_common
   USE pairs_common
   USE diagnostic_common
   USE mpi
   IMPLICIT NONE

   NAMELIST /PARAM1/ jobno,ksmax,div,div2                    !time & grid parameter
   NAMELIST /PARAM2/ SL,Ev,pw,pp,sp                          !laser parameter
   NAMELIST /PARAM3/ alpha,enum,bin,shot,inc_ang             !electron parameter
   NAMELIST /PARAM4/ xinit,rmass,sigmax,sigmay,sigmaz    !configurations
   NAMELIST /PARAM5/ iconR,QED,ipl,shape,OutRad,OutPairs,photons !physical processes
   NAMELIST /PARAM6/ loadpar,loadseed,qedseed,background !random number seed

   CALL system_clock(tmall0)
   CALL MPI_INIT(IERR)
   CALL MPI_COMM_SIZE(MPI_COMM_WORLD,NPROCS,IERR)
   CALL MPI_COMM_RANK(MPI_COMM_WORLD,MYRANK,IERR)    !initialize MPI

   tmove = 0 ; tcurr = 0 ; trdct = 0
   tmall = 0 ; tinit = 0

   PI = 4.D0*DATAN(1.D0)
   PI2 = PI*2.D0

   CALL getcwd(cwd)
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

   CALL MPI_BCAST(data_dir,100,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)

   input_file = TRIM(ADJUSTL(data_dir))//'/'&
   &// TRIM(ADJUSTL(filename))

   data_file = TRIM(ADJUSTL(data_dir))//'/'

   INQUIRE(file=input_file,exist=exists)
   IF(.NOT.exists.AND.myrank.EQ.0) THEN
      WRITE(*,*) '*** ERROR ***'
      WRITE(*,*) 'Input deck file "' // TRIM(input_file)&
      &// '" Does not exist.'
      WRITE(*,*) 'Create the file and rerun the code.'
   END IF

   IF(myrank.EQ.0) THEN
      WRITE(*,*) 'Output directory:', data_file
   END IF

   OPEN(input_unit,status="old",file=TRIM(input_file),form='formatted')       !READ input data file
   READ(input_unit,PARAM1)

   jobno = jobno + myrank
   WRITE(fo_name2,444) TRIM(ADJUSTL(data_file))//'output', jobno
   OPEN(output_unit,file=fo_name2,form='formatted')

   WRITE(output_unit,PARAM1)
   READ(input_unit,PARAM2) ; WRITE(output_unit,PARAM2)
   READ(input_unit,PARAM3) ; WRITE(output_unit,PARAM3)
   READ(input_unit,PARAM4) ; WRITE(output_unit,PARAM4)
   READ(input_unit,PARAM5) ; WRITE(output_unit,PARAM5)
   READ(input_unit,PARAM6) ; WRITE(output_unit,PARAM6)
   CLOSE(input_unit)

   WRITE(output_unit,*) "Check OpenMP"
!$omp parallel
   threads = omp_get_num_threads()
!$omp END parallel
   WRITE(output_unit,*) "total number of threads=",threads

   CALL welcome
   CALL setprm       ! PARAMETER setup

   CALL system_clock(tinit0)

   CALL setbeam

   WRITE(fo_name2,444) TRIM(data_file)//'orbt1q', jobno
   OPEN (orbit_unit_base + 1,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt2q', jobno
   OPEN (orbit_unit_base + 2,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt3q', jobno
   OPEN (orbit_unit_base + 3,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt4q', jobno
   OPEN (orbit_unit_base + 4,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt5q', jobno
   OPEN (orbit_unit_base + 5,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt6q', jobno
   OPEN (orbit_unit_base + 6,file=fo_name2,form='formatted',status='REPLACE')
   WRITE(fo_name2,444) TRIM(data_file)//'orbt7q', jobno
   OPEN (orbit_unit_base + 7,file=fo_name2,form='formatted',status='REPLACE')
   CALL system_clock(tinit)
   tinit = tinit - tinit0

!     orbit calculation

   T = -wp*xinit
   kstep = 0

1000 CONTINUE
   KSTEP = KSTEP + 1
   T = T + dt
   CALL system_clock(tmove0)

   IF(iconR.EQ.0) CALL Lorentz           ! Lorentz force

   IF(iconR.EQ.1) CALL Sokolov           ! Sokolov

   IF(iconR.EQ.2) CALL Landau_Lifshitz   ! Landau-Lifshitz

   IF(iconR.EQ.3) CALL qedemmit        ! Stochastic

   CALL outorbit                               ! Output extracted electron orbit

   CALL system_clock(tmove1)
   tmove = tmove + (tmove1 - tmove0)

   IF(OutRad.EQ.1) CALL outphtn          ! Store data for emission calculation

   IF((MOD(kstep,ksout).EQ.0)&
   &.AND.(alpha.GT.0.d0)  ) CALL avgene ! Calculate average energy

   IF((MOD(kstep,ksmax).EQ.0)&
   &.AND.(alpha.GT.0.d0)  ) CALL histogram

   IF((MOD(kstep,ksmax).EQ.0)&
   &.AND.(alpha.GT.0.d0)  ) CALL histogram2d

   IF((MOD(kstep,1000).EQ.0)&
   &.AND.(myrank.EQ.0))&
   &WRITE(*,*) "Iteration =", kstep,"; Time step =", Rt*kstep

   IF(kstep.GE.ksmax) GO TO 2500
   GO TO 1000                                           ! END time loop

   CLOSE(orbit_unit_base + 1) ; CLOSE(orbit_unit_base + 2) ; CLOSE(orbit_unit_base + 3)
   CLOSE(orbit_unit_base + 4) ; CLOSE(orbit_unit_base + 5) ; CLOSE(orbit_unit_base + 6)
   CLOSE(orbit_unit_base + 7) ;       CLOSE(avgene_unit)

2500 CONTINUE
   DEALLOCATE(RE,RH)

   IF(OutRad.EQ.1) THEN
      IF(iconR.EQ.3) THEN
         CALL photon_his
      ELSE
         CALL radiation
      END IF
      DEALLOCATE(phtn)
   END IF

   IF(OutPairs.EQ.1) CALL pairs

   DEALLOCATE(wight0,wight)

333 FORMAT(A,I2.2,'_',I2.2,'.dat')
444 FORMAT(A,I3.3,'.dat')
555 FORMAT(A,I2.2,'_',I2.2,'_',I2.2,'.dat')
666 FORMAT(11(E16.6,1X))

9999 CONTINUE

   CALL system_clock(tmall,t_rate,t_max)
   tmall = tmall - tmall0
   WRITE(output_unit,*) "all      :", DBLE(tmall)/DBLE(t_rate)
   WRITE(output_unit,*) "initc    :", DBLE(tinit)/DBLE(t_rate)
   WRITE(output_unit,*) "pmove    :", DBLE(tmove)/DBLE(t_rate)
   WRITE(output_unit,*) "rad      :", DBLE(tcurr)/DBLE(t_rate)
   WRITE(output_unit,*) "reduction(rad):", DBLE(trdct)/DBLE(t_rate)
   WRITE(output_unit,*) "others   :", DBLE(tmall - tinit - tmove - tcurr&
   &-trdct)/DBLE(t_rate)
   CLOSE(output_unit)
   CALL MPI_FINALIZE(IERR)

   IF(myrank.EQ.0)&
   &WRITE(*,*)&
   &"Final runtime =", tmall/t_rate, "seconds"

   STOP
END PROGRAM main
