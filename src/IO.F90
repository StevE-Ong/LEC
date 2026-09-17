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
