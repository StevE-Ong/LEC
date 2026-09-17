MODULE io_common
   IMPLICIT NONE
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
