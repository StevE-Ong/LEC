! The  KISS (Keep It Simple Stupid) random number generator. Combines:
! (1) The congruential generator x(n)=69069*x(n-1)+1327217885, period 2^32.
! (2) A 3-shift shift-register generator, period 2^32-1,
! (3) Two 16-bit multiply-with-carry generators, period 597273182964842497>2^59
!  Overall period>2^123;
!
FUNCTION random()
   USE constants_common
   IMPLICIT NONE
   INTEGER(kind=4) :: kiss,x,y,z,w
   REAL(dp) :: random
   COMMON /kisscom/x,y,z,w
!
   x = 69069*x + 1327217885
   y = IEOR(y,ISHFT(y,13))
   y = IEOR(y,ISHFT(y,-17))
   y = IEOR(y,ISHFT(y,5))
   z = 18000*IAND(z,65535) + ISHFT(z,-16)
   w = 30903*IAND(w,65535) + ISHFT(w,-16)
   kiss = x + y + ISHFT(z,16) + w
   random = (DBLE(kiss) + 2147483648.d0)/4294967296.d0
   RETURN
END
!-------------------------------
SUBROUTINE rand_init(seed)
!-------------------------------
   USE constants_common
   IMPLICIT NONE
   INTEGER,INTENT(IN) :: seed
   INTEGER,PARAMETER :: init_x = 123456789
   INTEGER,PARAMETER :: init_y = 362436069
   INTEGER,PARAMETER :: init_z = 521288629
   INTEGER,PARAMETER :: init_w = 916191069
   ! Discarded after seeding: the first KISS outputs are nearly linear in
   ! the seed, which correlates ranks seeded with seed*(1+myrank).
   INTEGER,PARAMETER :: n_warmup = 64
   INTEGER(kind=4) :: x,y,z,w
   COMMON /kisscom/x,y,z,w
   REAL(dp) :: random, discard
   INTEGER :: i
!
   x = init_x + seed
   y = init_y + seed
   z = init_z + seed
   w = init_w + seed
   DO i = 1,n_warmup
      discard = random()
   END DO

END SUBROUTINE
!
!     Uncomment the following section to test the random number generator
!     gfortran random.f ; for mpi processes, use mpif90 random.f
!     ./a.out ; for mpi process, use mpirun -np 4 ./a.out
!      PROGRAM main
!       IMPLICIT NONE
!      INCLUDE "mpif.h"
!       INTEGER :: i,seed
!      INTEGER :: myrank,ierr,nprocs
!       REAL(dp) :: rand,rand2,random
!      CHARACTER(LEN=100):: fo_name2
!
!      CALL MPI_INIT(IERR)
!      CALL MPI_COMM_SIZE(MPI_COMM_WORLD,NPROCS,IERR)
!      CALL MPI_COMM_RANK(MPI_COMM_WORLD,MYRANK,IERR)
!       seed = 123456789*(1 + myrank)
!       CALL rand_init(seed)
!       WRITE(*,*) myrank, seed
!      WRITE(fo_name2,444) 'random',myrank
!      OPEN (1,file=fo_name2,form='formatted',status='unknown')
!
!       DO i = 1,700
!         WRITE(1,*) random(), random()
!       END DO
!
!      CLOSE(1)
!      CALL MPI_FINALIZE(IERR)
!444   FORMAT(A,I3.3,'.dat')
!       STOP
!      END
