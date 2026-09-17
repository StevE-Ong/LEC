! The  KISS (Keep It Simple Stupid) random number generator. Combines:
! (1) The congruential generator x(n)=69069*x(n-1)+1327217885, period 2^32.
! (2) A 3-shift shift-register generator, period 2^32-1,
! (3) Two 16-bit multiply-with-carry generators, period 597273182964842497>2^59
!  Overall period>2^123;
!
function random()
   use constants_common
   implicit none
   integer(kind=4) :: kiss,x,y,z,w
   real(dp) :: random
   common /kisscom/x,y,z,w
!
   x = 69069*x + 1327217885
   y = ieor(y,ishft(y,13))
   y = ieor(y,ishft(y,-17))
   y = ieor(y,ishft(y,5))
   z = 18000*iand(z,65535) + ishft(z,-16)
   w = 30903*iand(w,65535) + ishft(w,-16)
   kiss = x + y + ishft(z,16) + w
   random = (dble(kiss) + 2147483648.d0)/4294967296.d0
   return
end
!-------------------------------
subroutine rand_init(seed)
!-------------------------------
   use constants_common
   implicit none
   integer,intent(in) :: seed
   integer,parameter :: init_x = 123456789
   integer,parameter :: init_y = 362436069
   integer,parameter :: init_z = 521288629
   integer,parameter :: init_w = 916191069
   ! Discarded after seeding: the first KISS outputs are nearly linear in
   ! the seed, which correlates ranks seeded with seed*(1+myrank).
   integer,parameter :: n_warmup = 64
   integer(kind=4) :: x,y,z,w
   common /kisscom/x,y,z,w
   real(dp) :: random, discard
   integer :: i
!
   x = init_x + seed
   y = init_y + seed
   z = init_z + seed
   w = init_w + seed
   do i = 1,n_warmup
      discard = random()
   end do

end subroutine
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
