!-----------------------------------------------------------------
!  Mersenne Twister MT19937 (M. Matsumoto and T. Nishimura, ACM Trans.
!  Model. Comput. Simul. 8, 3 (1998)), period 2^19937 - 1, following the
!  reference mt19937ar.c (init_genrand, genrand_int32, genrand_res53).
!
!  Interface (external procedures):
!     call rand_init(seed)   seed the stream (init_genrand(seed mod 2^32))
!     x = random()           real(dp) uniform in the open interval (0, 1)
!
!  random() combines two 32-bit outputs into 53 bits like genrand_res53,
!  shifted by half a step, (a*2^26 + b + 1/2)/2^53 with a, b the top 27
!  and 26 bits, so it is never 0 or 1 and log(random()) stays finite.
!
!  The 32-bit unsigned arithmetic is done in integer(int64) and masked to
!  32 bits, so nothing relies on signed-integer overflow. The state is
!  module data shared by the whole process: random() is not thread-safe
!  (it is only called from host code, outside parallel regions).
!-----------------------------------------------------------------
module mt19937_state
   use iso_fortran_env, only: int64
   implicit none
   integer, parameter :: mt_n = 624, mt_m = 397
   integer(int64), parameter :: mask32 = 4294967295_int64       ! 0xffffffff
   integer(int64), parameter :: upper_mask = 2147483648_int64   ! 0x80000000
   integer(int64), parameter :: lower_mask = 2147483647_int64   ! 0x7fffffff
   integer(int64), parameter :: matrix_a = 2567483615_int64     ! 0x9908b0df
   integer(int64), parameter :: temper_b = 2636928640_int64     ! 0x9d2c5680
   integer(int64), parameter :: temper_c = 4022730752_int64     ! 0xefc60000
   integer(int64) :: mt(0:mt_n - 1)
   integer :: mti = mt_n + 1              ! mt_n + 1: not initialised
contains
   subroutine mt_init(s)
      integer(int64), intent(in) :: s
      integer :: i
      mt(0) = iand(s, mask32)
      do i = 1, mt_n - 1
         ! 1812433253 * (< 2^32) + i < 2^63: no overflow in int64
         mt(i) = iand(1812433253_int64*ieor(mt(i - 1), ishft(mt(i - 1), -30)) &
                      + int(i, int64), mask32)
      end do
      mti = mt_n
   end subroutine mt_init

   function mt_int32() result(y)
      ! next 32-bit output, in [0, 2^32)
      integer(int64) :: y
      integer :: kk
      if (mti >= mt_n) then
         if (mti == mt_n + 1) call mt_init(5489_int64)   ! reference default
         do kk = 0, mt_n - mt_m - 1
            y = ior(iand(mt(kk), upper_mask), iand(mt(kk + 1), lower_mask))
            mt(kk) = ieor(ieor(mt(kk + mt_m), ishft(y, -1)), &
                          merge(matrix_a, 0_int64, iand(y, 1_int64) == 1_int64))
         end do
         do kk = mt_n - mt_m, mt_n - 2
            y = ior(iand(mt(kk), upper_mask), iand(mt(kk + 1), lower_mask))
            mt(kk) = ieor(ieor(mt(kk + (mt_m - mt_n)), ishft(y, -1)), &
                          merge(matrix_a, 0_int64, iand(y, 1_int64) == 1_int64))
         end do
         y = ior(iand(mt(mt_n - 1), upper_mask), iand(mt(0), lower_mask))
         mt(mt_n - 1) = ieor(ieor(mt(mt_m - 1), ishft(y, -1)), &
                             merge(matrix_a, 0_int64, iand(y, 1_int64) == 1_int64))
         mti = 0
      end if
      y = mt(mti)
      mti = mti + 1
      ! tempering
      y = ieor(y, ishft(y, -11))
      y = ieor(y, iand(ishft(y, 7), temper_b))
      y = ieor(y, iand(ishft(y, 15), temper_c))
      y = ieor(y, ishft(y, -18))
      y = iand(y, mask32)
   end function mt_int32
end module mt19937_state
!-----------------------------------------------------------------
function random()
!-----------------------------------------------------------------
!  Uniform real(dp) in (0, 1) with 53 random bits (see the header).
   use constants_common
   use mt19937_state
   implicit none
   real(dp) :: random
   integer(int64) :: a, b
#ifdef SINGLE_PRECISION
!  single precision: 23 bits, (k + 1/2)/2^23 is exact in real(4), so the
!  result stays in [2^-24, 1 - 2^-24] (53 bits would round up to 1.0)
   a = ishft(mt_int32(), -9)          ! 23 bits
   b = 0
   random = (real(a,dp) + 0.5_dp)/8388608.0_dp
#else
   a = ishft(mt_int32(), -5)          ! 27 bits
   b = ishft(mt_int32(), -6)          ! 26 bits
   random = (real(a,dp)*67108864.0_dp + real(b,dp) + 0.5_dp)/9007199254740992.0_dp
#endif
end function random
!-----------------------------------------------------------------
subroutine rand_init(seed)
!-----------------------------------------------------------------
!  Seed the generator (init_genrand). A negative seed is taken modulo
!  2^32, as an unsigned 32-bit value in the reference code.
   use mt19937_state
   implicit none
   integer, intent(in) :: seed
   call mt_init(iand(int(seed, int64), mask32))
end subroutine rand_init
