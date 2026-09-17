module pairs_common
   use io_common
   use constants_common
   use mpi
   implicit none
contains
!---------------------
subroutine pairs
!---------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use setup_common
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,k,ii,lall

   if(.not.calculate_radiation) return

!     setup for theoretical cross sections
   call pair_init

   if(myrank.eq.0) write(*,*) "Convert Pairs"

   allocate(qmit3(emitgrid,30))
   allocate(qmitt3(emitgrid) )
   allocate(qmittt(emitgrid) )

   eneh = 1.d0*em
   ened = eneh/emitgrid
   lall = emitgrid/30
   qmit3 = 0.d0
   do lp = 1,30
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do i = iptss,iptff
         ene0 = (dble(i) - 0.5d0)*ened
         if(ene0.ge.2.d0) then
            kk = min(idnint(log(ene0*0.5d0)/dp1 + 1.d0),lpx)
            ff = totalh(kk)
            ene = (1.d0 - dexp(-3.d-5*ff))*emitt3(i)
!          Integration of total cross section
            ff = totalh2(kk)*1000.d0
!          coefficient
            ff1 = ene0/1000.d0
            gg = ene/ff*ened/ff1

            do k = 1,emitgrid
               enea = (dble(k)-0.5d0)*ened
               ii = idnint(enea/ene0*1000.d0 + 0.5d0)
               xe = enea/ene0*1000.d0 + 0.5d0 - dble(ii)
               if(ii.ge.1000) exit
               if(ii.ge.1) then
                  ttt = resultl(ii,kk)&
                  &+ xe*(resultl(ii + 1,kk) - resultl(ii,kk))
                  qmit3(k,lp) = qmit3(k,lp) + ttt*gg
               end if
            end do
         end if
      end do
   end do

   do i = 1,emitgrid
      ff = 0.d0
      do k = 1,30
         ff = ff + qmit3(i,k)
      end do
      qmitt3(i)=ff
   end do

!     End convert to the positron track data using material filter
!     Summation in MPI processes
   call mpi_allreduce(qmitt3,qmittt,emitgrid,mpi_real8&
   &,mpi_sum,mpi_comm_world,ierr)

!     Output positron spectrum data

   const = pin/rin*shot*enum
   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'pairTT', jobno
      open (pair_unit,file=fo_name2,form='formatted',status='unknown')
      do i = 1,emitgrid
         ene0 = (dble(i)-0.5d0)*ened
         write(pair_unit,*) ene0*0.511d6, qmittt(i)*const
      end do
   end if

   close(pair_unit)

   deallocate(emitt3,qmit3,qmitt3,qmittt)
444 format(a,i3.3,'.dat')
   return
end subroutine pairs
end module pairs_common
