module partlist
   use p_common
   implicit none
   save
contains
!---------------------------------------------
   subroutine create(new_particle)
!---------------------------------------------
      use p_common
      type(particle),pointer :: new_particle

      allocate(new_particle)
      new_particle%momentum = 0.d0
      new_particle%position = 0.d0
      new_particle%weight = 0.d0

   end subroutine create
!--------------------------------------------------
   subroutine add_to_list(partlist,new_particle)
!--------------------------------------------------
      use p_common
      type(particle_list), intent(inout) :: partlist
      type(particle), pointer :: new_particle

      if (.not. associated(new_particle)) return
      nullify(new_particle%next, new_particle%prev)

      ! Add particle count
      partlist%count = partlist%count + 1
      partlist%id_update = 1
      if(.not. associated(partlist%tail)) then
         ! partlist is empty
         partlist%head => new_particle
         partlist%tail => new_particle
         return
      end if

      partlist%tail%next => new_particle
      new_particle%prev => partlist%tail
      nullify(new_particle%next)
      partlist%tail => new_particle

   end subroutine add_to_list
end module partlist
!--------------------------------------------------
subroutine create_photon(photon_weight)
!--------------------------------------------------
   use sim_common
   use mpi_common
   use r_common
   use p_common
   use partlist
   implicit none
   real(dp),intent(in) :: photon_weight
   type(particle),pointer :: new_photon

   call create(new_photon)
   new_photon%position(1) = xe
   new_photon%position(2) = ye
   new_photon%position(3) = ze
   new_photon%momentum(1) = vx0*enn
   new_photon%momentum(2) = vy0*enn
   new_photon%momentum(3) = vz0*enn
   new_photon%energy = enn*ene0
   new_photon%weight = photon_weight
   call add_to_list(species_list(1)%attached_list&
   &,new_photon)
!      IF(myrank.EQ.0) WRITE(*,*) species_list(1)%attached_list
end subroutine create_photon
!--------------------------------------
subroutine push_photons
!--------------------------------------
!  Advance every emitted photon one step along its own direction at c
!  and, every ksout steps, write its position and energy to
!  photon<jobno>.dat. Called once per step from qedemmit.
   use io_common
   use p_common
   use sim_common
   use out_common
   implicit none

   real(dp) :: delta_x, delta_y, delta_z, pp_abs, fac
   type(particle), pointer :: current
   logical, save :: file_open = .false.

   if(.not.file_open) then
      write(fo_name2,444) trim(data_file)//'photon',jobno
      open(pair_unit,file=fo_name2,form='formatted',status='replace')
      file_open = .true.
   end if

   fac = dt

!      ! set current to point to head of list
   current => species_list(1)%attached_list%head

   ! loop over photons
   do while(associated(current))

      ! photons move at c along their own momentum, not the electron's
      pp_abs = dsqrt(current%momentum(1)**2 + current%momentum(2)**2&
      &+ current%momentum(3)**2)
      if(pp_abs.gt.0.d0) then
         delta_x = current%momentum(1)/pp_abs*fac
         delta_y = current%momentum(2)/pp_abs*fac
         delta_z = current%momentum(3)/pp_abs*fac
         current%position(1) = current%position(1) + delta_x
         current%position(2) = current%position(2) + delta_y
         current%position(3) = current%position(3) + delta_z
      end if

      if(mod(kstep,ksout).eq.0) then
         ! Note that this is the energy of a single REAL particle in the
         ! pseudoparticle, NOT the energy of the pseudoparticle
         write(pair_unit,666) current%position(1)*rx, current%position(2)*rx&
         &, current%position(3)*rx, current%energy*0.511d6
      end if
      current => current%next
   end do

444 format(a,i3.3,'.dat')
666 format(11(e16.6,1x))
end subroutine push_photons
