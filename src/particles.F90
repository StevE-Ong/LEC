module p_common
   use constants_common
   type particle
      real(dp),dimension(3) :: momentum
      real(dp),dimension(3) :: position
      real(dp) :: weight
      type(particle),pointer :: next, prev
      real(dp) :: energy
   end type particle

   type particle_list
      type(particle),pointer :: head
      type(particle),pointer :: tail
      integer :: count
      integer :: id_update
      type(particle_list),pointer :: next, prev
   end type particle_list

   type particle_species
      character(len=10) :: name
      type(particle_species),pointer :: next, prev
      real(dp) :: mass, charge, weight
      integer :: count
      type(particle_list) :: attached_list
   end type particle_species

   character(len=20) :: photon_species
   type(particle_species), dimension(:), pointer :: species_list => null()

end module p_common
