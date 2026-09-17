MODULE P_common
   USE constants_common
   TYPE particle
      REAL(dp),DIMENSION(3) :: momentum
      REAL(dp),DIMENSION(3) :: position
      REAL(dp) :: weight
      TYPE(particle),POINTER :: next, prev
      REAL(dp) :: energy
   END TYPE particle

   TYPE particle_list
      TYPE(particle),POINTER :: head
      TYPE(particle),POINTER :: tail
      INTEGER :: count
      INTEGER :: id_update
      TYPE(particle_list),POINTER :: next, prev
   END TYPE particle_list

   TYPE particle_species
      CHARACTER(LEN=10) :: name
      TYPE(particle_species),POINTER :: next, prev
      REAL(dp) :: mass, charge, weight
      INTEGER :: count
      TYPE(particle_list) :: attached_list
   END TYPE particle_species

   CHARACTER(LEN=20) :: photon_species
   TYPE(particle_species), DIMENSION(:), POINTER :: species_list => NULL()

END MODULE P_common
