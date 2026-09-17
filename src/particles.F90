MODULE P_common
   TYPE particle
      REAL(kind=8),DIMENSION(3) :: momentum
      REAL(kind=8),DIMENSION(3) :: position
      REAL(kind=8) :: weight
      TYPE(particle),POINTER :: next, prev
      REAL(kind=8) :: energy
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
      REAL(kind=8) :: mass, charge, weight
      INTEGER :: count
      TYPE(particle_list) :: attached_list
   END TYPE particle_species

   CHARACTER(LEN=20) :: photon_species
   TYPE(particle_species), DIMENSION(:), POINTER :: species_list

END MODULE P_common
