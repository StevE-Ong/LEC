module diagnostic_common
   use profile_common
   use io_common
   use constants_common
   use mpi
   implicit none
   ! Stochastic pusher: photon rows of this rank not yet written
   ! (output_photons buffers them, flush_photons sends them to the node root)
   real(dp),dimension(:,:),allocatable,private :: photon_buf
   integer,private :: nphoton_buf = 0
   ! output_particles sends the particles to the node root in chunks of
   ! this many rows, so the buffer stays small for large particle numbers
   integer,parameter,private :: particle_chunk = 10000
contains
!-----------------------
subroutine outphtn
!-----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use omp_lib
   use mpi
   implicit none
   integer :: i,j
   real(dp) :: tty,ttz

   if(mod(kstep,ksoutp).eq.0) then
      j = kstep/ksoutp
      if(j.le.1000000) then
         do i = 1,itotal
            vx = re(4,i)
            vy = re(5,i)
            vz = re(6,i)
            ff = re(7,i)
            ttt = re(9,i)
            xi = re(10,i)
            ene = re(11,i)
            ! angles of the momentum from the beam axis +z, in the z-x
            ! (polarisation) plane and in the z-y plane (for angdis)
            tty = sqrt(vz**2 + vx**2)
            tmy = acos(vz/tty)
            if(vx.lt.0.0_dp) tmy = (-1.0_dp)*tmy
            ttz = sqrt(vz**2 + vy**2)
            tmz = acos(vz/ttz)
            if(vy.lt.0.0_dp) tmz=(-1.0_dp)*tmz
            phtn(1,j,i) = xi
            phtn(2,j,i) = ene
            phtn(3,j,i) = tmy
            phtn(4,j,i) = ttt
            phtn(5,j,i) = ff
            phtn(6,j,i) = tmz
         end do
      end if
   end if
   return
end subroutine outphtn
!------------------------
subroutine output_trajectory
!------------------------
!  Every ksout steps, the sampled particles ne_sample(i) of all ranks of a
!  node are gathered to the node root, which writes one row per rank to
!  trajectory<i>/data.<node>: global rank, t, x, y, z, px, py, pz,
!  energy [eV], Xi.
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use mpi
   implicit none
   integer :: i,k,r
   real(dp) :: sbuf(9,sample_per_proc)
   real(dp),allocatable :: rbuf(:,:,:)

   if(mod(kstep,ksout).eq.0) then
      do i = 1,sample_per_proc
         k = ne_sample(i)
         vx = re(4,k)
         vy = re(5,k)
         vz = re(6,k)
         ene = sqrt(1.0_dp + vx**2 + vy**2 + vz**2)
         sbuf(:,i) = [t*rt2, re(1,k)*rx, re(2,k)*rx, re(3,k)*rx, &   ! t, x, y, z
            re(4,k), re(5,k), re(6,k), ene*0.511e6_dp, xi]          ! px, py, pz, energy, Xi
      end do
      if (node_rank == 0) then
         allocate(rbuf(9,sample_per_proc,node_nprocs))
      else
         allocate(rbuf(1,1,1))
      end if
      call mpi_gather(sbuf, 9*sample_per_proc, mpi_wp, rbuf, 9*sample_per_proc, &
         mpi_wp, 0, node_comm, ierr)
      if (node_rank == 0) then
         do i = 1,sample_per_proc
            do r = 1,node_nprocs
               write(trajectory_unit(i),'(i8,1x,9(e16.6,1x))') node_member_ranks(r), rbuf(:,i,r)
            end do
         end do
      end if
      deallocate(rbuf)
   end if
   return
end subroutine output_trajectory
!-----------------------------------------------------------------
subroutine particle_diagnostic(steps)
!-----------------------------------------------------------------
!  Particle snapshots particles_<steps>/data.<node> at step 0, every
!  diagnostic_period steps (0: ksmax/100) and at the last step. The
!  energy histograms, the 2d momentum histogram and the mean-energy
!  evolution are made from them by lib/python/plot_particles.py.
   use sim_common
   implicit none
   integer, intent(in) :: steps
   integer :: period

   period = diagnostic_period
   if (period <= 0) period = max(ksmax/100, 1)
   if (steps == 0 .or. mod(steps, period) == 0 .or. steps == ksmax) then
      call output_particles(steps)
   end if

end subroutine particle_diagnostic
!-----------------------------------------------------------------
subroutine output_particles(steps)
!-----------------------------------------------------------------
!  One file per node, particles_<steps>/data.<node>: the node root writes
!  its own particles, then those of the other ranks of its node in rank
!  order (sent in chunks of particle_chunk rows). Columns:
!  x, y, z [m], px, py, pz [gamma*beta], weight [electrons].
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use mpi
   implicit none
   integer, intent(in) :: steps
   integer :: i, j, n, r, sent, ncount, unit_out
   integer :: mstatus(mpi_status_size)
   integer, parameter :: tag_count = 101, tag_data = 102
   real(dp), allocatable :: buf(:,:)
   character(len=256) :: dir_path, file_path

   allocate(buf(7,particle_chunk))
   if (node_rank == 0) then
      write(dir_path,'(a,i0)') trim(data_file) // 'particles_', steps
      call execute_command_line('mkdir -p "' // trim(dir_path) // '"')
      write(file_path,'(a,a,i0)') trim(dir_path), '/data.', node_id
      open(newunit=unit_out, file=file_path, form='formatted', status='replace')
      write(unit_out,'(a,i0,a,es15.7)') '# step = ', steps, '   t [s] = ', t*rt2
      write(unit_out,'(a)') '# x[m] y[m] z[m] px py pz [gamma*beta] weight[electrons]'
      do i = 1, itotal
         write(unit_out,'(7(es15.7,1x))') re(1,i)*rx, re(2,i)*rx, re(3,i)*rx, &
            re(4,i), re(5,i), re(6,i), wight(i)*enum
      end do
      do r = 1, node_nprocs-1
         call mpi_recv(ncount, 1, mpi_integer, r, tag_count, node_comm, mstatus, ierr)
         sent = 0
         do while (sent < ncount)
            n = min(particle_chunk, ncount - sent)
            call mpi_recv(buf, 7*n, mpi_wp, r, tag_data, node_comm, mstatus, ierr)
            do j = 1, n
               write(unit_out,'(7(es15.7,1x))') buf(:,j)
            end do
            sent = sent + n
         end do
      end do
      close(unit_out)
   else
      call mpi_send(itotal, 1, mpi_integer, 0, tag_count, node_comm, ierr)
      sent = 0
      do while (sent < itotal)
         n = min(particle_chunk, itotal - sent)
         do j = 1, n
            i = sent + j
            buf(:,j) = [re(1,i)*rx, re(2,i)*rx, re(3,i)*rx, re(4,i), re(5,i), &
               re(6,i), wight(i)*enum]
         end do
         call mpi_send(buf, 7*n, mpi_wp, 0, tag_data, node_comm, ierr)
         sent = sent + n
      end do
   end if
   deallocate(buf)

end subroutine output_particles
!-----------------------------------------------------------------
subroutine output_photons
!-----------------------------------------------------------------
!  Stochastic pusher: one row per photon emitted this step, buffered on
!  each rank and written to photons/data.<node> by flush_photons every
!  ksout steps and at the last step. Columns: t [s], x, y, z [m], photon
!  energy [eV], px, py, pz of the emitting electron after the emission
!  [gamma*beta] (the photon moves along it), chi, weight [electrons].
!  Also bins the photon energies per rank into emitt3, the input of the
!  Bethe-Heitler pairs routine.
   use sim_common
   use r_common
   use out_common
   implicit none
   integer :: i, k
   real(dp) :: dene
   real(dp), allocatable :: tmp(:,:)

   if (.not. allocated(photon_buf)) allocate(photon_buf(10, max(itotal,1024)))
   dene = em/emitgrid
   do i = 1, itotal
      if (re(9,i) > 0.0_dp) then
         if (nphoton_buf == size(photon_buf,2)) then
            allocate(tmp(10, 2*size(photon_buf,2)))
            tmp(:,1:nphoton_buf) = photon_buf(:,1:nphoton_buf)
            call move_alloc(tmp, photon_buf)
         end if
         nphoton_buf = nphoton_buf + 1
         photon_buf(:,nphoton_buf) = [t*rt2, re(1,i)*rx, re(2,i)*rx, &
            re(3,i)*rx, re(9,i)*0.511e6_dp, re(4,i), re(5,i), re(6,i), &
            re(10,i), wight(i)*enum]
         if (allocated(emitt3)) then
            k = min(max(nint(re(9,i)/dene + 0.5_dp), 1), emitgrid)
            emitt3(k) = emitt3(k) + wight(i)
         end if
      end if
   end do
   if (mod(kstep,ksout) == 0 .or. kstep >= ksmax) call flush_photons

end subroutine output_photons
!-----------------------------------------------------------------
subroutine flush_photons
!-----------------------------------------------------------------
!  Collective over node_comm: the buffered photon rows of all ranks of the
!  node are gathered to the node root (own rows first, then in rank order)
!  and appended to photons/data.<node>.
   use mpi_common
   use mpi
   implicit none
   integer :: j, r, ntot
   integer :: counts(node_nprocs), displs(node_nprocs)
   real(dp), allocatable :: rbuf(:,:)

   call mpi_gather(10*nphoton_buf, 1, mpi_integer, counts, 1, mpi_integer, 0, &
      node_comm, ierr)
   if (node_rank == 0) then
      displs(1) = 0
      do r = 2, node_nprocs
         displs(r) = displs(r-1) + counts(r-1)
      end do
      ntot = sum(counts)/10
      allocate(rbuf(10, max(ntot,1)))
   else
      allocate(rbuf(1,1))
   end if
   call mpi_gatherv(photon_buf, 10*nphoton_buf, mpi_wp, rbuf, counts, displs, &
      mpi_wp, 0, node_comm, ierr)
   if (node_rank == 0) then
      do j = 1, ntot
         write(photon_unit,'(10(es15.7,1x))') rbuf(:,j)
      end do
   end if
   deallocate(rbuf)
   nphoton_buf = 0

end subroutine flush_photons
end module diagnostic_common
