module constants_common
   ! Working precision for all REAL data: double by default, single with
   ! -DSINGLE_PRECISION (make PRECISION=single). Named dp
   ! (not wp) because sim_common already has a physics variable called wp
   ! (normalized pulse length). Literals are written 1.0_dp, conversions
   ! real(x,dp). r8 is always double: wall-clock timers (mpi_wtime) and the
   ! QED table, which is stored in double.
   integer,parameter :: r8 = kind(1.d0)
#ifdef SINGLE_PRECISION
   integer,parameter :: dp = kind(1.0)
#else
   integer,parameter :: dp = r8
#endif
   real(dp),parameter :: alpha_inv = 137.035999084_dp   ! 1/fine-structure constant
end module constants_common

module random_common
   use constants_common
   integer,parameter :: icpu = 4, emitgrid = 6000
   integer,parameter :: le0 = 1000, le1 = 1000
   integer,parameter :: lpx = 200
   real(dp) :: dp1
   real(dp),parameter :: zcom = 79.0_dp  ! Z component for nucl
   real(dp),parameter :: zcm3 = 4.3_dp  ! zcm3 = zcom**(1/3)
!     REAL(dp),PARAMETER :: Zcom = 13.d0  ! Z component for nucl
!     REAL(dp),PARAMETER :: Zcm3 = 2.35d0 ! zcm3 = zcom**(1/3)
   real(dp),parameter :: bpx = 200.0_dp
   real(dp),parameter :: emax = 10000.0_dp
   real(dp),save,dimension(lpx) :: totalh,totalh2
   real(dp),save,dimension(le0,lpx) :: resultl
   ! QED table TABLE/qed_table.dat (lib/python/make_qed_table.py), on
   ! chi_n = 1e-3 exp(we0 n), n = 0..nchi_samp-1 (column n+1):
   !  w_samp(n+1)     emission rate W(chi_n) (Stochastic)
   !  s_samp(m,n+1)   xi^(1/3) at cumulative probability u = 1 - (1 - t)^4,
   !                  t = (m-1)/(nu_samp-1) (Stochastic photon energy)
   !  spec_tab(m,n+1,k) cumulative spectra at grid coordinate
   !                  g(xi) = (m-1)/(ny_spec-1), g = [xi^(1/3) + 1 - (1-xi)^(1/3)]/2:
   !                  k = 1, 2 quantum photons, energy; 3, 4 classical
   !                  (per radiated energy; phtne of the deterministic pushers)
   !  q(chi_n) is q_tab(n+1) in sim_common (read by the pusher kernels).
   integer :: nchi_samp = 0, nu_samp = 0, ny_spec = 0
   real(dp),dimension(:),allocatable :: w_samp
   real(dp),dimension(:,:),allocatable :: s_samp
   real(dp),dimension(:,:,:),allocatable :: spec_tab
   !  xi_node(m)      xi at the grid coordinate (m-1)/(ny_spec-1) of spec_tab
   real(dp),dimension(:),allocatable :: xi_node
end module random_common

module sim_common
   use random_common
   ! NOTE: kk is deliberately module-global: the pushers (Sokolov,
   ! Landau_Lifshitz, stochastic) set it as the QED-table index consumed by
   ! phemit/qmemit. Loop counters are procedure-local.
   integer :: ksmax,ksout,kk,kstep,seed&
   &,itotal,ksoutp,skl,polar&
   &,species,shot&
   &,loadseed,qedseed,photon
   integer :: particle_sample   ! macro-particles in the beam (all ranks)
   integer :: sample_per_proc   ! sampled particles per rank -> trajectory<i>/
   integer :: diagnostic_period ! steps between particles_<step>/ snapshots (0: ksmax/100)
   ! pusher: 'lorentz', 'sokolov', 'landau_lifshitz' or 'stochastic' (lowercase)
   character(len=32) :: pusher
   ! laser_pulse: laser field model, 'wavepacket', 'gaussian_beam' or 'paraxial' (lowercase)
   character(len=32) :: laser_pulse
   ! polarization: laser polarisation, 'linear' (E along x) or 'circular' (lowercase)
   character(len=32) :: polarization
   ! load_particle_profile: 'single', 'gaussian', 'uniform', 'maxwellian' or
   ! 'distribution' (lowercase); selects the loader in initialize_beam
   character(len=32) :: load_particle_profile
   logical :: calculate_radiation,enable_qed,output_pairs
   logical :: emmits,exists,use_load_seed&
   &,use_qed_seed
   real(dp) :: pqm     ! charge/mass
   real(dp) :: xe,ye,ze,t,vx,vy,vz
   real(dp) :: avex,avey,avez,avbx,avby,avbz
   real(dp) :: pxs,pys,pzs,bxt,byt,bzt
   real(dp) :: rx,rm,rt,rd1,rd2,rt2
   real(dp) :: pin,rin,div,div2,xinit,bin,enum,rmass
   real(dp) :: wx0,wy0,wz0,vx0,vy0,vz0,wx,wy,wz
   real(dp) :: gg,ff,df0,dvx,dvy,dvz
   real(dp) :: fvx,fvy,fvz
   real(dp) :: gammi,ttt,ene00,rrr,rad,tt1,gamm
   real(dp) :: alf,palf,alf2,alpha,comp,sigmax,sigmay,sigmaz
   real(dp) :: sl,el,bl,rd,vl,em,ev,inc_ang
   real(dp) :: temperature   ! slope T of the maxwellian profile [eV]
   real(dp) :: dz,dt,dti,dt1,tt
   real(dp) :: ww,wp,wk,pp,pw,pi,pi2,ppt,sp,ws,lb,wb
   ! tfwhm: input pulse duration, FWHM of the intensity [s]; pp, the pulse
   ! length L [m] of the field envelope, is derived from it per laser_pulse
   real(dp) :: tfwhm
   ! spfwhm: input spot size, FWHM diameter of the intensity at focus [m];
   ! sp, the waist radius w0 (1/e2 intensity), is derived from it
   real(dp) :: spfwhm
   real(dp) :: we0i,wpi,wsi,pksout,wmin,www,tm,um,ff1,ened
   real(dp) :: eneh,enev,ene0,ene,emaxv,we0,xi,enn,enea
   real(dp) :: x0,y0,z0,tx,ty,tz,percentage
   real(dp) :: erd,eke,ekk,erk,uu,recoil
   real(dp),dimension(:,:),allocatable :: re
   ! q(chi_n) = P_QED/P_classical on the QED-table grid, column n+1; set to
   ! 1 when enable_qed is false
   real(dp),dimension(200) :: q_tab
   real(dp) :: rand,rand1
end module sim_common

module mpi_common
   use mpi, only: mpi_real, mpi_double_precision
   integer :: myrank,ierr,nprocs,threads
   ! Ranks grouped by compute node (setup_node_communicator). Trajectory,
   ! particle and photon files are one per node, data.<node_id>, written by
   ! the node-local root (node_rank == 0) for all ranks of its node.
   integer :: node_comm,node_rank,node_nprocs,node_id,num_nodes
   integer,dimension(:),allocatable :: node_member_ranks   ! global rank of each node member
   ! MPI datatype of real(dp)
#ifdef SINGLE_PRECISION
   integer,parameter :: mpi_wp = mpi_real
#else
   integer,parameter :: mpi_wp = mpi_double_precision
#endif
end module mpi_common

module out_common
   integer :: jobno
   character(len=512):: fo_name2,cwd
   character(len=10) :: filename = 'input.dat'
   character(len=512):: data_dir,data_file,input_file
   character(len=*),parameter :: data_dir_file =&
   &'USE_DATA_DIRECTORY'
end module out_common

module r_common
   use constants_common
   integer :: jj   ! MPI particle-decomposition offset (set in initialize_beam)
   integer,dimension(:),allocatable :: ne_sample   ! sampled particle indices (sample_per_proc)
   real(dp) :: const
   real(dp) :: tmy,tmz
   real(dp) :: wmitt3,vmitt3,wmittt,vmittt,hh
   real(dp),dimension(:),allocatable :: wight
   real(dp),dimension(:),allocatable :: wmit3,vmit3
   real(dp),dimension(:),allocatable :: emitt3,fmitt3,qmitt3
   real(dp),dimension(:),allocatable :: emittt,fmittt,qmittt
   real(dp),dimension(:,:),allocatable :: emit3,fmit3,qmit3
   real(dp),dimension(:,:,:), allocatable :: phtn
contains
   subroutine deallocate_array()
      use sim_common, only: re
      implicit none

      if (allocated(re)) deallocate(re)
      if (allocated(wight)) deallocate(wight)

   end subroutine deallocate_array
end module r_common
