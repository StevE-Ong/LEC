module constants_common
   ! Working precision for all REAL data. Named dp (not wp as in postPIC)
   ! because sim_common already has a physics variable called wp
   ! (normalized pulse length).
   integer,parameter :: dp = kind(1.d0)
   real(dp),parameter :: alpha_inv = 137.035999084d0   ! 1/fine-structure constant
end module constants_common

module random_common
   use constants_common
   integer,parameter :: icpu = 4, emitgrid = 6000
   integer,parameter :: le0 = 1000, le1 = 1000
   integer,parameter :: lpx = 200
   real(dp) :: dp1
   real(dp),parameter :: zcom = 79.d0  ! Z component for nucl
   real(dp),parameter :: zcm3 = 4.3d0  ! zcm3 = zcom**(1/3)
!     REAL(dp),PARAMETER :: Zcom = 13.d0  ! Z component for nucl
!     REAL(dp),PARAMETER :: Zcm3 = 2.35d0 ! zcm3 = zcom**(1/3)
   real(dp),parameter :: bpx = 200.d0
   real(dp),parameter :: emax = 10000.d0
   real(dp),save,dimension(lpx) :: totalh,totalh2
   real(dp),save,dimension(le0,lpx) :: resultl
   ! Photon-emission table of the Stochastic pusher (TABLE/qed_sampling.dat,
   ! lib/python/make_qed_sampling_table.py): on chi_n = 1e-3 exp(we0 n),
   ! n = 0..nchi_samp-1, the rate w_samp(n+1) = W(chi_n) and
   ! s_samp(m,n+1) = xi^(1/3) at cumulative probability
   ! u = 1 - (1 - t)^4, t = (m-1)/(nu_samp-1).
   integer :: nchi_samp = 0, nu_samp = 0
   real(dp),dimension(:),allocatable :: w_samp
   real(dp),dimension(:,:),allocatable :: s_samp
end module random_common

module sim_common
   use random_common
   ! NOTE: kk is deliberately module-global: the pushers (Sokolov,
   ! Landau_Lifshitz, stochastic) set it as the QED-table index consumed by
   ! phemit/qmemit. Plain loop counters were made procedure-local.
   integer :: ksmax,ksout,kk,kstep,ipl,seed&
   &,itotal,ksoutp,skl,polar,shape&
   &,species,shot&
   &,sampled,sampled2,sampled3,sampled4&
   &,loadseed,qedseed,photon
   integer :: sample_per_proc   ! sampled particles per rank -> trajectory<i>/
   integer :: diagnostic_period ! steps between particles_<step>/ snapshots (0: ksmax/100)
   ! pusher: 'lorentz', 'sokolov', 'landau_lifshitz' or 'stochastic' (lowercase)
   character(len=32) :: pusher
   logical :: calculate_radiation,enable_qed,output_pairs,load_particles
   logical :: emmits,exists,use_load_seed&
   &,use_qed_seed,use_background_field
   real(dp) :: pqm     ! charge/mass
   real(dp) :: xe,ye,ze,t,vx,vy,vz
   real(dp) :: avex,avey,avez,avbx,avby,avbz,background
   real(dp) :: pxs,pys,pzs,bxt,byt,bzt
   real(dp) :: rx,rm,rt,rd1,rd2,rt2
   real(dp) :: pin,rin,div,div2,xinit,bin,enum,rmass
   real(dp) :: wx0,wy0,wz0,vx0,vy0,vz0,wx,wy,wz
   real(dp) :: gg,ff,df0,dvx,dvy,dvz
   real(dp) :: fvx,fvy,fvz
   real(dp) :: gammi,ttt,ene00,rrr,rad,tt1,gamm
   real(dp) :: alf,palf,alf2,alpha,comp,sigmax,sigmay,sigmaz
   real(dp) :: sl,el,bl,rd,vl,em,ev,inc_ang
   real(dp) :: dx,dt,dti,dt1,phasex,phasey,phasez,tt
   real(dp) :: ww,wp,wk,pp,pw,pi,pi2,ppt,sp,ws,lb,wb
   real(dp) :: we0i,wpi,wsi,pksout,wmin,www,tm,um,ff1,ened
   real(dp) :: eneh,enev,ene0,ene,emaxv,we0,xi,enn,p_x,enea
   real(dp) :: x0,y0,z0,tx,ty,tz,percentage
   real(dp) :: erd,eke,ekk,erk,uu,recoil
   real(dp),dimension(:,:),allocatable :: re,rh
   real(dp),dimension(0:3000 + 1,200):: diffc,diffq,diffd,diffr
   real(dp),dimension(200) :: totalr,totalc,totalp,totalrc&
   &,totals,totalt
   real(dp) :: rand,rand1
#ifdef GPU
   ! Parameters read by the device kernels (laser_field, *_particle);
   ! refreshed on the device by update_device_parameters.
!$omp declare target(t,dt,pqm,alf,alf2,we0i,totalrc,shape)
!$omp declare target(wk,ws,wsi,wpi,wp,polar,background,use_background_field)
#endif
end module sim_common

module mpi_common
   integer :: myrank,ierr,nprocs,threads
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
   real(dp) :: wight00,const
   real(dp) :: tmy,tmz
   real(dp) :: wmitt3,vmitt3,wmittt,vmittt,hh
   real(dp),dimension(:),allocatable :: wight0
   real(dp),dimension(:),allocatable :: wight
   real(dp),dimension(:),allocatable :: wmit3,vmit3
   real(dp),dimension(:),allocatable :: emitt3,fmitt3,qmitt3
   real(dp),dimension(:),allocatable :: emittt,fmittt,qmittt
   real(dp),dimension(:,:),allocatable :: emit3,fmit3,qmit3
   real(dp),dimension(:,:,:), allocatable :: phtn
contains
   subroutine deallocate_array()
      use sim_common, only: re, rh
      implicit none

      if (allocated(re)) deallocate(re, rh)
      if (allocated(wight0)) deallocate(wight0, wight)

   end subroutine deallocate_array
end module r_common
