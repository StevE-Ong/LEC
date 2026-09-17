MODULE constants_common
   ! Working precision for all REAL data. Named dp (not wp as in postPIC)
   ! because sim_common already has a physics variable called wp
   ! (normalized pulse length).
   INTEGER,PARAMETER :: dp = KIND(1.d0)
END MODULE constants_common

MODULE random_common
   USE constants_common
   INTEGER,PARAMETER :: icpu = 4, emitgrid = 6000
   INTEGER,PARAMETER :: LE0 = 1000, LE1 = 1000
   INTEGER,PARAMETER :: LPx = 200
   REAL(dp) :: dp1
   REAL(dp),PARAMETER :: Zcom = 79.d0  ! Z component for nucl
   REAL(dp),PARAMETER :: Zcm3 = 4.3d0  ! zcm3 = zcom**(1/3)
!     REAL(dp),PARAMETER :: Zcom = 13.d0  ! Z component for nucl
!     REAL(dp),PARAMETER :: Zcm3 = 2.35d0 ! zcm3 = zcom**(1/3)
   REAL(dp),PARAMETER :: BPx = 200.d0
   REAL(dp),PARAMETER :: Emax = 10000.d0
   REAL(dp),SAVE,DIMENSION(LPx) :: totalH,totalH2
   REAL(dp),SAVE,DIMENSION(LE0,LPx) :: resultL
END MODULE random_common

MODULE sim_common
   USE random_common
   ! NOTE: kk is deliberately module-global: the pushers (Sokolov,
   ! Landau_Lifshitz, qedemmit) set it as the QED-table index consumed by
   ! phemit/qmemit. Plain loop counters were made procedure-local.
   INTEGER :: ksmax,ksout,kk,kstep,ipl,seed&
   &,itotal,ksoutP,iconR,SKL,polar,shape&
   &,species,shot,OutRad,OutPairs&
   &,QED,sampled,sampled2,sampled3,sampled4&
   &,loadpar,loadseed,qedseed,photons,photon
   LOGICAL :: emmits,exists,use_load_seed,use_load_particle&
   &,use_qed_seed,use_background_field,produce_photon
   REAL(dp) :: PQM     ! charge/mass
   REAL(dp) :: Xe,Ye,Ze,T,VX,VY,VZ
   REAL(dp) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ,background
   REAL(dp) :: PXS,PYS,PZS,BXT,BYT,BZT
   REAL(dp) :: Rx,Rm,Rt,Rd1,Rd2,Rt2
   REAL(dp) :: pin,rin,div,div2,xinit,bin,enum,rmass
   REAL(dp) :: Wx0,Wy0,Wz0,Vx0,Vy0,Vz0,Wx,Wy,Wz
   REAL(dp) :: gg,ff,dF0,dVx,dVy,dVz
   REAL(dp) :: fvx,fvy,fvz
   REAL(dp) :: gammi,TTT,ENE00,RRR,RAD,TT1,GAMM
   REAL(dp) :: alf,palf,alf2,alpha,comp,sigmax,sigmay,sigmaz
   REAL(dp) :: SL,EL,BL,Rd,VL,Em,EV,inc_ang
   REAL(dp) :: DX,DT,DTI,DT1,phaseX,phaseY,phaseZ,TT
   REAL(dp) :: ww,wp,wk,pp,pw,pi,pi2,ppt,sp,ws,lb,wb
   REAL(dp) :: we0i,wpi,wsi,Pksout,wmin,www,Tm,Um,FF1,ENEd
   REAL(dp) :: ENEh,ENEv,ENE0,ENE,EmaxV,we0,XI,ENN,p_x,ENEA
   REAL(dp) :: x0,y0,z0,Tx,Ty,Tz,percentage
   REAL(dp) :: ERD,EKE,EKK,ERK,uu,recoil
   REAL(dp),DIMENSION(:,:),ALLOCATABLE :: RE,RH
   REAL(dp),DIMENSION(0:3000 + 1,200):: diffC,diffQ,diffD,diffR
   REAL(dp),DIMENSION(200) :: totalR,totalC,totalP,totalRC&
   &,totalS,totalT
   REAL(dp) :: rand,rand1
   INTEGER,SAVE :: tmove,tmove0,tmove1&
   &,trdct,trdct0,trdct1&
   &,tmall,tmall0,t_max&
   &,tinit,tinit0,t_rate&
   &,tcurr,tcurr0,tcurr1
#ifdef GPU
   ! Parameters read by the device kernels (laser_field, *_particle);
   ! refreshed on the device by update_device_parameters.
!$omp declare target(T,DT,PQM,Alf,Alf2,we0i,totalRC,shape)
!$omp declare target(wk,ws,wsi,wpi,wp,polar,background,use_background_field)
#endif
END MODULE sim_common

MODULE mpi_common
   INTEGER :: myrank,ierr,nprocs,threads
END MODULE mpi_common

MODULE out_common
   INTEGER :: jobno
   CHARACTER(LEN=512):: fo_name2,cwd
   CHARACTER(LEN=10) :: filename = 'input.dat'
   CHARACTER(LEN=512):: data_dir,data_file,input_file
   CHARACTER(LEN=*),PARAMETER :: data_dir_file =&
   &'USE_DATA_DIRECTORY'
END MODULE out_common

MODULE R_common
   USE constants_common
   INTEGER :: jj   ! MPI particle-decomposition offset (set in setbeam)
   INTEGER,DIMENSION(7) :: Ne7
   REAL(dp) :: wight00,const
   REAL(dp) :: TmY,TmZ
   REAL(dp) :: wmitT3,vmitT3,wmitTT,vmitTT,hh
   REAL(dp),DIMENSION(:),ALLOCATABLE :: wight0
   REAL(dp),DIMENSION(:),ALLOCATABLE :: wight
   REAL(dp),DIMENSION(:),ALLOCATABLE :: wmit3,vmit3
   REAL(dp),DIMENSION(:),ALLOCATABLE :: emitT3,fmitT3,qmitT3
   REAL(dp),DIMENSION(:),ALLOCATABLE :: emitTT,fmitTT,qmitTT
   REAL(dp),DIMENSION(:,:),ALLOCATABLE :: emit3,fmit3,qmit3
   REAL(dp),DIMENSION(:,:,:), ALLOCATABLE :: phtn
END MODULE R_common
