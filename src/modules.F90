MODULE random_common
   INTEGER,PARAMETER :: icpu = 4, emitgrid = 6000
   INTEGER,PARAMETER :: LE0 = 1000, LE1 = 1000
   INTEGER,PARAMETER :: LPx = 200
   REAL(kind=8) :: dp1
   REAL(kind=8),PARAMETER :: Zcom = 79.d0  ! Z component for nucl
   REAL(kind=8),PARAMETER :: Zcm3 = 4.3d0  ! zcm3 = zcom**(1/3)
!     REAL(kind=8),PARAMETER :: Zcom = 13.d0  ! Z component for nucl
!     REAL(kind=8),PARAMETER :: Zcm3 = 2.35d0 ! zcm3 = zcom**(1/3)
   REAL(kind=8),PARAMETER :: BPx = 200.d0
   REAL(kind=8),PARAMETER :: Emax = 10000.d0
   REAL(kind=8),SAVE,DIMENSION(LPx) :: totalH,totalH2
   REAL(kind=8),SAVE,DIMENSION(LE0,LPx) :: resultL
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
   REAL(kind=8) :: PQM     ! charge/mass
   REAL(kind=8) :: Xe,Ye,Ze,T,VX,VY,VZ
   REAL(kind=8) :: AVEX,AVEY,AVEZ,AVBX,AVBY,AVBZ,background
   REAL(kind=8) :: PXS,PYS,PZS,BXT,BYT,BZT
   REAL(kind=8) :: Rx,Rm,Rt,Rd1,Rd2,Rt2
   REAL(kind=8) :: pin,rin,div,div2,xinit,bin,enum,rmass
   REAL(kind=8) :: Wx0,Wy0,Wz0,Vx0,Vy0,Vz0,Wx,Wy,Wz
   REAL(kind=8) :: gg,ff,dF0,dVx,dVy,dVz
   REAL(kind=8) :: fvx,fvy,fvz
   REAL(kind=8) :: gammi,TTT,ENE00,RRR,RAD,TT1,GAMM
   REAL(kind=8) :: alf,palf,alf2,alpha,comp,sigmax,sigmay,sigmaz
   REAL(kind=8) :: SL,EL,BL,Rd,VL,Em,EV,inc_ang
   REAL(kind=8) :: DX,DT,DTI,DT1,phaseX,phaseY,phaseZ,TT
   REAL(kind=8) :: ww,wp,wk,pp,pw,pi,pi2,ppt,sp,ws,lb,wb
   REAL(kind=8) :: we0i,wpi,wsi,Pksout,wmin,www,Tm,Um,FF1,ENEd
   REAL(kind=8) :: ENEh,ENEv,ENE0,ENE,EmaxV,we0,XI,ENN,p_x,ENEA
   REAL(kind=8) :: x0,y0,z0,Tx,Ty,Tz,percentage
   REAL(kind=8) :: ERD,EKE,EKK,ERK,uu,recoil
   REAL(kind=8),DIMENSION(:,:),ALLOCATABLE :: RE,RH
   REAL(kind=8),DIMENSION(0:3000 + 1,200):: diffC,diffQ,diffD,diffR
   REAL(kind=8),DIMENSION(200) :: totalR,totalC,totalP,totalRC&
   &,totalS,totalT
   REAL(kind=8) :: rand,rand1
   INTEGER,SAVE :: tmove,tmove0,tmove1&
   &,trdct,trdct0,trdct1&
   &,tmall,tmall0,t_max&
   &,tinit,tinit0,t_rate&
   &,tcurr,tcurr0,tcurr1
END MODULE sim_common

MODULE mpi_common
   INTEGER :: myrank,ierr,nprocs,threads
END MODULE mpi_common

MODULE out_common
   INTEGER :: jobno
   CHARACTER(LEN=100):: fo_name2,cwd
   CHARACTER(LEN=10) :: filename = 'input.dat'
   CHARACTER(LEN=100):: data_dir,data_file,input_file
   CHARACTER(LEN=*),PARAMETER :: data_dir_file =&
   &'USE_DATA_DIRECTORY'
END MODULE out_common

MODULE R_common
   INTEGER :: jj   ! MPI particle-decomposition offset (set in setbeam)
   INTEGER,DIMENSION(7) :: Ne7
   REAL(kind=8) :: wight00,const
   REAL(kind=8) :: TmY,TmZ
   REAL(kind=8) :: wmitT3,vmitT3,wmitTT,vmitTT,hh
   REAL(kind=8),DIMENSION(:),ALLOCATABLE :: wight0
   REAL(kind=8),DIMENSION(:),ALLOCATABLE :: wight
   REAL(kind=8),DIMENSION(:),ALLOCATABLE :: wmit3,vmit3
   REAL(kind=8),DIMENSION(:),ALLOCATABLE :: emitT3,fmitT3,qmitT3
   REAL(kind=8),DIMENSION(:),ALLOCATABLE :: emitTT,fmitTT,qmitTT
   REAL(kind=8),DIMENSION(:,:),ALLOCATABLE :: emit3,fmit3,qmit3
   REAL(kind=8),DIMENSION(:,:,:), ALLOCATABLE :: phtn
END MODULE R_common
