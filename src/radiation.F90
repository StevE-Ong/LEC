module radiation_common
   use profile_common
   use io_common
   use constants_common
   use mpi
   implicit none
contains
!-------------------------
subroutine radiation
!-------------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,l,lall,n,kspec,m
   real(dp) :: frac,scl,xs,cn0,ce0,cn1,ce1,cn_end,ce_end,dxs,na,nb,ea,eb,ida,hh2

   if(myrank.eq.0) write(*,*) "calculating radiation"

   allocate(wmit3(icpu),vmit3(icpu))
   allocate(emit3(emitgrid,icpu))
   allocate(fmit3(emitgrid,icpu))
   allocate(emitt3(emitgrid)) ; allocate(fmitt3(emitgrid))
   allocate(emittt(emitgrid)) ; allocate(fmittt(emitgrid))

!     cumulative spectra of the QED table: 1 quantum, 3 classical
   if(enable_qed) then
      kspec = 1
   else
      kspec = 3
   end if

!     Distribute electron energy reduction onto emission energy spectrum
!$omp workshare
   eneh = 1.0_dp*em
   ened = eneh/emitgrid
   lall = int(ksmax/icpu)
   emit3 = 0.0_dp ; fmit3 = 0.0_dp
   wmit3 = 0.0_dp ; vmit3 = 0.0_dp
!$omp end workshare

!     The energy um radiated in a stored step is spread over the photon
!     energy bins with the spectrum of the local chi: a bin [E1, E2] gets
!     the photons and energy between xi = E1/ene and E2/ene, the
!     difference of the cumulative spectra of the table (spec_nodes),
!     interpolated linearly in xi between the table nodes xi_node. The
!     energies add up to um. Below chi = 1e-3 the first table column is rescaled
!     classically (spectrum shape in xi/chi).

!$omp parallel do private(lp,iptss,iptff,j,l,xi &
!$omp   ,ene,um,hh,gg,k,n,frac,scl,xs,cn0,ce0,cn1,ce1,cn_end,ce_end,m &
!$omp   ,dxs,na,nb,ea,eb,ida,hh2) &
!$omp shared(phtn,pksout,wight,kspec &
!$omp   ,emit3,fmit3,wmit3,vmit3)
   do lp = 1,icpu             ! parallelization loop
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do j = iptss,iptff         ! timestep loop
         do l = 1,itotal            ! particle loop
            xi = phtn(1,j,l)        ! quantum PARAMETER
            ene = phtn(2,j,l)       ! energy
            um = phtn(4,j,l)*pksout ! energy defference
            hh = phtn(5,j,l)*pksout ! energy defference
            if(xi.gt.1.0e-12_dp .and. ene.gt.0.0_dp) then
               call chi_index(xi, n, frac)
               scl = 1.0_dp
               if(xi.lt.1.0e-3_dp) scl = 1.0e-3_dp/xi
               gg = um*wight(l)
!          the bins end where the cumulative energy has reached its total
!          (the spectrum falls off as exp(-2 xi/(3 chi)))
               call spec_nodes(n, frac, kspec, ny_spec - 2, na, cn_end, ea, ce_end, ida)
               ce_end = ce_end*(1.0_dp - max(1.0e-13_dp, 64*epsilon(1.0_dp)))
               cn0 = 0.0_dp ; ce0 = 0.0_dp
!          walk the table nodes along the bin edges: the chi-blended node values na, nb (photons) and ea, eb (energy)
!          at xi_node(m+1), xi_node(m+2) change only when m advances
               dxs = ened*scl/ene        ! bin width in table xi
               m = 0
               call spec_nodes(n, frac, kspec, m, na, nb, ea, eb, ida)
               do k = 1,emitgrid
                  xs = min(real(k,dp)*dxs, 1.0_dp)   ! upper bin edge in table xi
                  if(xs.ge.xi_node(m + 2)) then
                     do while((m.lt.ny_spec - 2).and.(xi_node(m + 2).le.xs))
                        m = m + 1
                     end do
                     call spec_nodes(n, frac, kspec, m, na, nb, ea, eb, ida)
                  end if
                  hh2 = (xs - xi_node(m + 1))*ida
                  cn1 = na + hh2*(nb - na)
                  ce1 = ea + hh2*(eb - ea)
                  emit3(k,lp) = emit3(k,lp) + (cn1 - cn0)*scl*gg/ene
                  fmit3(k,lp) = fmit3(k,lp) + (ce1 - ce0)*gg
                  if((xs.ge.1.0_dp).or.(ce1.ge.ce_end)) exit
                  cn0 = cn1 ; ce0 = ce1
               end do
            end if
            wmit3(lp) = wmit3(lp) + um*wight(l)
            vmit3(lp) = vmit3(lp) + hh*wight(l)
         end do
      end do
   end do
!$omp end parallel do

!$omp parallel do private(i,k,tm,ff) &
!$omp       shared(emit3,fmit3,emitt3,fmitt3)
   do i = 1,emitgrid
      tm = 0.0_dp
      ff = 0.0_dp
      do k = 1,icpu,4
         tm = tm + emit3(i,k) + emit3(i,k + 1)&
         &+ emit3(i,k + 2) + emit3(i,k + 3)
         ff = ff + fmit3(i,k) + fmit3(i,k + 1)&
         &+ fmit3(i,k + 2) + fmit3(i,k + 3)
      end do
      emitt3(i) = tm
      fmitt3(i) = ff
   end do
!$omp end parallel do

   wmitt3 = 0.0_dp
   vmitt3 = 0.0_dp
!$omp parallel do private(k) shared(wmit3,vmit3) &
!$omp          reduction(+:wmitt3,vmitt3)
   do k = 1,icpu,4
      wmitt3 = wmitt3 + wmit3(k) + wmit3(k + 1)&
      &+ wmit3(k + 2) + wmit3(k + 3)
      vmitt3 = vmitt3 + vmit3(k) + vmit3(k + 1)&
      &+ vmit3(k + 2) + vmit3(k + 3)
   end do
!$omp end parallel do


   if(kstep.ne.ksmax) return

   call start_comm_timer()
!     Summation in MPI processes
   vmitt3  = abs(vmitt3)
   call mpi_allreduce(emitt3,emittt,emitgrid,mpi_wp&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(fmitt3,fmittt,emitgrid,mpi_wp&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(wmitt3,wmittt,1,mpi_wp&
   &,mpi_sum,mpi_comm_world,ierr)
   call mpi_allreduce(vmitt3,vmittt,1,mpi_wp&
   &,mpi_sum,mpi_comm_world,ierr)
   call end_comm_timer(kstep)

!     End distribute onto emission energy spectum

   write(log_file_unit,*) "energy reduction(EM work) [J]",&
   &vmittt*enum*0.511e6_dp*1.6e-19_dp
   write(log_file_unit,*) "energy reduction (radiation) [J]",&
   &wmittt*enum*0.511e6_dp*1.6e-19_dp

!     Output photon spectrum data

   const = pin/rin*shot*enum
   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'phtne',jobno
      open (phtne_unit,file=fo_name2,form='formatted',status='unknown')
      do i = 1,emitgrid
         ene0 = (real(i,dp)-0.5_dp)*ened
         write(phtne_unit,*) ene0*0.511e6_dp, emittt(i)*const, fmittt(i)*const
      end do
      close(phtne_unit)
   end if

   ff = 0.0_dp
!$omp parallel do private(i) shared(fmit3) reduction(+:ff)
   do i = 1,emitgrid
      ff = ff + fmittt(i)*enum
   end do
!$omp end parallel do

   write(log_file_unit,*) "total reduction energy [J]", ff*0.511e6_dp*1.6e-19_dp

   deallocate(wmit3,vmit3)
   deallocate(emittt,fmittt)
   deallocate(emit3,fmit3,emitt3,fmitt3)
444 format(a,i3.3,'.dat')
   return
end subroutine radiation
!----------------------
subroutine chi_index(chi, n, frac)
!----------------------
!  Position of chi on the table grid chi_n = 1e-3 exp(we0 n): chi =
!  1e-3 exp(we0 (n + frac)), 0 <= n <= 198, frac in [0,1) (clamped at the
!  ends of the grid, 1e-3 <= chi <= 1e3). The QED table (qed_table.dat)
!  has chi_n in column n+1.
   use sim_common, only: we0i
   implicit none
   real(dp), intent(in) :: chi
   integer, intent(out) :: n
   real(dp), intent(out) :: frac
   real(dp) :: a

   a = log(chi*1000.0_dp)*we0i
   a = min(max(a, 0.0_dp), 199.0_dp)
   n = min(int(a), 198)
   frac = a - n
end subroutine chi_index
!----------------------
subroutine spec_nodes(n, frac, kspec, m, na, nb, ea, eb, ida)
!----------------------
!  Cumulative spectra at the table nodes m+1 and m+2, blended linearly in
!  ln chi between the columns n+1 and n+2 (n, frac from chi_index):
!  photons na, nb and energy ea, eb, and ida = 1/(xi_node(m+2) -
!  xi_node(m+1)). Between the nodes radiation() interpolates linearly in
!  xi (the nodes are dense at both ends, where the spectra are steep).
   use random_common, only: spec_tab, xi_node
   implicit none
   integer, intent(in) :: n, kspec, m
   real(dp), intent(in) :: frac
   real(dp), intent(out) :: na, nb, ea, eb, ida
   real(dp) :: f0

   f0 = 1.0_dp - frac
   na = f0*spec_tab(m + 1, n + 1, kspec) + frac*spec_tab(m + 1, n + 2, kspec)
   nb = f0*spec_tab(m + 2, n + 1, kspec) + frac*spec_tab(m + 2, n + 2, kspec)
   ea = f0*spec_tab(m + 1, n + 1, kspec + 1) + frac*spec_tab(m + 1, n + 2, kspec + 1)
   eb = f0*spec_tab(m + 2, n + 1, kspec + 1) + frac*spec_tab(m + 2, n + 2, kspec + 1)
   ida = 1.0_dp/(xi_node(m + 2) - xi_node(m + 1))
end subroutine spec_nodes
!----------------------
subroutine phemit
!----------------------
!  Elkina et al. PRSTAB 14, 054401 (2011), Sec. IV: a photon is emitted
!  in this step if r < W(chi) dt. W(chi) is interpolated linearly in
!  (ln chi, ln W) from the sampling table; chi is the global xi.
   use random_common
   use sim_common
   use mpi_common
   use mpi
   implicit none
   real(dp) :: det1,det2,redcomp,ss,random,frac,wrate
   integer :: n

   redcomp = comp/(2.0_dp*pi)
   det1 = 1.0_dp/(pi*sqrt(3.0_dp))
   det2 = 1.0_dp/(alpha_inv*redcomp) ! probability coefficient

   call chi_index(xi, n, frac)
   wrate = exp((1.0_dp - frac)*log(w_samp(n + 1)) + frac*log(w_samp(n + 2)))
!  below the grid (chi < 1e-3) the classical limit W ~ chi (0.1% at 1e-3)
   if(xi.lt.1.0e-3_dp) wrate = w_samp(1)*xi*1.0e3_dp
   ss = wrate*det1*det2*rt*vl*1.0_dp/ene0

   if(ss.ge.1.0e-3_dp) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) " W*dt > 1 --- Probability of emission > 1"
         write(*,*) " Please reduce time step, "
         write(*,*) " i.e. increase div in input.dat"
      end if
      photon = -1
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if

   rand = random()

   if(rand.lt.ss) then
      emmits = .true.
   else
      emmits = .false.
   end if

   return
end subroutine phemit
!----------------------
subroutine qmemit
!----------------------
!  Energy fraction xi = hbar omega/(gamma m c^2) of the emitted photon:
!  the root of int_0^xi dW = r' W (Elkina et al., Sec. IV), from the
!  inverse CDF in the sampling table. s = xi^(1/3) is tabulated at
!  u = 1 - (1 - t)^4 on a uniform t grid; it is interpolated linearly in t
!  and in ln chi between the two neighbouring columns. Returns xi in enn.
   use random_common
   use sim_common
   use mpi_common
   use mpi
   implicit none
   integer :: n, m
   real(dp) :: random, frac, pos, g, s_lo, s_hi

   rand = random()

   call chi_index(xi, n, frac)
   pos = (1.0_dp - (1.0_dp - rand)**0.25_dp)*(nu_samp - 1)
   m = min(int(pos), nu_samp - 2)
   g = pos - m
   ! columns n+1 and n+2, rows m+1 and m+2
   s_lo = s_samp(m + 1, n + 1) + g*(s_samp(m + 2, n + 1) - s_samp(m + 1, n + 1))
   s_hi = s_samp(m + 1, n + 2) + g*(s_samp(m + 2, n + 2) - s_samp(m + 1, n + 2))
   enn = ((1.0_dp - frac)*s_lo + frac*s_hi)**3
!  below the grid (chi < 1e-3) the classical limit xi ~ chi (0.5% at 1e-3)
   if(xi.lt.1.0e-3_dp) enn = enn*xi*1.0e3_dp

   return
end subroutine qmemit
!------------------------
subroutine stochastic
!------------------------
   use sim_common
   use mpi_common
   use r_common
   use omp_lib
   use laser_common
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,itotal0

   if(.not.enable_qed) then
      if(myrank.eq.0) then
         write(*,*) '*** ERROR ***'
         write(*,*) "QED must be turned on"
         write(*,*) "set enable_qed = true in input.dat"
      end if
      call mpi_abort(mpi_comm_world, 1, ierr)
   end if

   itotal0 = int(itotal/icpu + 1)

!$omp do
   do lp = 1,icpu
      iptss = itotal0*(lp - 1) + 1
      iptff = min(itotal0*lp,itotal)
      do i = iptss,iptff      ! particle loop
         enn = 0.0_dp           ! no photon unless qmemit sets one this step
         dt1 = pqm*dt*0.5_dp
         xe = re(1,i)
         ye = re(2,i)
         ze = re(3,i)
         vx0 = re(4,i)
         vy0 = re(5,i)
         vz0 = re(6,i)
         ene00 = sqrt(1.0_dp + vx0**2 + vy0**2 + vz0**2)

         call laser_field(xe,ye,ze,avex,avey,avez,avbx,avby,avbz)

         vx = vx0 + avex*dt1
         vy = vy0 + avey*dt1
         vz = vz0 + avez*dt1
         gg = dt1/sqrt(1.0 + vx*vx + vy*vy + vz*vz)

         bxt = avbx*gg
         byt = avby*gg
         bzt = avbz*gg

         pxs = vx +(vy*bzt - vz*byt)
         pys = vy +(vz*bxt - vx*bzt)
         pzs = vz +(vx*byt - vy*bxt)

         ff = 2.0/(1.0+(bxt*bxt + byt*byt + bzt*bzt))
         vx = vx + avex*dt1 + ff*(pys*bzt - pzs*byt)
         vy = vy + avey*dt1 + ff*(pzs*bxt - pxs*bzt)
         vz = vz + avez*dt1 + ff*(pxs*byt - pys*bxt)

         ene0 = sqrt(1.0_dp + vx*vx  + vy*vy + vz*vz)
         gammi = 1.0_dp/ene0
         wx0 = vx*gammi
         wy0 = vy*gammi
         wz0 = vz*gammi

         dti = 1.0_dp/dt
         bxt = (vx - vx0)*dti ! fVx
         byt = (vy - vy0)*dti ! fVy
         bzt = (vz - vz0)*dti ! fVz

         vx0 = vx
         vy0 = vy
         vz0 = vz

         ff = bxt*bxt + byt*byt + bzt*bzt
         gg = bxt*wx0 + byt*wy0 + bzt*wz0

         xi = alf2*ene0*sqrt(abs(ff - gg**2))*(2.0_dp/3.0_dp)
!   chi < 1e-3 radiates too (classical limit in phemit/qmemit), as the
!   deterministic pushers do with g = 1
         if(xi.gt.1.0e-12_dp) then
!   Calculates whether emission should occur or not
            call phemit
            if(emmits) then
               call qmemit             ! enn = xi of the photon
!   Recoil: the photon (energy enn*ene0, along the electron momentum)
!   takes momentum enn*ene0 from |u| (momentum conservation)
               uu = sqrt(vx0*vx0 + vy0*vy0 + vz0*vz0)
               recoil = max(uu - enn*ene0, 0.0_dp)/uu
               vx = vx0*recoil
               vy = vy0*recoil
               vz = vz0*recoil
            else
               eneh = alf
               vx = vx0
               vy = vy0
               vz = vz0
            end if
         else
            eneh = alf
            vx = vx0
            vy = vy0
            vz = vz0
         end if

         ene = sqrt(1.0_dp + vx*vx + vy*vy + vz*vz)
         gammi = 1.0_dp/ene
         ttt = avex*(vx*gammi)*dt&
         &+ avey*(vy*gammi)*dt&
         &+ avez*(vz*gammi)*dt
         re(1,i) = xe + vx*gammi*dt
         re(2,i) = ye + vy*gammi*dt
         re(3,i) = ze + vz*gammi*dt
         re(4,i) = vx
         re(5,i) = vy
         re(6,i) = vz
         re(7,i) = ttt
         re(8,i) = (ene00 - ene) - ttt
         re(9,i) = enn*ene0 !ENE0 - ENE
         re(10,i) = xi
         re(11,i) = ene
      end do
   end do
!$omp end do

   return
end subroutine stochastic
!----------------------
subroutine angdis
!----------------------
   use random_common
   use sim_common
   use mpi_common
   use r_common
   use out_common
   use omp_lib
   use mpi
   implicit none
   integer :: lp,iptss,iptff,i,j,k,l,ii,lall
   integer,parameter :: ang = 1024
   real(dp) :: thetay,thetaz,ang2
   real(dp),dimension(:,:),allocatable :: emitt2,emittt2
   real(dp),dimension(:,:,:),allocatable :: emit2

   ang2 = real(ang/2,dp)
   allocate(emit2(ang,ang,icpu))
   allocate(emitt2(ang,ang))
   allocate(emittt2(ang,ang))

   if(myrank.eq.0) write(*,*) "Calculating angular distribution..."

!$omp workshare
   lall = int(ksmax/icpu)
   emit2 = 0.0_dp
!$omp end workshare

!$omp parallel do private(lp,iptss,iptff,j,l,xi &
!$omp   ,um,tmy,tmz,ii,jj) &
!$omp shared(phtn,pksout,wight,emit2)
   do lp = 1,icpu
      iptss = (lp - 1)*lall + 1
      iptff = lp*lall
      do j = iptss,iptff
         do l = 1,itotal
            xi = phtn(1,j,l)        ! quantum PARAMETER
            tmy = phtn(3,j,l)
            tmz = phtn(6,j,l)
            um = phtn(4,j,l)*pksout ! energy defference
            if(xi.gt.0.001) then
               ii = min(nint(tmz/(pi)*ang2 + 0.5_dp + ang2),ang)
               jj = min(nint(tmy/(pi)*ang2 + 0.5_dp + ang2),ang)
               emit2(ii,jj,lp) = emit2(ii,jj,lp) + um*wight(l)
            end if
         end do
      end do
   end do
!$omp end parallel do

!$omp parallel do private(j,i,tm,k) shared(emit2,emitt2)
   do j = 1,ang
      do i = 1,ang
         tm = 0.0_dp
         do k = 1,icpu,4
            tm = tm + emit2(i,j,k ) + emit2(i,j,k + 1)&
            &+ emit2(i,j,k + 2) + emit2(i,j,k + 3)
         end do
         emitt2(i,j) = tm
      end do
   end do
!$omp end parallel do

!     Summation in MPI processes

   if(kstep.ne.ksmax) return

   call mpi_allreduce(emitt2,emittt2,ang*ang,mpi_wp&
   &,mpi_sum,mpi_comm_world,ierr)

!     End distribute onto emission energy spectum

!     Output photon spectrum data
   const = pin/rin*shot*enum

   if(myrank.eq.0) then
      write(fo_name2,444) trim(data_file)//'phtnTe', jobno
      open (angdist_unit,file=fo_name2,form='formatted',status='unknown')
      do j = 1,ang
         do i = 1,ang
            thetaz=(i - 0.5 - int(ang2))/int(ang2)*(pi)
            thetay=(j - 0.5 - int(ang2))/int(ang2)*(pi)
            write(angdist_unit,666) thetaz, thetay, emittt2(i,j)
         end do
      end do
      close(angdist_unit)
   end if

   deallocate(emit2,emitt2,emittt2)

444 format(a,i3.3,'.dat')
666 format(3(e14.4,1x))
   return
end subroutine angdis
!-----------------------------------------------------------------
subroutine output_radiation_spectrum()
!-----------------------------------------------------------------
!  Photon spectra from the stored emission data (phtn) of the
!  deterministic pushers. The Stochastic pusher writes each photon to
!  photons/data.<node> instead (output_photons); its spectrum is made by
!  lib/python/plot_particles.py.
   use sim_common
   use r_common
   implicit none

   if (trim(pusher) /= 'stochastic') call radiation
   if (allocated(phtn)) deallocate(phtn)

end subroutine output_radiation_spectrum
end module radiation_common
