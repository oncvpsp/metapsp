!
! Copyright (c) 1989-2024 by D. R. Hamann, Mat-Sim Research LLC and Rutgers
! University
!
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! self-consistent all-electron and pseudopotential meta-gga atomic
! calculations compared for reference and test atomic configurations
! (meta-gga version of run_config.f90 of oncvpsp)

  subroutine run_config_m(jj,nacnf,lacnf,facnf,nc,nvcnf,rhov,tauv, &
&                  rhomod,taumod,rr,zz,mmax,mxprj,iexc,ea,eaeref,epsref, &
&                  nproj,vpuns,lloc,vkb,evkb,srel,ircmin)

!jj  index of current configuration (1 = reference configuration)
!nacnf  principal quantum number array, all configurations
!lacnf  angular-momenta array, all config.
!facnf  occupancies, all config.
!nc  number of core states
!nvcnf  number of valence states, all config.
!rhov  valence pseudo-charge of reference configuration
!tauv  valence pseudo kinetic energy density of reference configuration
!rhomod  model core charge
!taumod  model core kinetic energy density
!rr  log radial mesh
!zz  atomic number
!mmax  size of log grid
!mxprj  dimension of number of projectors
!iexc  exchange-correlation function to be used
!ea  reference configuration all-electron eigenvalues
!eaeref  all-electron total energies of the reference configuration,
!        eaeref(1) eigenvalue-based, eaeref(2) tau-based (see below):
!        output for jj=1, input for jj>1
!epsref  pseudoatom total energy of the reference configuration: output
!        for jj=1, input for jj>1
!nproj  number of VKB projectors to use for each l
!vpuns  unscreened semi-local pseudopotentials (vpuns(:,lloc+1) is local)
!lloc  index-1 of local potential
!vkb   Vanderbilt-Kleinman-Bylander projectors
!evkb VKB projector coefficients
!srel .true. for scalar-relativistic, .false. for non-relativistic
!ircmin  minimum core radius index (scalar-relativistic crossover in
!        lschfb_m, as for the reference atom)

! The all-electron atoms are computed as the reference atom in oncvpsp_m:
! a PBE (iexc=4) sratom run gives the starting potential and eigenvalues
! for the self-consistent meta-gga sratom_m run (with vtau, and for srel
! the same scalar-relativistic treatment with its crossover at ircmin).
! Two all-electron total energies are computed:
!  tau-based: the sratom_m energy, with the kinetic energy taken as the
!    integral of tau (the "all-electron total energy" printed for the
!    reference atom).  For srel this is the non-relativistic kinetic
!    energy functional evaluated with scalar-relativistic orbitals, which
!    is not the energy the scalar-relativistic equations make stationary.
!  eigenvalue-based: the kinetic energy is replaced by
!    T = sum_i f_i e_i - int rho*v - int tau*vtau
!    with the input potentials v, vtau of the last sratom_m iteration,
!    as the all-electron energy of oncvpsp (sratom).  For srel=.false. the
!    two agree at self-consistency.  For srel the vtau term is evaluated
!    with the non-relativistic tau (an approximation for the meta-gga;
!    exact for gga/lda where vtau=0).
! The excitation energies use the eigenvalue-based energies; for srel the
! tau-based ones are printed in addition.

! The pseudoatoms are computed by psatom_m with the frozen model core rho
! and tau, i.e. vxc and the pseudo vtau are those of the functional for
! valence pseudo rho, tau plus rhomod, taumod, as vtaumodps in oncvpsp_m.

! As in run_config, the pseudoatom is switched adiabatically in two
! stages, reference -> maximally-ionized intermediate configuration ->
! test configuration, the second stage starting from all-electron
! eigenvalues of the intermediate configuration (including its empty
! levels which are to be filled).

! The reference pseudoatom total energy epsref is the self-consistent
! psatom_m energy for jj=1, not epstot printed by oncvpsp_m (which is
! built from <T+vloc+VNL> and the xc energy only and is not a total
! energy).

 implicit none
 integer, parameter :: dp=kind(1.0d0)

!Input variables

 integer :: jj,mmax,mxprj,iexc,nc,lloc,ircmin
 integer :: nacnf(30,5),lacnf(30,5),nvcnf(5),nproj(6)
 real(dp) :: zz
 real(dp) :: facnf(30,5),ea(30),rhov(mmax),tauv(mmax),rr(mmax)
 real(dp) :: vpuns(mmax,5),vkb(mmax,mxprj,4),evkb(mxprj,4),rhomod(mmax,5)
 real(dp) :: taumod(mmax)
 logical :: srel

!Input/Output variables
 real(dp) :: eaeref(2),epsref

!Local variables
 integer :: ii,it,kk,l1,ierr,nvt
 integer :: nat(30),lat(30),natp(30),latp(30),nav(4)
 integer ::  indxr(30),indxe(30)
 real(dp) :: eaetst(2),etsttot
 real(dp) :: eat(30,3),fat(30,3),eatp(30),fatp(30,2)

 real(dp),allocatable :: rho(:),tau(:)

 allocate(rho(mmax),tau(mmax))

! the reference energies come from configuration 0
 if(jj>1 .and. (eaeref(1)==0.0d0 .or. epsref==0.0d0)) then
   call cnfwarn('missing reference configuration energies')
   return
 end if

! set up pseudo atom arrays
! arrange data arrays for adiabatic configuration switching of pseudo atom

 fat(:,:)=0.0d0
 eat(:,:)=0.0d0
 nat(:)=0
 lat(:)=0
 eatp(:)=0.0d0
 fatp(:,:)=0.0d0
 natp(:)=0
 latp(:)=0

! set up cross indices of reference (r) and excited (e) configurations
 indxr(:)=0
 indxe(:)=0
 do ii=1,nc+nvcnf(1)
   do kk=1,nc+nvcnf(jj)
     if(nacnf(kk,jj)==nacnf(ii,1) .and. &
&       lacnf(kk,jj)==lacnf(ii,1)) then
       indxr(ii)=kk
       indxe(kk)=ii
     end if
   end do
 end do

! set up merged list with reference levels first
! levels not present in one configuration or the other get zero occupancy
 do ii=1,nc+nvcnf(1)
   nat(ii)=nacnf(ii,1)
   lat(ii)=lacnf(ii,1)
   fat(ii,1)=facnf(ii,1)
   eat(ii,1)=ea(ii)
   if(indxr(ii)>0) then
     fat(ii,3)=facnf(indxr(ii),jj)
   else
     fat(ii,3)=0.0d0
   end if
 end do

 nvt=nvcnf(1)
 do kk=1,nc+nvcnf(jj)
   if(indxe(kk)==0) then
     nvt=nvt+1
     nat(nc+nvt)=nacnf(kk,jj)
     lat(nc+nvt)=lacnf(kk,jj)
     fat(nc+nvt,1)=0.0d0
     fat(nc+nvt,3)=facnf(kk,jj)
   end if
 end do

! maximally ionized intermediate state
! (run_config intends this but its loop index bug leaves fat(:,2) equal to
! the test-configuration occupancies of the reference levels)
 do kk=1,nc+nvt
   fat(kk,2)=dmin1(fat(kk,1),fat(kk,3))
 end do

! all-electron atom solution for maximally-ionized state
 call aeatom_m(fat(1,2),eat(1,2),eaetst,ierr)
 if(ierr/=0) then
   call cnfwarn('AE atom, intermediate configuration')
   return
 end if

! all-electron atom solution for test configuration
 call aeatom_m(fat(1,3),eat(1,3),eaetst,ierr)
 if(ierr/=0) then
   call cnfwarn('AE atom, test configuration')
   return
 end if
 if(jj==1) eaeref(:)=eaetst(:)

! first pseudoatom run from reference to maximally-ionized configuration
 do l1=1,4
   nav(l1)=l1-1
 end do

 do kk=1,nvt
   latp(kk)=lat(nc+kk)
   l1=latp(kk)+1
   nav(l1)=nav(l1)+1
   natp(kk)=nav(l1)
   eatp(kk)=eat(nc+kk,1)
   fatp(kk,1)=fat(nc+kk,1)
   fatp(kk,2)=fat(nc+kk,2)
 end do

 rho(:)=rhov(:)
 tau(:)=tauv(:)

 call psatom_m(natp,latp,eatp,fatp,nvt,it,rhomod(1,1),taumod,rho,tau, &
&              rr,mmax,mxprj,iexc,etsttot,nproj,vpuns,lloc,vkb,evkb,ierr)

 if(ierr/=0) then
   call cnfwarn('fully non-local PS atom, stg. 1')
   return
 end if

! second pseudoatom run from maximally-ionized to test configuration
 do kk=1,nvt
   eatp(kk)=eat(nc+kk,2)
   fatp(kk,1)=fat(nc+kk,2)
   fatp(kk,2)=fat(nc+kk,3)
 end do

 call psatom_m(natp,latp,eatp,fatp,nvt,it,rhomod(1,1),taumod,rho,tau, &
&              rr,mmax,mxprj,iexc,etsttot,nproj,vpuns,lloc,vkb,evkb,ierr)

 if(ierr/=0) then
   call cnfwarn('fully non-local PS atom, stg. 2')
   return
 end if

 if(jj==1) epsref=etsttot

 write(6,'(/a)') '   n   l     f        eae           eps        diff'
 do ii=1,nc
   write(6,'(2i4,f8.4,f14.8)') nat(ii),lat(ii),fat(ii,3),eat(ii,3)
 end do
 do ii=1,nvt
   if(fat(ii+nc,3)==0.0d0) cycle
   write(6,'(2i4,f8.4,2f14.8,1p,d12.2)') nat(ii+nc),lat(ii+nc),fat(ii+nc,3), &
&    eat(ii+nc,3),eatp(ii),eatp(ii)-eat(ii+nc,3)
 end do

 write(6,'(/a)') '    Total energies and differences'
 write(6,'(a,1p,d16.8,a,d16.8,a,d10.2)') '      AE_ref=',eaeref(1), &
&  '  AE_tst=',eaetst(1),'  dif=',eaetst(1)-eaeref(1)
 write(6,'(a,1p,d16.8,a,d16.8,a,d10.2)') '      PS_ref=',epsref, &
&  '  PS_tst=',etsttot,'  dif=',etsttot-epsref
 write(6,'(a,1p,d10.2)') '      PSP excitation error=', &
&  eaetst(1)-eaeref(1)-etsttot+epsref
 if(srel) then
   write(6,'(a)') '    AE energies with the tau-based kinetic energy'
   write(6,'(a,1p,d16.8,a,d16.8,a,d10.2)') '      AE_ref=',eaeref(2), &
&    '  AE_tst=',eaetst(2),'  dif=',eaetst(2)-eaeref(2)
   write(6,'(a,1p,d10.2)') '      PSP excitation error=', &
&    eaetst(2)-eaeref(2)-etsttot+epsref
 end if

 deallocate(rho,tau)
 return

 contains

! self-consistent meta-gga all-electron atom for occupancies fa, started
! like the reference atom from a PBE calculation
 subroutine aeatom_m(fa,eae,etae,ier)
 real(dp) :: fa(30),eae(30),etae(2)
 integer :: ier
 integer :: kk1,itae,mch
 real(dp) :: et,etpbe,dltetot,etk,eeig,tkin
 real(dp) :: rpk(30)
 real(dp), allocatable :: vfull(:),vh(:),vxc(:),vtau(:)
 real(dp), allocatable :: rhoc(:),rhoa(:),tauc(:),taua(:),uu(:),up(:)

   allocate(vfull(mmax),vh(mmax),vxc(mmax),vtau(mmax))
   allocate(rhoc(mmax),rhoa(mmax),tauc(mmax),taua(mmax),uu(mmax),up(mmax))
   vfull(:)=0.0d0; vh(:)=0.0d0; vxc(:)=0.0d0; vtau(:)=0.0d0
   rhoc(:)=0.0d0; rhoa(:)=0.0d0; tauc(:)=0.0d0; taua(:)=0.0d0
   uu(:)=0.0d0; up(:)=0.0d0
   rpk(:)=0.0d0; eae(:)=0.0d0; etpbe=0.0d0; etae(:)=0.0d0; dltetot=0.0d0
   etk=0.0d0

! PBE starting potential (not necessarily converged, as for the reference)
   call sratom(nat,lat,eae,fa,rpk,nc,nc+nvt,itae,rhoc,rhoa, &
&              rr,vfull,zz,mmax,4,etpbe,ier,srel,ircmin)

! starting energies for the empty levels
   do kk1=1,nc+nvt
     if(fa(kk1)==0.0d0) then
       et=0.0d0
       call lschfb(nat(kk1),lat(kk1),ier,et, &
&                  rr,vfull,uu,up,zz,mmax,mch,srel,ircmin)
       if(ier/=0) then
         write(6,'(/a,2i4)') &
&             'run_config_m: WARNING lschfb convergence ERROR n,l=', &
&             nat(kk1),lat(kk1)
         deallocate(vfull,vh,vxc,vtau,rhoc,rhoa,tauc,taua,uu,up)
         return
       end if
       eae(kk1)=et
     end if
   end do

   call sratom_m(nat,lat,eae,fa,rpk,nc,nc+nvt,itae,rhoc,rhoa, &
&                rr,vfull,vh,vxc,tauc,taua,vtau,zz,mmax,iexc, &
&                etk,dltetot,ier,srel,ircmin)
   if(ier/=0) then
     write(6,'(/a,2i6)') 'run_config_m: WARNING sratom_m ierr, iterations', &
&          ier,itae
   end if

! tau-based and eigenvalue-based total energies (vfull and vtau are the
! input potentials of the last sratom_m iteration, rhoa and taua the
! output densities)
   eeig=0.0d0
   do kk1=1,nc+nvt
     eeig=eeig + fa(kk1)*eae(kk1)
   end do
   uu(:)=rhoa(:)*vfull(:) + taua(:)*vtau(:)
   tkin=eeig - rint(uu)
   etae(2)=etk
   etae(1)=etk - rint(taua) + tkin

   deallocate(vfull,vh,vxc,vtau,rhoc,rhoa,tauc,taua,uu,up)
 end subroutine aeatom_m

 function rint(ff)
! integral of ff*r**2 dr on the log mesh, as in vout_m
 real(dp) :: rint
 real(dp) :: ff(mmax)
 real(dp) :: al
 integer :: kk
   al = 0.01d0 * dlog(rr(101) / rr(1))
   rint=(9.0d0*ff(1)*rr(1)**3 + 28.0d0*ff(2)*rr(2)**3 &
&      + 23.0d0*ff(3)*rr(3)**3)/24.0d0
   do kk=4,mmax
     rint=rint + ff(kk)*rr(kk)**3
   end do
   rint=al*rint + ff(1)*rr(1)**3/2.0d0
 end function rint

 subroutine cnfwarn(what)
 character(len=*) :: what
   write(6,'(a,a/a,i2)') 'run_config_m: WARNING for ',what, &
&        ' WARNING no output for configuration',jj-1
   deallocate(rho,tau)
 end subroutine cnfwarn

 end subroutine run_config_m
