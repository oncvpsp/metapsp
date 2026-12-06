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
! self-consistent meta-gga pseudoatom calculation
! (meta-gga version of psatom.f90 of oncvpsp)

 subroutine psatom_m(na,la,ea,fat,nv,it,rhoc,tauc,rho,tau, &
&           rr,mmax,mxprj,iexc,etot,nproj,vpuns,lloc,vkb,evkb,ierr)

!na  principal quantum number array, dimension nv
!la  angular-momenta
!ea  eigenvalues (input starting guess, output)
!fat  occupancies, fat(:,1) initial and fat(:,2) final configuration
!nv  number of valence states
!it  number of iterations (output)
!rhoc  model core charge (frozen)
!tauc  model core kinetic energy density (frozen)
!rho  valence pseudo charge (input starting guess, output)
!tau  valence pseudo kinetic energy density (input starting guess, output)
!rr  log radial mesh
!mmax  size of log grid
!mxprj  dimension of number of projectors
!iexc  exchange-correlation function to be used
!etot  pseudoatom total energy (output)
!nproj  number of VKB projectors to use for each l
!vpuns  unscreened semi-local pseudopotentials (vpuns(:,lloc+1) is local)
!lloc  index-1 of local potential
!vkb   Vanderbilt-Kleinman-Bylander projectors
!evkb VKB projector coefficients
!ierr  non-zero on failure (output)

! The screening is computed exactly as for the reference configuration in
! oncvpsp_m: Hartree potential of the valence pseudo charge only, and vxc
! and vtau of the meta-gga functional evaluated for the valence pseudo
! rho and tau plus the frozen model core rho and tau (rhomod, taumod).
! The meta-gga radial equation with the resulting pseudo vtau is solved
! with the VKB projectors by lschvkbb_m.

! The total energy is the Kohn-Sham energy of the pseudoatom
!  etot = sum_i f_i <T+vloc+VNL>_i + E_H[rho] + E_xc[rho+rhoc,tau+tauc]
! where the expectation values <T+vloc+VNL> (ebar from lschvkbb_m) are
! taken with the screened local potential vpuns+vi and the screening
! energy int rho*vi is then subtracted.  At self-consistency this is
! independent of the vtau term, which only enters through the orbitals.

! Configuration switching follows psatom: the occupancies are changed by
! 2% per iteration during the first 50 iterations from fat(:,1) to
! fat(:,2), with ea as starting energies.

 implicit none
 integer, parameter :: dp=kind(1.0d0)

!Input variables

 integer :: mmax,mxprj,iexc,nv,lloc
 integer :: na(nv),la(nv),nproj(6)
 real(dp) :: fat(30,2),rr(mmax)
 real(dp) :: rhoc(mmax),tauc(mmax)
 real(dp) :: vpuns(mmax,5),vkb(mmax,mxprj,4),evkb(mxprj,4)

!Output variables
 integer :: it,ierr
 real(dp) :: etot
 real(dp) :: ea(nv)
 real(dp) :: rho(mmax),tau(mmax)

!Local variables
 integer :: mch,ii,jj,l1,nswitch,itmax
 real(dp) :: al
 real(dp) :: eeel,eexc,et,ebar,emin,emax,sls,ebsum,evi,etx
 real(dp) :: zval,dee,etot1,thl,sn,sd,rl,rl1,dr,vn
 real(dp) :: fa(30)
 logical :: convg

 real(dp), allocatable :: uu(:),up(:)
 real(dp), allocatable :: vi(:),vo(:),vi1(:),vo1(:)
 real(dp), allocatable :: vitau(:),votau(:),vi1tau(:),vo1tau(:)
 real(dp), allocatable :: vh(:),vxc(:),vtot(:),work(:),rhot(:),taut(:)

! blend parameter for potential mixing
 real(dp), parameter ::  bl=0.5d0
! eigenvalue and total-energy convergence criteria
 real(dp), parameter ::  epse=1.0d-9
 real(dp), parameter ::  epst=1.0d-10

 allocate(uu(mmax),up(mmax))
 allocate(vi(mmax),vo(mmax),vi1(mmax),vo1(mmax))
 allocate(vitau(mmax),votau(mmax),vi1tau(mmax),vo1tau(mmax))
 allocate(vh(mmax),vxc(mmax),vtot(mmax),work(mmax),rhot(mmax),taut(mmax))

 uu(:)=0.0d0; up(:)=0.0d0
 vi(:)=0.0d0; vo(:)=0.0d0; vi1(:)=0.0d0; vo1(:)=0.0d0
 vitau(:)=0.0d0; votau(:)=0.0d0; vi1tau(:)=0.0d0; vo1tau(:)=0.0d0
 vh(:)=0.0d0; vxc(:)=0.0d0; vtot(:)=0.0d0; work(:)=0.0d0
 eeel=0.0d0; eexc=0.0d0; etot=0.0d0; etot1=0.0d0; ebsum=0.0d0; evi=0.0d0
 mch=0; ierr=0

 al = 0.01d0 * dlog(rr(101) / rr(1))

 nswitch=50
 itmax=300

! occupancies and valence charge, initial config
 zval=0.0d0
 do ii=1,nv
   fa(ii)=fat(ii,1)
   zval=zval+fa(ii)
 end do

! starting screening potential and vtau from input rho and tau
 call psscreen(rho,tau,vi,vitau,zval,eeel,eexc)

! big self-consistency loop
 do it=1,itmax

   convg=(it>nswitch+1)

   vtot(:)=vpuns(:,lloc+1)+vi(:)

   rho(:)=0.0d0
   tau(:)=0.0d0
   ebsum=0.0d0

! solve for bound states in turn
   do ii=1,nv
     if(fa(ii)==0.0d0) cycle
     if(ea(ii)>=0.0d0) then
       write(6,'(/a,2i4,1p,e14.6)') &
&            'psatom_m: WARNING non-negative trial energy n,l,e=', &
&            na(ii),la(ii),ea(ii)
       ierr=2
       exit
     end if
     et=ea(ii)
     l1=la(ii)+1
     emin=1.10d0*ea(ii)
     emax=0.90d0*ea(ii)
     call lschvkbb_m(na(ii),la(ii),nproj(l1),ierr,et,emin,emax,ebar, &
&                    rr,vtot,vitau,vkb(1,1,l1),evkb(1,l1),uu,up,mmax,mch)
     if(ierr/=0) then
       write(6,'(/a,3i4)') &
&            'psatom_m: WARNING lschvkbb_m convergence error n,l,iter=', &
&            na(ii),la(ii),it
       write(6,'(a,1p,4e14.6)') 'ea(ii),et,emin,emax',ea(ii),et,emin,emax
       exit
     end if

     dee=abs(et-ea(ii))
     if(dee>epse*max(abs(et),1.0d0)) convg=.false.
     ea(ii)=et

! accumulate charge, kinetic energy density and <T+vloc+VNL>
     ebsum=ebsum + fa(ii)*ebar
     sls=la(ii)*(la(ii)+1)
     do jj=1,mmax
       if(uu(jj)==0.0d0) exit
       rho(jj)=rho(jj) + fa(ii)*(uu(jj)/rr(jj))**2
       tau(jj)=tau(jj) + 0.5d0*fa(ii)*(((up(jj)/al - uu(jj))/rr(jj)**2)**2 &
&              + (sls/rr(jj)**2)*(uu(jj)/rr(jj))**2)
     end do
   end do !ii

   if(ierr/=0) exit

! total valence charge
   zval=0.0d0
   do ii=1,nv
     zval=zval+fa(ii)
   end do

! screening energy of the input potential
   work(:)=rho(:)*vi(:)
   evi=rint(work)

! output potentials and energies
   call psscreen(rho,tau,vo,votau,zval,eeel,eexc)

   etot=ebsum - evi + 0.5d0*eeel + eexc
   if(abs(etot-etot1)>epst*abs(etot)) convg=.false.
   etot1=etot

   if(convg) exit

! potential mixing: simple mixing during the configuration switch, then
! d. g. anderson's method with a common coefficient for v and vtau
   thl=0.0d0
   if(it>nswitch+2) then
     sn=0.0d0
     sd=0.0d0
     do ii=1,mmax
       rl=vo(ii)-vi(ii)
       rl1=vo1(ii)-vi1(ii)
       dr=rl-rl1
       sn=sn + rl*dr*rr(ii)**2
       sd=sd + dr*dr*rr(ii)**2
       rl=votau(ii)-vitau(ii)
       rl1=vo1tau(ii)-vi1tau(ii)
       dr=rl-rl1
       sn=sn + rl*dr*rr(ii)**2
       sd=sd + dr*dr*rr(ii)**2
     end do
     if(sd>0.0d0) thl=sn/sd
   end if

   do ii=1,mmax
     vn=(1.0d0-bl)*((1.0d0-thl)*vi(ii) + thl*vi1(ii)) &
&      + bl*((1.0d0-thl)*vo(ii) + thl*vo1(ii))
     vi1(ii)=vi(ii)
     vo1(ii)=vo(ii)
     vi(ii)=vn
     vn=(1.0d0-bl)*((1.0d0-thl)*vitau(ii) + thl*vi1tau(ii)) &
&      + bl*((1.0d0-thl)*votau(ii) + thl*vo1tau(ii))
     vi1tau(ii)=vitau(ii)
     vo1tau(ii)=votau(ii)
     vitau(ii)=vn
   end do

! switch from initial to final configuration
   do ii=1,nv
     if(it<nswitch) then
       fa(ii)=0.02d0*(nswitch-it)*fat(ii,1) + 0.02d0*it*fat(ii,2)
     else
       fa(ii)=fat(ii,2)
     end if
   end do

 end do !it

 if(ierr==0 .and. .not. convg) then
   write(6,'(/a)') 'psatom_m: WARNING potential failed to converge'
   ierr=101
 end if

 deallocate(uu,up)
 deallocate(vi,vo,vi1,vo1)
 deallocate(vitau,votau,vi1tau,vo1tau)
 deallocate(vh,vxc,vtot,work,rhot,taut)
 return

 contains

! screening potential (Hartree + xc) and vtau for valence pseudo rho and
! tau with the frozen model core, as for vhps, vxcps, vtaumodps in oncvpsp_m
 subroutine psscreen(rhov,tauv,vs,vstau,zv,eh,ex)
 real(dp) :: rhov(mmax),tauv(mmax),vs(mmax),vstau(mmax)
 real(dp) :: zv,eh,ex
 real(dp) :: sf0,ehh

   rhot(:)=rhov(:)+rhoc(:)
   taut(:)=tauv(:)+tauc(:)
   sf0=0.0d0
! Hartree potential and energy of the valence pseudo charge
   call vout_m(0,rhov,taut,vh,vxc,vstau,sf0,zv,eh,ex,etx, &
&              rr,mmax,iexc)
   ehh=eh
! xc potential, vtau and xc energy with the model core
   call vout_m(1,rhot,taut,work,vxc,vstau,zv,sf0,eh,ex,etx, &
&              rr,mmax,iexc)
   eh=ehh
   vs(:)=vh(:)+vxc(:)
 end subroutine psscreen

! integral of ff*r**2 dr on the log mesh, as in vout_m
 function rint(ff)
 real(dp) :: rint
 real(dp) :: ff(mmax)
 integer :: kk
   rint=(9.0d0*ff(1)*rr(1)**3 + 28.0d0*ff(2)*rr(2)**3 &
&      + 23.0d0*ff(3)*rr(3)**3)/24.0d0
   do kk=4,mmax
     rint=rint + ff(kk)*rr(kk)**3
   end do
   rint=al*rint + ff(1)*rr(1)**3/2.0d0
 end function rint

 end subroutine psatom_m
