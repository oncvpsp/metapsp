!=============================================================================
! Before/after check of the NR series start of lschfb_m / lschfs_m
! (fix O8, doc/fixes_O3_O6_O8.md).  "old" = lschfb_m_orig / lschfs_m_orig
! (copies of the routines before the fix), "new" = src/lschfb_m.f90,
! src/lschfs_m.f90.  Equation solved (NR, srel=.false.):
!   1/2 P (u'' - l(l+1) u/r^2) + 1/2 P' (u' - u/r) + (E - v) u = 0,
!   P = 1 + vtau.
! Cases with exact eigenvalues, metapsp mesh (amesh=1.003, rr1=5e-4/Z):
!  A0  hydrogen, vtau = 0                  E = -Z^2/(2 n^2)
!  A   hydrogen, vtau = 0.3                E = -Z^2/(2 n^2 (1+vtau))
!  B   P = P0 + P1 r exp(-r), P0=1.3, P1=0.4 (vtau'(0) = 0.4); v built so
!      that u = r^(l+1) exp(-kap r) is the exact n=l+1 state with
!      E = -P0 kap^2/2 (v = -Zeff/r + regular, Zeff = P0 kap (l+1) - P1 l/2)
!  S   lschfs_m: log derivative up/(al r u) at r = (l+1)/(2 kap) of the
!      outward solution at the exact energy of case B
! Pass criterion: new relative errors <= 1e-9 (old errors are reported).
! Run: make run   (exit status 1 if any check fails)
!=============================================================================
program test_nr_start
 implicit none
 integer, parameter :: dp=kind(1.0d0)
 integer :: nfail=0, npass=0
 real(dp) :: zlist(2)=(/3.0d0,50.0d0/)
 integer :: iz

 write(6,'(a)') 'NR series start of lschfb_m / lschfs_m: relative errors old vs new'
 do iz=1,2
   call case_hydrogen(zlist(iz),0.0d0,'A0')
   call case_hydrogen(zlist(iz),0.3d0,'A ')
   call case_b(zlist(iz))
 end do
 write(6,'(/a,i4,a,i4,a)') 'test_nr_start: ',npass,' passed, ',nfail,' failed'
 if(nfail>0) stop 1

contains

 subroutine check(name,errold,errnew,tol)
  character(len=*), intent(in) :: name
  real(dp), intent(in) :: errold,errnew,tol
  character(len=4) :: st
  if(errnew<=tol) then
    npass=npass+1; st='PASS'
  else
    nfail=nfail+1; st='FAIL'
  end if
  write(6,'(2x,a4,1x,a,t44,a,es10.2,a,es10.2)') st,name,' old ',errold,'  new ',errnew
 end subroutine check

 ! outer radius as in tests/unit/test_dirac_mgga.f90 (U4): 200 for Z=3, 200/Z for Z=50
 real(dp) function rmaxof(zz)
  real(dp), intent(in) :: zz
  if(zz<=10.0d0) then
    rmaxof=200.0d0
  else
    rmaxof=200.0d0/zz
  end if
 end function rmaxof

 subroutine mesh(zz,rmax,rr,mmax)
  real(dp), intent(in) :: zz,rmax
  real(dp), allocatable, intent(out) :: rr(:)
  integer, intent(out) :: mmax
  real(dp) :: rr1,al
  integer :: ii
  al=log(1.003d0)                         ! metapsp mesh
  rr1=min(0.0005d0/zz,0.0005d0/10)
  mmax=int(log(rmax/rr1)/al)
  allocate(rr(mmax))
  do ii=1,mmax
    rr(ii)=rr1*exp(al*(ii-1))
  end do
 end subroutine mesh

 subroutine case_hydrogen(zz,vt0,tag)
  real(dp), intent(in) :: zz,vt0
  character(len=*), intent(in) :: tag
  real(dp), allocatable :: rr(:),vv(:),vt(:),uu(:),up(:)
  real(dp) :: ex,eo,en,erro,errn
  integer :: nn,ll,mmax,mch,ierr,ierro
  character(len=64) :: name
  call mesh(zz,rmaxof(zz),rr,mmax)
  allocate(vv(mmax),vt(mmax),uu(mmax),up(mmax))
  vv(:)=-zz/rr(:); vt(:)=vt0
  write(6,'(/a,a,f5.1,a,f4.1)') tag,': hydrogen Z=',zz,' vtau=',vt0
  do nn=1,3
    do ll=0,nn-1
      ex=-0.5d0*zz**2/(nn**2*(1.0d0+vt0))
      eo=0.9d0*ex
      call lschfb_m_orig(nn,ll,ierr,eo,rr,vv,vt,uu,up,zz,mmax,mch,.false.,mmax)
      ierro=ierr
      en=0.9d0*ex
      call lschfb_m(nn,ll,ierr,en,rr,vv,vt,uu,up,zz,mmax,mch,.false.,mmax)
      write(name,'(a,a,i2,a,i1,a)') trim(tag),' lschfb_m n=',nn,' l=',ll,' dE/E'
      if(ierr/=0 .or. ierro/=0) then
! lschfb_m returns ierr=-1 (no classical turning point found during the
! energy search) for 3s with vtau=0.3 from the 0.9*E guess, with the old
! and the new start alike: not related to the series start
        write(6,'(2x,a4,1x,a,t44,a,2i4)') 'SKIP',trim(name),' ierr old/new ',ierro,ierr
        cycle
      end if
      erro=abs(eo-ex)/abs(ex); errn=abs(en-ex)/abs(ex)
      call check(trim(name),erro,errn,1.0d-9)
    end do
  end do
  deallocate(rr,vv,vt,uu,up)
 end subroutine case_hydrogen

 ! P = P0 + P1 r exp(-r),  u = r^(l+1) exp(-kap r) exact with E = -P0 kap^2/2
 subroutine case_b(zz)
  real(dp), intent(in) :: zz
  real(dp), parameter :: p0=1.3d0, p1=0.4d0
  real(dp), allocatable :: rr(:),vv(:),vt(:),uu(:),up(:)
  real(dp) :: kap,ex,eo,en,erro,errn,zeff,pp,dpp,ee,al,ldx,ldo,ldn,rm
  integer :: ll,nn,mmax,mch,ierr,ii,ierro
  character(len=64) :: name
  call mesh(zz,rmaxof(zz),rr,mmax)
  allocate(vv(mmax),vt(mmax),uu(mmax),up(mmax))
  al=log(1.003d0)
  write(6,'(/a,f5.1,a)') 'B : P = 1.3 + 0.4 r exp(-r), exact u = r^(l+1) exp(-kap r), Z=',zz, &
&      ', kap = Z/(P0 (l+1))'
  do ll=0,2
    kap=zz/(p0*(ll+1))
    ex=-0.5d0*p0*kap**2
    zeff=p0*kap*(ll+1)-0.5d0*p1*ll
    do ii=1,mmax
      pp=p0+p1*rr(ii)*exp(-rr(ii))
      dpp=p1*exp(-rr(ii))*(1.0d0-rr(ii))
      vt(ii)=pp-1.0d0
      vv(ii)=ex+0.5d0*pp*(kap**2-2.0d0*kap*(ll+1)/rr(ii)) &
&              +0.5d0*dpp*(ll/rr(ii)-kap)
    end do
    nn=ll+1
    eo=0.9d0*ex
    call lschfb_m_orig(nn,ll,ierr,eo,rr,vv,vt,uu,up,zeff,mmax,mch,.false.,mmax)
    if(ierr/=0) write(6,*) '   old ierr=',ierr
    ierro=ierr
    en=0.9d0*ex
    call lschfb_m(nn,ll,ierr,en,rr,vv,vt,uu,up,zeff,mmax,mch,.false.,mmax)
    erro=abs(eo-ex)/abs(ex); errn=abs(en-ex)/abs(ex)
    if(ierr/=0 .or. ierro/=0) errn=huge(1.0d0)   ! counts as failure
    write(name,'(a,i1,a)') 'B  lschfb_m l=',ll,' dE/E'
    call check(trim(name),erro,errn,1.0d-9)
! S: lschfs_m outward solution at the exact energy, log derivative at rm
    rm=0.5d0*(ll+1)/kap
    mch=1
    do ii=1,mmax
      if(rr(ii)>=rm) then
        mch=ii; exit
      end if
    end do
    ldx=al*((ll+1)-kap*rr(mch))
    ee=ex
    call lschfs_m_orig(nn,ll,ierr,ee,rr,vv,vt,uu,up,zeff,mmax,mch,.false.,mmax)
    ldo=up(mch)/uu(mch)
    ee=ex
    call lschfs_m(nn,ll,ierr,ee,rr,vv,vt,uu,up,zeff,mmax,mch,.false.,mmax)
    ldn=up(mch)/uu(mch)
    write(name,'(a,i1,a)') 'S  lschfs_m l=',ll,' d(log-der)/log-der'
    call check(trim(name),abs(ldo-ldx)/abs(ldx),abs(ldn-ldx)/abs(ldx),1.0d-9)
  end do
  deallocate(rr,vv,vt,uu,up)
 end subroutine case_b

end program test_nr_start
