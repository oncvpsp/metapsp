!
! Copyright (c) 1989-2024 by D. R. Hamann, Mat-Sim Research LLC and Rutgers
! University, and M. Verstraete, University of Liege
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

subroutine exc_libxc_m(iexc, al, rho, tau, vxc, vtau, exc, rr, mmax)
!
! Interface to the libxc library using direct C bindings (iso_c_binding).
! Does NOT use the Fortran wrapper module xc_f03_lib_m.
! Supports LDA (family 1), GGA (family 2), and meta-GGA (family 4).
!
! === Encoding of iexc ===
!  iexc < 0 by convention; encoded as iexc = -(id1*1000 + id2), where id1 and
!  id2 are libxc functional IDs (e.g. exchange + correlation separately).
!  Set id2 = 0 when only one combined XC functional is used.
!  Example: iexc = -642645 -> id1=642 (XC_MGGA_C_R2SCAN01),
!                              id2=645 (XC_MGGA_X_R2SCAN01)
!
! === Density and KE density conventions ===
!  The code stores rho = 4*pi * rho_physical and tau = 4*pi * tau_physical.
!  Physical densities rho_loc = rho/(4*pi) and tau_loc = tau/(4*pi) are
!  passed to libxc. tau_physical = (1/2) * sum_i |grad phi_i|^2 in atomic
!  units (Ha/bohr^3), consistent with the libxc convention.
!
! === Output conventions ===
!  exc  : energy per particle epsilon_xc (= libxc zk directly, no rescaling)
!  vxc  : full XC potential including gradient and Laplacian corrections
!  vtau : d(epsilon_xc * rho_phys) / d(tau_phys) (dimensionless); used in
!         the meta-GGA KS equation as the kinetic-energy renormalization
!         1/(1+vtau). Direct libxc output, no rescaling needed.
!
! === Supported functionals ===
!  3D LDA, GGA and meta-GGA exchange, correlation or exchange-correlation
!  functionals; with two ids, one must be exchange and the other correlation
!  (in either order). Hybrids, functionals needing the Laplacian of the
!  density or VV10 non-local correlation, and kinetic-energy functionals stop
!  the program with an ERROR message.
!
! === Debugging floating-point exceptions ===
!  With the environment variable ONCVPSP_LIBXC_PROBE=1 (or 2), every libxc
!  call is repeated point by point with halting disabled, and each grid point
!  that raises IEEE invalid, overflow or divide-by-zero (with 2: also
!  underflow) is written to the file libxc_probe.txt in the run directory,
!  with r, rho, sigma, tau, the reduced gradient s and the iso-orbital
!  indicator alpha. This costs one extra libxc evaluation per call.
!
 use iso_c_binding
 use, intrinsic :: ieee_exceptions
 implicit none

 integer, parameter :: dp = kind(1.0d0)
 real(dp), parameter :: pi = 3.141592653589793238462643383279502884197_dp

 integer, intent(in)  :: mmax, iexc
 real(dp), intent(in) :: al
 real(dp), intent(in) :: rho(mmax), tau(mmax), rr(mmax)
 real(dp), intent(out) :: vxc(mmax), vtau(mmax), exc(mmax)

! libxc integer constants (from xc.h)
 integer(c_int), parameter :: XC_UNPOLARIZED = 1
 integer(c_int), parameter :: XC_FAMILY_LDA  = 1
 integer(c_int), parameter :: XC_FAMILY_GGA  = 2
 integer(c_int), parameter :: XC_FAMILY_MGGA = 4
 integer(c_int), parameter :: XC_EXCHANGE = 0, XC_CORRELATION = 1, &
&                             XC_EXCHANGE_CORRELATION = 2
 integer(c_int), parameter :: XC_FLAGS_3D = 128, XC_FLAGS_VV10 = 1024, &
&                             XC_FLAGS_NEEDS_LAPLACIAN = 32768

! C interfaces to libxc (libxc 6.x: np is size_t)
 interface

   function xc_func_alloc() bind(c, name='xc_func_alloc') result(p)
     import :: c_ptr
     type(c_ptr) :: p
   end function xc_func_alloc

   subroutine xc_func_free(p) bind(c, name='xc_func_free')
     import :: c_ptr
     type(c_ptr), value :: p
   end subroutine xc_func_free

   function xc_func_init(p, functional, nspin) &
&      bind(c, name='xc_func_init') result(ierr)
     import :: c_ptr, c_int
     type(c_ptr),    value :: p
     integer(c_int), value :: functional, nspin
     integer(c_int)        :: ierr
   end function xc_func_init

   subroutine xc_func_end(p) bind(c, name='xc_func_end')
     import :: c_ptr
     type(c_ptr), value :: p
   end subroutine xc_func_end

   function xc_func_get_info(p) &
&      bind(c, name='xc_func_get_info') result(info)
     import :: c_ptr
     type(c_ptr), value :: p
     type(c_ptr)        :: info
   end function xc_func_get_info

   function xc_func_info_get_family(info) &
&      bind(c, name='xc_func_info_get_family') result(fam)
     import :: c_ptr, c_int
     type(c_ptr), value :: info
     integer(c_int)     :: fam
   end function xc_func_info_get_family

   function xc_func_info_get_flags(info) &
&      bind(c, name='xc_func_info_get_flags') result(flags)
     import :: c_ptr, c_int
     type(c_ptr), value :: info
     integer(c_int)     :: flags
   end function xc_func_info_get_flags

   function xc_func_info_get_kind(info) &
&      bind(c, name='xc_func_info_get_kind') result(kind)
     import :: c_ptr, c_int
     type(c_ptr), value :: info
     integer(c_int)     :: kind
   end function xc_func_info_get_kind

   function xc_func_info_get_name(info) &
&      bind(c, name='xc_func_info_get_name') result(cptr)
     import :: c_ptr
     type(c_ptr), value :: info
     type(c_ptr)        :: cptr
   end function xc_func_info_get_name

   subroutine xc_lda_exc_vxc(p, np, rho, zk, vrho) &
&      bind(c, name='xc_lda_exc_vxc')
     import :: c_ptr, c_size_t, c_double
     type(c_ptr),          value :: p
     integer(c_size_t),    value :: np
     real(c_double), intent(in)  :: rho(*)
     real(c_double), intent(out) :: zk(*), vrho(*)
   end subroutine xc_lda_exc_vxc

   subroutine xc_gga_exc_vxc(p, np, rho, sigma, zk, vrho, vsigma) &
&      bind(c, name='xc_gga_exc_vxc')
     import :: c_ptr, c_size_t, c_double
     type(c_ptr),          value :: p
     integer(c_size_t),    value :: np
     real(c_double), intent(in)  :: rho(*), sigma(*)
     real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*)
   end subroutine xc_gga_exc_vxc

   subroutine xc_mgga_exc_vxc(p, np, rho, sigma, lapl, tau, &
&                               zk, vrho, vsigma, vlapl, vtau) &
&      bind(c, name='xc_mgga_exc_vxc')
     import :: c_ptr, c_size_t, c_double
     type(c_ptr),          value :: p
     integer(c_size_t),    value :: np
     real(c_double), intent(in)  :: rho(*), sigma(*), lapl(*), tau(*)
     real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*), vlapl(*), vtau(*)
   end subroutine xc_mgga_exc_vxc

 end interface

! local variables
 integer :: id(2), ifunc, ii
 integer(c_int)    :: id_xc, family, rc_init
 integer(c_size_t) :: np_c
 integer, save :: functprinted = 0
 type(c_ptr) :: func_ptr, info_ptr, name_cptr
 character(kind=c_char, len=1), pointer :: cname(:)
 character(len=256) :: fname
 logical :: fpe_underflow
 integer(c_int)    :: flags, kinds(2)
 logical :: badfunc
! debugging probe (ONCVPSP_LIBXC_PROBE)
 integer, save :: probe_level = -1, probe_unit = -1, ncall = 0
 character(len=8) :: envval
 integer :: ip, envlen, envstat
 logical :: hmode(4), fl(4)
 type(ieee_flag_type), parameter :: probefl(4) = &
&   (/ IEEE_INVALID, IEEE_OVERFLOW, IEEE_DIVIDE_BY_ZERO, IEEE_UNDERFLOW /)
 real(dp) :: s_red, alpha, kf, tau_unif

 real(dp), allocatable :: rho_loc(:), tau_loc(:), sigma(:)
 real(dp), allocatable :: dpr(:), dppr(:), dlap(:)
 real(dp), allocatable :: zk(:), vrho_arr(:), vsigma_arr(:), vtau_arr(:), vlapl_arr(:)
 real(dp), allocatable :: g(:), dg_dr(:), tmp2(:)

! decode iexc: negative by convention, encoded as -(id1*1000 + id2)
 id(1) = abs(iexc) / 1000
 id(2) = abs(iexc) - id(1) * 1000

 print *, "exc_libxc_m: called with iexc=", iexc, "  id=", id(1), id(2)

 allocate(rho_loc(mmax), tau_loc(mmax), sigma(mmax))
 allocate(dpr(mmax), dppr(mmax), dlap(mmax))
 allocate(zk(mmax), vrho_arr(mmax), vsigma_arr(mmax), vtau_arr(mmax), vlapl_arr(mmax))
 allocate(g(mmax), dg_dr(mmax), tmp2(mmax))
! Libxc does not write vlapl for meta-GGAs without XC_FLAGS_NEEDS_LAPLACIAN,
! and vlapl_arr enters vxc below, so it must start at zero.
 vlapl_arr(:) = 0.0d0

! convert from code convention rho = 4*pi*rho_phys to physical density
! tau convention is identical: tau = 4*pi*tau_phys = 4*pi*(1/2)*sum|grad phi_i|^2
 rho_loc(:) = rho(:) / (4.0d0 * pi)
 tau_loc(:) = tau(:) / (4.0d0 * pi)

! compute radial gradient dpr = d(rho_loc)/dr and Laplacian dlap = nabla^2(rho_loc).
! sigma = |grad rho_phys|^2 (spherical symmetry: only radial component).
! dlap is passed to libxc as 'lapl' for meta-GGA functionals.
 call derivs(mmax, rho_loc, al, rr, dpr, dppr, dlap)
 sigma(:) = dpr(:)**2

 np_c = int(mmax, c_size_t)

 if (probe_level < 0) then
   probe_level = 0
   call get_environment_variable('ONCVPSP_LIBXC_PROBE', envval, envlen, envstat)
   if (envstat == 0 .and. envlen > 0) read(envval, *, iostat=envstat) probe_level
   if (envstat /= 0) probe_level = 0
   if (probe_level > 0) then
     open(newunit=probe_unit, file='libxc_probe.txt', status='replace')
     write(probe_unit,'(a)') '# call   id     ip  IOZU            r          rho' // &
&      '        sigma          tau            s        alpha           zk'
     write(6,'(a,i2,a)') '  exc_libxc_m: ONCVPSP_LIBXC_PROBE=', probe_level, &
&      ', IEEE exceptions of libxc written to libxc_probe.txt'
   end if
 end if
 ncall = ncall + 1
 kinds(:) = -1

 vxc(:)  = 0.0d0
 vtau(:) = 0.0d0
 exc(:)  = 0.0d0

! Disable halting on underflow (only) while calling libxc, and restore the
! caller's mode afterwards. Underflow is benign here: e.g. r2SCAN correlation
! contains exp(-p**2/dp2**4), dp2=0.361, which underflows to 0 for reduced
! gradient s > ~1.87 (already at r ~ 4 bohr in Si), and libxc does not guard
! it. With gfortran -ffpe-trap=underflow this would stop the program (as
! SIGILL on macOS ARM64). Invalid, overflow and divide-by-zero are left as
! set by the caller, so genuine NaN/Inf from libxc are still caught.
! The underflows cannot be avoided by filtering the input: they are driven by
! the reduced gradient (s > ~1.8, and s < ~1e-4 at the nucleus and shell
! extrema in the exchange) and by alpha ~ 1, at densities from libxc's own
! thresholds (1e-11 to 1e-15, below which libxc skips the point) up to the
! core (rho ~ 1e2 for Bi), where clamping s or alpha would change the
! functional. See ONCVPSP_LIBXC_PROBE=2 above to list them.
 call ieee_get_halting_mode(IEEE_UNDERFLOW, fpe_underflow)
 call ieee_set_halting_mode(IEEE_UNDERFLOW, .false.)

 do ifunc = 1, 2
   if (id(ifunc) == 0) cycle

   id_xc    = int(id(ifunc), c_int)
   func_ptr = xc_func_alloc()
   rc_init  = xc_func_init(func_ptr, id_xc, XC_UNPOLARIZED)
   if (rc_init /= 0) then
     write(6,'(/a,i6,a,i4)') &
&      'ERROR exc_libxc_m: xc_func_init failed for libxc id ', id(ifunc), ', rc=', rc_init
     stop
   end if

   info_ptr = xc_func_get_info(func_ptr)
   family   = xc_func_info_get_family(info_ptr)
   flags    = xc_func_info_get_flags(info_ptr)
   kinds(ifunc) = xc_func_info_get_kind(info_ptr)

   name_cptr = xc_func_info_get_name(info_ptr)
   call c_f_pointer(name_cptr, cname, [256])
   fname = ' '
   do ii = 1, 256
     if (cname(ii) == c_null_char) exit
     fname(ii:ii) = cname(ii)
   end do
   if (functprinted == 0) then
     write(6,'(a,i6,2a)') '  exc_libxc_m: functional ', id(ifunc), &
&      ': ', trim(fname)
   end if

! reject what this interface cannot treat correctly
   badfunc = .true.
   if (family /= XC_FAMILY_LDA .and. family /= XC_FAMILY_GGA .and. &
&      family /= XC_FAMILY_MGGA) then
     write(6,'(/a,i6,3a,i4,a)') 'ERROR exc_libxc_m: libxc functional ', id(ifunc), &
&      ' (', trim(fname), ') has family ', family, &
&      '; only LDA, GGA and meta-GGA are supported (no hybrids)'
   else if (iand(flags, XC_FLAGS_NEEDS_LAPLACIAN) /= 0) then
     write(6,'(/a,i6,3a)') 'ERROR exc_libxc_m: libxc functional ', id(ifunc), &
&      ' (', trim(fname), ') depends on the Laplacian of the density, not supported'
   else if (iand(flags, XC_FLAGS_VV10) /= 0) then
     write(6,'(/a,i6,3a)') 'ERROR exc_libxc_m: libxc functional ', id(ifunc), &
&      ' (', trim(fname), ') needs VV10 non-local correlation, not supported'
   else if (iand(flags, XC_FLAGS_3D) == 0) then
     write(6,'(/a,i6,3a)') 'ERROR exc_libxc_m: libxc functional ', id(ifunc), &
&      ' (', trim(fname), ') is not a 3D functional'
   else if (kinds(ifunc) /= XC_EXCHANGE .and. kinds(ifunc) /= XC_CORRELATION .and. &
&           kinds(ifunc) /= XC_EXCHANGE_CORRELATION) then
     write(6,'(/a,i6,3a)') 'ERROR exc_libxc_m: libxc functional ', id(ifunc), &
&      ' (', trim(fname), ') is not an exchange or correlation functional'
   else
     badfunc = .false.
   end if
   if (badfunc) stop

! optional debugging probe: point-by-point evaluation, halting disabled
   if (probe_level > 0) then
     call ieee_get_halting_mode(probefl, hmode)
     call ieee_set_halting_mode(probefl, .false.)
     do ip = 1, mmax
       call ieee_set_flag(probefl, .false.)
       select case (family)
       case (XC_FAMILY_LDA)
         call xc_lda_exc_vxc(func_ptr, 1_c_size_t, rho_loc(ip), zk(ip), vrho_arr(ip))
       case (XC_FAMILY_GGA)
         call xc_gga_exc_vxc(func_ptr, 1_c_size_t, rho_loc(ip), sigma(ip), &
&                            zk(ip), vrho_arr(ip), vsigma_arr(ip))
       case (XC_FAMILY_MGGA)
         call xc_mgga_exc_vxc(func_ptr, 1_c_size_t, rho_loc(ip), sigma(ip), dlap(ip), &
&                             tau_loc(ip), zk(ip), vrho_arr(ip), vsigma_arr(ip), &
&                             vlapl_arr(ip), vtau_arr(ip))
       end select
       call ieee_get_flag(probefl, fl)
       if (probe_level < 2) fl(4) = .false.
       if (any(fl)) then
         s_red = 0.0d0; alpha = 0.0d0
         if (rho_loc(ip) > 0.0d0) then
           kf = (3.0d0*pi**2*rho_loc(ip))**(1.0d0/3.0d0)
           s_red = sqrt(sigma(ip))/(2.0d0*kf*rho_loc(ip))
           tau_unif = 0.3d0*(3.0d0*pi**2)**(2.0d0/3.0d0)*rho_loc(ip)**(5.0d0/3.0d0)
           alpha = (tau_loc(ip) - sigma(ip)/(8.0d0*rho_loc(ip)))/tau_unif
         end if
         write(probe_unit,'(i6,i5,i7,2x,4l1,1p,7e13.4)') ncall, id(ifunc), ip, fl, &
&          rr(ip), rho_loc(ip), sigma(ip), tau_loc(ip), s_red, alpha, zk(ip)
       end if
     end do
     flush(probe_unit)
     call ieee_set_flag(probefl, .false.)
     call ieee_set_halting_mode(probefl, hmode)
     vlapl_arr(:) = 0.0d0
   end if

   select case (family)

   case (XC_FAMILY_LDA)
!  libxc returns:
!    zk   = epsilon_xc (energy per particle)
!    vrho = d(epsilon_xc * rho_phys)/d(rho_phys) = full LDA XC potential
     call xc_lda_exc_vxc(func_ptr, np_c, rho_loc(1), zk(1), vrho_arr(1))
     vxc(:) = vxc(:) + vrho_arr(:)
     exc(:) = exc(:) + zk(:)

   case (XC_FAMILY_GGA)
!  libxc returns:
!    zk      = epsilon_xc (energy per particle)
!    vrho    = d(epsilon_xc * rho_phys)/d(rho_phys)  [partial, sigma fixed]
!    vsigma  = d(epsilon_xc * rho_phys)/d(sigma),    sigma = |grad rho_phys|^2
!  Full GGA potential in spherical symmetry:
!    v_xc = vrho - (1/r^2) d/dr[ r^2 * 2 * vsigma * d(rho_phys)/dr ]
!         = vrho - 2 * d(g)/dr - 4 * g/r,   with g = vsigma * dpr
     call xc_gga_exc_vxc(func_ptr, np_c, rho_loc(1), sigma(1), &
&                         zk(1), vrho_arr(1), vsigma_arr(1))
     g(:) = vsigma_arr(:) * dpr(:)
     call derivs(mmax, g, al, rr, dg_dr, tmp2, dlap)
     vxc(:) = vxc(:) + vrho_arr(:) - 2.0d0*dg_dr(:) - 4.0d0*g(:)/rr(:)
     exc(:) = exc(:) + zk(:)

   case (XC_FAMILY_MGGA)
!  dlap still holds nabla^2(rho_loc) from the first derivs call above.
!  libxc returns:
!    zk      = epsilon_xc (energy per particle)
!    vrho    = d(epsilon_xc * rho_phys)/d(rho_phys)  [partial]
!    vsigma  = d(epsilon_xc * rho_phys)/d(sigma)
!    vlapl   = d(epsilon_xc * rho_phys)/d(nabla^2 rho_phys) [zero for tau-mGGA]
!    vtau    = d(epsilon_xc * rho_phys)/d(tau_phys)  [dimensionless]
     call xc_mgga_exc_vxc(func_ptr, np_c, rho_loc(1), sigma(1), dlap(1), &
&                          tau_loc(1), zk(1), vrho_arr(1), vsigma_arr(1), &
&                          vlapl_arr(1), vtau_arr(1))
!  GGA-like gradient correction (same form as GGA case above)
     g(:) = vsigma_arr(:) * dpr(:)
     call derivs(mmax, g, al, rr, dg_dr, tmp2, dlap)
     vxc(:) = vxc(:) + vrho_arr(:) - 2.0d0*dg_dr(:) - 4.0d0*g(:)/rr(:)
!  Laplacian correction: v_xc += nabla^2(vlapl)
!  (dlap from previous derivs call is now safe to reuse as scratch)
     call derivs(mmax, vlapl_arr, al, rr, tmp2, dppr, dlap)
     vxc(:)  = vxc(:)  + dlap(:)
     exc(:)  = exc(:)  + zk(:)
     vtau(:) = vtau(:) + vtau_arr(:)

   case default
!    not reached: other families are rejected above
     stop

   end select

   call xc_func_end(func_ptr)
   call xc_func_free(func_ptr)

 end do

! two functionals: one exchange and one correlation, in either order
 if (id(1) /= 0 .and. id(2) /= 0) then
   if (.not. ((kinds(1) == XC_EXCHANGE .and. kinds(2) == XC_CORRELATION) .or. &
&             (kinds(1) == XC_CORRELATION .and. kinds(2) == XC_EXCHANGE))) then
     write(6,'(/a,i8,a,2i6,a)') 'ERROR exc_libxc_m: iexc=', iexc, ' combines libxc ids', &
&      id(1), id(2), ' that are not one exchange and one correlation functional'
     stop
   end if
 end if

! Restore caller's underflow halting mode
 call ieee_set_halting_mode(IEEE_UNDERFLOW, fpe_underflow)

 if (functprinted == 0) functprinted = 1

 deallocate(rho_loc, tau_loc, sigma)
 deallocate(dpr, dppr, dlap)
 deallocate(zk, vrho_arr, vsigma_arr, vtau_arr, vlapl_arr)
 deallocate(g, dg_dr, tmp2)

end subroutine exc_libxc_m

subroutine libxc_info(libxc_id, libxc_name, libxc_type)
!
! Return the libxc descriptive name and the kind of functional (as a PSML
! "type" string: exchange, correlation, exchange-correlation or kinetic)
! for libxc functional number libxc_id. Used for PSML output.
!
 use iso_c_binding
 implicit none

 integer, intent(in)           :: libxc_id
 character(len=*), intent(out) :: libxc_name, libxc_type

! libxc integer constants (from xc.h)
 integer(c_int), parameter :: XC_UNPOLARIZED          = 1
 integer(c_int), parameter :: XC_EXCHANGE             = 0
 integer(c_int), parameter :: XC_CORRELATION          = 1
 integer(c_int), parameter :: XC_EXCHANGE_CORRELATION = 2
 integer(c_int), parameter :: XC_KINETIC              = 3

 interface

   function xc_func_alloc() bind(c, name='xc_func_alloc') result(p)
     import :: c_ptr
     type(c_ptr) :: p
   end function xc_func_alloc

   subroutine xc_func_free(p) bind(c, name='xc_func_free')
     import :: c_ptr
     type(c_ptr), value :: p
   end subroutine xc_func_free

   function xc_func_init(p, functional, nspin) &
&      bind(c, name='xc_func_init') result(ierr)
     import :: c_ptr, c_int
     type(c_ptr),    value :: p
     integer(c_int), value :: functional, nspin
     integer(c_int)        :: ierr
   end function xc_func_init

   subroutine xc_func_end(p) bind(c, name='xc_func_end')
     import :: c_ptr
     type(c_ptr), value :: p
   end subroutine xc_func_end

   function xc_func_get_info(p) &
&      bind(c, name='xc_func_get_info') result(info)
     import :: c_ptr
     type(c_ptr), value :: p
     type(c_ptr)        :: info
   end function xc_func_get_info

   function xc_func_info_get_kind(info) &
&      bind(c, name='xc_func_info_get_kind') result(kind)
     import :: c_ptr, c_int
     type(c_ptr), value :: info
     integer(c_int)     :: kind
   end function xc_func_info_get_kind

   function xc_func_info_get_name(info) &
&      bind(c, name='xc_func_info_get_name') result(cptr)
     import :: c_ptr
     type(c_ptr), value :: info
     type(c_ptr)        :: cptr
   end function xc_func_info_get_name

 end interface

 integer :: ii
 integer(c_int) :: rc_init
 type(c_ptr) :: func_ptr, info_ptr, name_cptr
 character(kind=c_char, len=1), pointer :: cname(:)

 libxc_name = 'unknown'
 libxc_type = 'unknown'

 func_ptr = xc_func_alloc()
 rc_init  = xc_func_init(func_ptr, int(libxc_id, c_int), XC_UNPOLARIZED)
 if (rc_init /= 0) then
   write(6,'(a,i6,a,i4)') &
&    '  libxc_info: xc_func_init failed for id ', libxc_id, ', rc=', rc_init
   call xc_func_free(func_ptr)
   return
 end if

 info_ptr = xc_func_get_info(func_ptr)

 name_cptr = xc_func_info_get_name(info_ptr)
 call c_f_pointer(name_cptr, cname, [len(libxc_name)])
 libxc_name = ' '
 do ii = 1, len(libxc_name)
   if (cname(ii) == c_null_char) exit
   libxc_name(ii:ii) = cname(ii)
 end do

 select case (xc_func_info_get_kind(info_ptr))
 case (XC_EXCHANGE)
   libxc_type = 'exchange'
 case (XC_CORRELATION)
   libxc_type = 'correlation'
 case (XC_EXCHANGE_CORRELATION)
   libxc_type = 'exchange-correlation'
 case (XC_KINETIC)
   libxc_type = 'kinetic'
 end select

 call xc_func_end(func_ptr)
 call xc_func_free(func_ptr)

end subroutine libxc_info
