!
! Copyright (c) 2026 metapsp contributors.  GPL v3 or later (see the other
! source files).
!
!=============================================================================
! module m_pspfiles: where the pseudopotential files are written
!
! Command-line option  -o <radix>:  the psp8, UPF and PSML outputs go to the
! files <radix>.psp8, <radix>.upf, <radix>.psml (the run scripts pass the
! radix of the .out file, e.g. runm.sh: -o <prefix>_m), and the output gets a
! line "<type> file written: <file>" for each.  Without -o they are written
! to the standard output as before, between the lines "Begin PSPCODE8" /
! "Begin PSP_UPF" and "END_PSP" (PSML: from "<?xml" to "</psml>").
!
! pspfiles_init  reads the option (call once, at the start of the program)
! psp_open       returns the unit for a file type ('psp8', 'upf'): 6 without
!                a radix, else a new unit on <radix>.<type>
! psp_close      closes it and reports the file in the output
! psp_radix      the radix ('' without -o)
!=============================================================================
module m_pspfiles

 implicit none
 private

 character(len=256), public, protected, save :: psp_radix = ''
 public :: pspfiles_init, psp_open, psp_close, psp_note

contains

 subroutine pspfiles_init()
  use m_getopts, only : getopts
  character(len=256) :: opt_arg
  character(len=10)  :: opt_name
  integer :: n_opts, iostat

  psp_radix = ''
  n_opts = 0
  do
! the PSML options (-w, -c, -r spec) are read by m_psmlout:get_psml_options
    call getopts('o:wr:c',opt_name,opt_arg,n_opts,iostat)
    if (iostat /= 0) exit
    select case(opt_name)
    case ('o')
      psp_radix = adjustl(opt_arg)
    case ('w', 'r', 'c')
    case default
      write(0,*) "Invalid option: ", trim(opt_arg)
      write(0,*) "Usage: oncvpsp... [-o radix] [-c -w -r spec] < input > output"
      write(0,*) " -o radix : write the pseudopotential files to radix.psp8,"
      write(0,*) "            radix.upf, radix.psml (default: standard output)"
      stop
    end select
  end do
 end subroutine pspfiles_init

 subroutine psp_open(ftype,lun)
  character(len=*), intent(in) :: ftype
  integer, intent(out) :: lun
  integer :: ios
  if (len_trim(psp_radix) == 0) then
    lun = 6
    return
  end if
  open(newunit=lun, file=trim(psp_radix)//'.'//trim(ftype), form='formatted', &
&      status='replace', action='write', iostat=ios)
  if (ios /= 0) then
    write(6,'(/3a)') 'ERROR m_pspfiles: cannot open ', trim(psp_radix)//'.'//trim(ftype), &
&     ' - stopping'
    stop
  end if
 end subroutine psp_open

 subroutine psp_close(ftype,lun)
  character(len=*), intent(in) :: ftype
  integer, intent(in) :: lun
  if (lun == 6) return
  close(lun)
  call psp_note(ftype)
 end subroutine psp_close

! the line reporting a file in the output (also used for PSML, written by wxml)
 subroutine psp_note(ftype)
  character(len=*), intent(in) :: ftype
  if (len_trim(psp_radix) == 0) return
  write(6,'(/4a)') trim(ftype), ' file written: ', trim(psp_radix)//'.'//trim(ftype)
 end subroutine psp_note

end module m_pspfiles
