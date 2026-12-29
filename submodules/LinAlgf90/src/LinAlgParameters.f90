module LinAlgParameters
  use, intrinsic :: iso_fortran_env
  implicit none
  ! Kind selectors available with the project's Fortran 2003 build.
  integer, parameter :: dp = selected_real_kind(15,307)
  integer, parameter :: sp = selected_real_kind(6,37)
  integer, parameter :: kp = selected_int_kind(9)
  ! Store the same seed in base 4096 with each digit in [0,4095].
  integer :: iseed(4) = (/3240, 145, 1903, 1093/)
contains
  subroutine check_lapack(routine, info)
    character(*), intent(in) :: routine
    integer(kp), intent(in) :: info
    if(info /= 0) then
      write(error_unit,'(a,a,a,i0)') 'Error in ', routine, ': info = ', info
      stop 1
    end if
  end subroutine check_lapack
end module LinAlgParameters
