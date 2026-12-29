module VectorDouble
  use LinAlgParameters
  implicit none

  public :: DVec
  public :: VectorCopyD
  public :: VectorSumD
  public :: VectorSubtractD
  public :: VectorScaleRD
  public :: VectorScaleLD
  public :: VectorDivideD
  public :: InnerProductD

  private :: IniV
  private :: zeros
  private :: FinV
  private :: VectorPrint
  private :: GetRandomVector
  private :: Nrm
  private :: Nrm2
  private :: block_dvec


  type :: DVec
    real(dp), allocatable :: V(:)
    integer :: n_size=0
  contains
    procedure :: Ini => iniV
    procedure :: zeros
    procedure :: Fin => FinV
    procedure :: prt => VectorPrint
    procedure :: Random => GetRandomVector
    procedure :: blk => block_dvec
    procedure :: Nrm
    procedure :: Nrm2
  end type DVec
contains
  subroutine IniV(a, n)
    class(DVec), intent(inout) :: a
    integer(kp), intent(in) :: n
    if(allocated(a%V)) deallocate(a%V)
    a%n_size = max(0,n)
    allocate(a%V(a%n_size))
  end subroutine IniV

  subroutine zeros(a, n)
    class(DVec), intent(inout) :: a
    integer(kp), intent(in) :: n
    call a%ini(n)
    a%v(:) = 0.d0
  end subroutine zeros

  subroutine FinV(a)
    class(DVec), intent(inout) :: a
    if(allocated(a%V)) deallocate(a%V)
    a%n_size = 0
  end subroutine FinV

  subroutine VectorCopyD(b, a)
    type(DVec), intent(inout) :: b
    type(DVec), intent(in) :: a
    if(allocated(a%v)) then
      b%v = a%v
      b%n_size = size(b%v)
    else
      call b%ini(0)
    end if
  end subroutine VectorCopyD

  type(DVec) function VectorSumD(a, b) result(c)
    type(DVec), intent(in) :: a, b
    integer(kp) :: n
    if(a%n_size /= b%n_size) then
      write(error_unit,'(a)') 'Error in DVectorSum'
      stop 1
    end if
    n = a%n_size
    call VectorCopyD(c, a)
    if(n < 1) return
    call daxpy(n, 1.d0, b%v, 1, c%v, 1)
  end function VectorSumD

  type(DVec) function VectorSubtractD(a, b) result(c)
    type(DVec), intent(in) :: a, b
    integer(kp) :: n
    if(a%n_size /= b%n_size) then
      write(error_unit,'(a)') 'Error in DVectorSubtract'
      stop 1
    end if
    n = a%n_size
    call VectorCopyD(c, a)
    if(n < 1) return
    call daxpy(n, -1.d0, b%v, 1, c%v, 1)
  end function VectorSubtractD

  type(DVec) function VectorScaleRD(a, b) result(c)
    type(DVec), intent(in) :: a
    real(dp), intent(in) :: b
    integer(kp) :: n
    n = a%n_size
    call VectorCopyD(c, a)
    if(n < 1) return
    call dscal(n, b, c%v, 1)
  end function VectorScaleRD

  type(DVec) function VectorScaleLD(b, a) result(c)
    type(DVec), intent(in) :: a
    real(dp), intent(in) :: b
    integer(kp) :: n
    n = a%n_size
    call VectorCopyD(c, a)
    if(n < 1) return
    call dscal(n, b, c%v, 1)
  end function VectorScaleLD

  type(DVec) function VectorDivideD(a, b) result(c)
    type(DVec), intent(in) :: a
    real(dp), intent(in) :: b
    integer(kp) :: n
    n = a%n_size
    call VectorCopyD(c, a)
    if(n < 1) return
    call dscal(n, 1.d0 / b, c%v, 1)
  end function VectorDivideD

  real(dp) function InnerProductD(a, b) result(c)
    type(DVec), intent(in) :: a, b
    integer(kp) :: n
    real(dp) :: ddot
    if(a%n_size /= b%n_size) then
      write(error_unit,'(a)') 'Error in InnerProduct'
      stop 1
    end if
    n = a%n_size
    c = 0.d0
    if(n < 1) return
    c = ddot(n, a%v, 1, b%v, 1)
  end function InnerProductD

  real(dp) function Nrm(a) result(b)
    class(DVec), intent(in) :: a
    integer(kp) :: n
    real(dp) :: dnrm2
    b = 0.d0
    n = a%n_size
    if(n < 1) return
    b = dnrm2(n, a%v, 1)
  end function Nrm

  real(dp) function Nrm2(a) result(b)
    class(DVec), intent(in) :: a
    integer(kp) :: n
    real(dp) :: ddot
    b = 0.d0
    n = a%n_size
    if(n < 1) return
    b = ddot(n, a%v, 1, a%v, 1)
  end function Nrm2

  subroutine VectorPrint(this, msg, iunit, binary)
    class(DVec),intent(in)::this
    integer(kp) :: i, n, unt
    integer(kp), intent(in), optional :: iunit
    character(*), intent(in), optional :: msg
    logical, intent(in), optional :: binary
    logical :: bin

    if(this%n_size < 1) return
    unt = 6
    if(present(iunit)) unt = iunit

    bin = .false.
    if(present(binary)) bin = binary

    if(bin) then
      write(unt) this%v
    else
      if(present(msg)) write(unt,*) msg
      if(unt == 6) then
        write(unt,'(10f10.4)') this%v(:)
      else
        n = size(this%v, 1)
        do i = 1, n
          write(unt,'(10f10.4)') this%v(i)
        end do
      end if
    end if
  end subroutine VectorPrint

  subroutine GetRandomVector(v, n, dist)
    ! idist = 1: uniform (0, 1)
    ! idist = 2: uniform (-1, 1)
    ! idist = 3: standard normal
    class(DVec), intent(inout) :: v
    integer(kp), intent(in) :: n
    integer(kp), intent(in), optional :: dist
    integer(kp) :: idist
    call v%ini(n)
    if(n < 1) return
    idist = 3
    if(present(dist)) idist = dist
    if(idist < 1 .or. idist > 3) then
      write(error_unit,'(a)') 'Error in GetRandomVector: invalid distribution'
      stop 1
    end if
    call dlarnv(idist, iseed, n, v%v)
  end subroutine GetRandomVector

  function block_dvec(this, n1, n2) result(r)
    class(DVec), intent(in) :: this
    type(DVec) :: r
    integer(kp), intent(in) :: n1, n2
    integer(kp) :: n
    if(n2 < n1) then
      call r%ini(0)
      return
    end if
    if(n1 < 1 .or. n2 > this%n_size) then
      write(error_unit,'(a)') 'Error in vector block: index out of bounds'
      stop 1
    end if
    n = n2 - n1 + 1
    call r%ini(n)
    r%v(:) = this%v(n1:n2)
  end function block_dvec
end module VectorDouble
