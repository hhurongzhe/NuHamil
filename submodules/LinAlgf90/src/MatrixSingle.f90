module MatrixSingle
  use LinAlgParameters
  implicit none

  public :: SMat
  public :: MatrixCopyS
  public :: MatrixProductS
  public :: MatrixSumS
  public :: MatrixSubtractS
  public :: MatrixScaleLS
  public :: MatrixScaleRS
  public :: MatrixScaleDivideS

  private :: IniM
  private :: zeros
  private :: FinM
  private :: eye
  private :: Trans
  private :: Inverse
  private :: Det
  private :: GetRandomMatrix
  private :: MatrixPrint
  private :: DiagMat
  private :: block_SMat

  type :: SMat
    real(sp), allocatable :: M(:,:)
    integer :: n_row=0
    integer :: n_col=0
  contains
    procedure :: Ini => IniM
    procedure :: Fin => FinM
    procedure :: zeros
    procedure :: eye
    procedure :: T => Trans
    procedure :: Inv => Inverse
    procedure :: Det
    procedure :: Random => GetRandomMatrix
    procedure :: blk => block_SMat
    procedure :: prt => MatrixPrint
    procedure :: DiagMat
  end type SMat
contains
  subroutine iniM(a, m, n)
    class(SMat), intent(inout) :: a
    integer(kp), intent(in) :: m,n
    if(allocated(a%m)) deallocate(a%m)
    a%n_row = max(0,m)
    a%n_col = max(0,n)
    allocate(a%m(a%n_row,a%n_col))
  end subroutine iniM

  subroutine zeros(a, m, n)
    class(SMat), intent(inout) :: a
    integer(kp), intent(in) :: m,n
    call a%ini(m,n)
    a%m(:,:) = 0.0
  end subroutine zeros

  subroutine eye(a, n)
    class(SMat), intent(inout) :: a
    integer(kp), intent(in) :: n
    integer(kp) :: i
    call a%zeros(n,n)
    do i = 1, n
      a%m(i,i) = 1.0
    end do
  end subroutine eye

  subroutine FinM(a)
    class(SMat), intent(inout) :: a
    if(allocated(a%m)) deallocate(a%m)
    a%n_row = 0
    a%n_col = 0
  end subroutine FinM

  subroutine MatrixCopyS(b, a)
    type(SMat), intent(inout) :: b
    type(SMat), intent(in) :: a
    if(allocated(a%m)) then
      b%m = a%m
      b%n_row = size(b%m,1)
      b%n_col = size(b%m,2)
    else
      call b%ini(0,0)
    end if
  end subroutine MatrixCopyS

  type(SMat) function MatrixProductS(a, b) result(c)
    type(SMat), intent(in) :: a, b
    integer(kp) :: m, k, n
    m = a%n_row
    k = a%n_col
    if(a%n_col /= b%n_row) then
      write(error_unit, '(a)') 'Error in MatrixProduct'
      stop 1
    end if
    n = b%n_col
    if(min(m,n,k) < 1) then
      call c%zeros(m,n)
      return
    end if
    call c%Ini(m,n)
    call sgemm('n','n',m,n,k,1.0,a%m,m,b%m,k,0.0,c%m,m)
  end function MatrixProductS

  type(SMat) function MatrixSumS(a, b) result(c)
    type(SMat), intent(in) :: a, b
    integer(kp) :: m, n, i
    if(a%n_row /= b%n_row .or. a%n_col /= b%n_col) then
      write(error_unit, '(a)') 'Error in MatrixSumS'
      stop 1
    end if
    m = a%n_row
    n = a%n_col
    call MatrixCopyS(c, a)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call saxpy(m, 1.0, b%m(:,i), 1, c%m(:,i), 1)
    end do
  end function MatrixSumS

  type(SMat) function MatrixSubtractS(a, b) result(c)
    type(SMat), intent(in) :: a, b
    integer(kp) :: m, n, i
    if(a%n_row /= b%n_row .or. a%n_col /= b%n_col) then
      write(error_unit, '(a)') 'Error in MatrixSubtractS'
      stop 1
    end if
    m = a%n_row
    n = a%n_col
    call MatrixCopyS(c, a)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call saxpy(m, -1.0, b%m(:,i), 1, c%m(:,i), 1)
    end do
  end function MatrixSubtractS

  type(SMat) function MatrixScaleLS(b, a) result(c)
    type(SMat), intent(in) :: b
    real(sp), intent(in) :: a
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyS(c, b)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call sscal(m, a, c%m(:,i), 1)
    end do
  end function MatrixScaleLS

  type(SMat) function MatrixScaleRS(a, b) result(c)
    type(SMat), intent(in) :: b
    real(sp), intent(in) :: a
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyS(c, b)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call sscal(m, a, c%m(:,i), 1)
    end do
  end function MatrixScaleRS

  type(SMat) function MatrixScaleDivideS(b, a) result(c)
    type(SMat), intent(in) :: b
    real(sp), intent(in) :: a
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyS(c, b)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call sscal(m, 1.0 / a, c%m(:,i), 1)
    end do
  end function MatrixScaleDivideS

  type(SMat) function Trans(a) result(b)
    class(SMat), intent(in) :: a
    integer(kp) :: n, m
    m = a%n_row
    n = a%n_col
    call b%Ini(n,m)
    if(m < 1 .or. n < 1) return
    b%M = transpose(a%M)
  end function Trans

  type(SMat) function inverse(r) result(s)
    class(SMat), intent(in) :: r
    real(sp), allocatable :: work(:)
    real(sp) :: query(1)
    integer(kp), allocatable :: ipvt(:)
    integer(kp) :: info, n
    n = r%n_row
    if(n /= r%n_col .or. n < 1) then
      call s%ini(0,0)
      return
    end if
    call MatrixCopyS(s,r)
    allocate(ipvt(n))
    call sgetrf(n,n,s%m,n,ipvt,info)
    if(info == 0) then
      call sgetri(n,s%m,n,ipvt,query,-1,info)
      call check_lapack('sgetri workspace query',info)
      allocate(work(int(query(1))))
      call sgetri(n,s%m,n,ipvt,work,size(work),info)
    end if
    ! Never expose partial LU factors as an inverse.
    if(info /= 0) call s%ini(0,0)
  end function inverse

  real(sp) function Det(r) result(d)
    class(SMat), intent(in) :: r
    integer(kp) :: n, i, info
    real(sp), allocatable :: a(:,:)
    integer(kp), allocatable :: ipiv(:)
    d = 0.0
    n = r%n_row
    if(n /= r%n_col .or. n < 1) return
    allocate(ipiv(n), a(n,n))
    a = r%m
    call sgetrf(n, n, a, n, ipiv, info)
    if(info > 0) return  ! Singular factorization.
    call check_lapack('sgetrf',info)
    d = 1.0
    do i = 1, n
      if(ipiv(i) .ne. i) then
        d = -d * a(i, i)
      else
        d = d * a(i, i)
      end if
    end do
    deallocate(ipiv, a)
  end function Det

  subroutine MatrixPrint(this, msg, iunit, binary)
    class(SMat), intent(in) :: this
    integer, intent(in), optional :: iunit
    character(*), intent(in), optional :: msg
    logical, intent(in), optional :: binary
    logical :: bin
    character(32) :: cfmt
    integer(kp) :: i, j, n, m
    integer :: unt

    if(this%n_row<1 .or. this%n_col<1) return

    unt = 6
    if(present(iunit)) unt = iunit

    bin = .false.
    if(present(binary)) bin = binary

    if(bin) then
      write(unt) this%m
    else
      if(present(msg)) write(unt,*) msg
      n = this%n_row
      m = this%n_col
      if(unt == 6) then
        write(cfmt,'("(",i0,"f10.4)")') m
        do i=1,n
          write(unt,cfmt) this%m(i,:)
        end do
      else
        do i=1,n
          do j=1,m
            write(unt,'(2i8,f14.6)') i,j,this%m(i,j)
          end do
        end do
      end if
    end if
  end subroutine MatrixPrint

  function block_SMat(this, m1, m2, n1, n2) result(r)
    class(SMat), intent(in) :: this
    type(SMat) :: r
    integer(kp), intent(in) :: m1, m2, n1, n2
    integer(kp) :: m, n
    m = m2 - m1 + 1
    n = n2 - n1 + 1
    if(m < 1 .or. n < 1) then
      call r%ini(m,n)
      return
    end if
    if(m1 < 1 .or. m2 > this%n_row .or. n1 < 1 .or. n2 > this%n_col) then
      write(error_unit,'(a)') 'Error in matrix block: index out of bounds'
      stop 1
    end if
    call r%ini(m,n)
    r%m(:,:) = this%m(m1:m2,n1:n2)
  end function block_SMat

  subroutine GetRandomMatrix(mat, m, n)
    use VectorSingle, only: SVec
    class(SMat), intent(inout) :: mat
    integer(kp), intent(in) :: m, n
    integer(kp) :: i
    type(SVec) :: v
    call mat%ini(m,n)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call v%Random(m)
      mat%m(:,i) = v%v(:)
      call v%fin()
    end do
  end subroutine GetRandomMatrix

  subroutine DiagMat(b, a)
    use VectorSingle, only: SVec
    class(SMat), intent(inout) :: b
    type(SVec), intent(in) :: a
    integer(kp) :: n, i
    n = a%n_size
    call b%zeros(n,n)
    do i = 1, n
      b%M(i,i) = a%V(i)
    end do
  end subroutine DiagMat

end module MatrixSingle
