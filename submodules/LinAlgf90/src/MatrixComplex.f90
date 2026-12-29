module MatrixComplex
  use LinAlgParameters
  implicit none
  public :: CMat
  public :: MatrixCopyC
  public :: MatrixProductC
  public :: MatrixSumC
  public :: MatrixSubtractC
  public :: MatrixScaleLC
  public :: MatrixScaleRC
  public :: MatrixScaleDivideC

  private :: IniM
  private :: FinM
  private :: zeros
  private :: eye
  private :: Trans
  private :: ComplexConjugate
  private :: HermiteConjugate
  private :: Inverse
  private :: Det
  private :: GetRandomMatrix
  private :: MatrixPrint
  private :: DiagMat
  private :: block_cmat

  type :: CMat
    complex(dp), allocatable :: M(:,:)
    integer :: n_row=0
    integer :: n_col=0
  contains
    procedure :: Ini => IniM
    procedure :: Fin => FinM
    procedure :: zeros
    procedure :: eye
    procedure :: T => Trans
    procedure :: C => ComplexConjugate
    procedure :: H => HermiteConjugate
    procedure :: Inv => Inverse
    procedure :: blk => block_cmat
    procedure :: Det
    procedure :: Random => GetRandomMatrix
    procedure :: prt => MatrixPrint
    procedure :: DiagMat
  end type CMat
contains
  subroutine iniM(a, m, n)
    class(CMat), intent(inout) :: a
    integer(kp), intent(in) :: m,n
    if(allocated(a%m)) deallocate(a%m)
    a%n_row = max(0,m)
    a%n_col = max(0,n)
    allocate(a%m(a%n_row,a%n_col))
  end subroutine iniM

  subroutine zeros(a, m, n)
    class(CMat), intent(inout) :: a
    integer(kp), intent(in) :: m,n
    call a%ini(m,n)
    a%m(:,:) = (0.d0,0.d0)
  end subroutine zeros

  subroutine eye(a, n)
    class(CMat), intent(inout) :: a
    integer(kp), intent(in) :: n
    integer(kp) :: i
    call a%zeros(n,n)
    do i = 1, n
      a%m(i,i) = (1.d0, 0.d0)
    end do
  end subroutine eye

  subroutine FinM(a)
    class(CMat), intent(inout) :: a
    if(allocated(a%m)) deallocate(a%m)
    a%n_row = 0
    a%n_col = 0
  end subroutine FinM

  subroutine MatrixCopyC(b, a)
    type(CMat), intent(inout) :: b
    type(CMat), intent(in) :: a
    if(allocated(a%m)) then
      b%m = a%m
      b%n_row = size(b%m,1)
      b%n_col = size(b%m,2)
    else
      call b%ini(0,0)
    end if
  end subroutine MatrixCopyC

  type(CMat) function MatrixProductC(a, b) result(c)
    type(CMat), intent(in) :: a, b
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
    call zgemm('n','n',m,n,k,(1.d0,0.d0),a%m,m,b%m,k,(0.d0,0.d0),c%m,m)
  end function MatrixProductC

  type(CMat) function MatrixSumC(a, b) result(c)
    type(CMat), intent(in) :: a, b
    integer(kp) :: m, n, i
    if(a%n_row /= b%n_row .or. a%n_col /= b%n_col) then
      write(error_unit, '(a)') 'Error in MatrixSumC'
      stop 1
    end if
    m = a%n_row
    n = a%n_col
    call MatrixCopyC(c, a)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call zaxpy(m, (1.d0,0.d0), b%m(:,i), 1, c%m(:,i), 1)
    end do
  end function MatrixSumC

  type(CMat) function MatrixSubtractC(a, b) result(c)
    type(CMat), intent(in) :: a, b
    integer(kp) :: m, n, i
    if(a%n_row /= b%n_row .or. a%n_col /= b%n_col) then
      write(error_unit, '(a)') 'Error in MatrixSubtractC'
      stop 1
    end if
    m = a%n_row
    n = a%n_col
    call MatrixCopyC(c, a)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call zaxpy(m, (-1.d0,0.d0), b%m(:,i), 1, c%m(:,i), 1)
    end do
  end function MatrixSubtractC

  type(CMat) function MatrixScaleLC(b, a) result(c)
    type(CMat), intent(in) :: b
    complex(dp), intent(in) :: a
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyC(c, b)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call zscal(m, a, c%m(:,i), 1)
    end do
  end function MatrixScaleLC

  type(CMat) function MatrixScaleRC(a, b) result(c)
    type(CMat), intent(in) :: b
    complex(dp), intent(in) :: a
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyC(c, b)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call zscal(m, a, c%m(:,i), 1)
    end do
  end function MatrixScaleRC

  type(CMat) function MatrixScaleDivideC(b, a) result(c)
    type(CMat), intent(in) :: b
    real(dp), intent(in) :: a
    complex(dp) :: aa
    integer(kp) :: m, n, i
    m = b%n_row
    n = b%n_col
    call MatrixCopyC(c, b)
    if(m < 1 .or. n < 1) return
    aa = 1.d0 / a
    do i = 1, n
      call zscal(m, aa, c%m(:,i), 1)
    end do
  end function MatrixScaleDivideC

  type(CMat) function Trans(a) result(b)
    class(CMat), intent(in) :: a
    integer(kp) :: n, m
    m = a%n_row
    n = a%n_col
    call b%Ini(n,m)
    if(m < 1 .or. n < 1) return
    b%M = transpose(a%M)
  end function Trans

  type(CMat) function ComplexConjugate(a) result(b)
    class(CMat), intent(in) :: a
    integer(kp) :: n, m
    m = a%n_row
    n = a%n_col
    call b%Ini(m,n)
    if(m < 1 .or. n < 1) return
    b%M = conjg(a%M)
  end function ComplexConjugate

  type(CMat) function HermiteConjugate(a) result(b)
    class(CMat), intent(in) :: a
    b = a%T()
    b%m = conjg(b%m)
  end function HermiteConjugate

  type(CMat) function inverse(r) result(s)
    class(CMat), intent(in) :: r
    complex(dp), allocatable :: work(:)
    complex(dp) :: query(1)
    integer(kp), allocatable :: ipvt(:)
    integer(kp) :: info, n
    n = r%n_row
    if(n /= r%n_col .or. n < 1) then
      call s%ini(0,0)
      return
    end if
    call MatrixCopyC(s,r)
    allocate(ipvt(n))
    call zgetrf(n,n,s%m,n,ipvt,info)
    if(info == 0) then
      call zgetri(n,s%m,n,ipvt,query,-1,info)
      call check_lapack('zgetri workspace query',info)
      allocate(work(int(query(1))))
      call zgetri(n,s%m,n,ipvt,work,size(work),info)
    end if
    ! Never expose partial LU factors as an inverse.
    if(info /= 0) call s%ini(0,0)
  end function inverse

  complex(dp) function Det(r) result(d)
    class(CMat), intent(in) :: r
    integer(kp) :: n, i, info
    complex(dp), allocatable :: a(:,:)
    integer(kp), allocatable :: ipiv(:)
    d = (0.d0,0.d0)
    n = r%n_row
    if(n /= r%n_col .or. n < 1) return
    allocate(ipiv(n), a(n,n))
    a = r%m
    call zgetrf(n, n, a, n, ipiv, info)
    if(info > 0) return  ! Singular factorization.
    call check_lapack('zgetrf',info)
    d = 1.d0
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
    class(CMat), intent(in) :: this
    integer, intent(in), optional :: iunit
    character(*), intent(in), optional :: msg
    logical, intent(in), optional :: binary
    logical :: bin
    character(32) :: cfmt
    integer(kp) :: i, j, n, m, unt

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
        write(unt,'(a)') 'Real:'
        do i=1,n
          write(unt,cfmt) dble(this%m(i,:))
        end do
        write(unt,'(a)') 'Imag:'
        do i=1,n
          write(unt,cfmt) aimag(this%m(i,:))
        end do
      else
        do i = 1, n
          do j = 1, m
            write(unt,'(2i8,2f16.6)') i,j,this%m(i,j)
          end do
        end do
      end if
    end if
  end subroutine MatrixPrint

  function block_cmat(this, m1, m2, n1, n2) result(r)
    class(CMat), intent(in) :: this
    type(CMat) :: r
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
  end function block_cmat

  subroutine GetRandomMatrix(mat, m, n)
    use VectorComplex, only: CVec
    class(CMat), intent(inout) :: mat
    integer(kp), intent(in) :: m, n
    integer(kp) :: i
    type(CVec) :: v
    call mat%ini(m,n)
    if(m < 1 .or. n < 1) return
    do i = 1, n
      call v%Random(m)
      mat%m(:,i) = v%v(:)
      call v%fin()
    end do
  end subroutine GetRandomMatrix

  subroutine DiagMat(b, a)
    use VectorComplex, only: CVec
    class(CMat), intent(inout) :: b
    type(CVec), intent(in) :: a
    integer(kp) :: n, i
    n = a%n_size
    call b%zeros(n,n)
    do i = 1, n
      b%M(i,i) = a%V(i)
    end do
  end subroutine DiagMat
end module MatrixComplex
