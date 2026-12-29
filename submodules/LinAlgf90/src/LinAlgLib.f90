module LinAlgLib
  use LinAlgParameters
  use SingleDoubleComplex
  use VectorSingle
  use VectorDouble
  use VectorComplex
  use MatrixSingle
  use MatrixDouble
  use MatrixComplex
  use MatVecSingle
  use MatVecDouble
  use MatVecComplex

  implicit none

  public :: assignment(=)
  public :: operator(+)
  public :: operator(-)
  public :: operator(*)
  public :: operator(/)
  public :: operator(.x.)
  public :: EigenSolSymD
  public :: EigenSolHermite
  public :: DSingularValueDecomposition
  public :: exp

  ! SVec methods
  private :: VectorCopyS
  private :: VectorSumS
  private :: VectorSubtractS
  private :: VectorScaleRS
  private :: VectorScaleLS
  private :: InnerProductS
  private :: VectorDivideS
  private :: OuterProductS

  ! DVec methods
  private :: VectorCopyD
  private :: VectorSumD
  private :: VectorSubtractD
  private :: VectorScaleRD
  private :: VectorScaleLD
  private :: InnerProductD
  private :: VectorDivideD
  private :: OuterProductD

  ! CVec methods
  private :: VectorCopyC
  private :: VectorSumC
  private :: VectorSubtractC
  private :: VectorScaleRC
  private :: VectorScaleLC
  private :: InnerProductC
  private :: VectorDivideC
  private :: OuterProductC

  ! SMat methods
  private :: MatrixCopyS
  private :: MatrixSumS
  private :: MatrixSubtractS
  private :: MatrixScaleLS
  private :: MatrixScaleRS
  private :: MatrixProductS
  private :: MatrixScaleDivideS

  ! DMat methods
  private :: MatrixCopyD
  private :: MatrixSumD
  private :: MatrixSubtractD
  private :: MatrixScaleLD
  private :: MatrixScaleRD
  private :: MatrixProductD
  private :: MatrixScaleDivideD

  ! CMat methods
  private :: MatrixCopyC
  private :: MatrixSumC
  private :: MatrixSubtractC
  private :: MatrixScaleLC
  private :: MatrixScaleRC
  private :: MatrixProductC
  private :: MatrixScaleDivideC

  private :: DVec2SVec
  private :: SVec2DVec
  private :: SMat2DMat
  private :: DMat2SMat

  ! MatVec single
  private :: MVProductS
  private :: VMProductS
  ! MatVec double
  private :: MVProductD
  private :: VMProductD
  ! MatVec complex
  private :: MVProductC
  private :: VMProductC

  ! diagonalization methods
  private :: InitEigenSolSymD
  private :: FinEigenSolSymD
  private :: DiagSymD
  private :: EigenvalD
  private :: InitEigenSolHermite
  private :: FinEigenSolHermite
  private :: DiagHermite
  private :: eigen_range

  interface assignment(=)
    module procedure VectorCopyD
    module procedure VectorCopyS
    module procedure VectorCopyC
    module procedure MatrixCopyS
    module procedure MatrixCopyD
    module procedure MatrixCopyC
    ! single <-> double <-> complex vector
    module procedure DVec2SVec
    module procedure SVec2DVec
    module procedure SVec2CVec
    module procedure DVec2CVec
    module procedure CVec2DVecReal
    module procedure CVec2SVecReal
    ! single <-> double <-> complex matrix
    module procedure SMat2DMat
    module procedure DMat2SMat
    module procedure SMat2CMat
    module procedure DMat2CMat
    module procedure CMat2DMatReal
    module procedure CMat2SMatReal
  end interface assignment(=)

  interface operator(+)
    module procedure VectorSumD
    module procedure VectorSumS
    module procedure VectorSumC
    module procedure MatrixSumS
    module procedure MatrixSumD
    module procedure MatrixSumC
  end interface operator(+)

  interface operator(-)
    module procedure VectorSubtractD
    module procedure VectorSubtractS
    module procedure VectorSubtractC
    module procedure MatrixSubtractS
    module procedure MatrixSubtractD
    module procedure MatrixSubtractC
  end interface operator(-)

  interface operator(*)
    module procedure VectorScaleRD
    module procedure VectorScaleRS
    module procedure VectorScaleRC
    module procedure VectorScaleLS
    module procedure VectorScaleLD
    module procedure VectorScaleLC
    module procedure InnerProductS
    module procedure InnerProductD
    module procedure InnerProductC
    module procedure MatrixScaleLS
    module procedure MatrixScaleLC
    module procedure MatrixScaleLD
    module procedure MatrixScaleRS
    module procedure MatrixScaleRC
    module procedure MatrixScaleRD
    module procedure MatrixProductS
    module procedure MatrixProductC
    module procedure MatrixProductD
    module procedure MVProductS
    module procedure VMProductS
    module procedure MVProductD
    module procedure VMProductD
    module procedure MVProductC
    module procedure VMProductC
  end interface operator(*)

  interface operator(/)
    module procedure VectorDivideD
    module procedure VectorDivideS
    module procedure VectorDivideC
    module procedure MatrixScaleDivideS
    module procedure MatrixScaleDivideD
    module procedure MatrixScaleDivideC
  end interface operator(/)

  interface operator(.x.)
    module procedure OuterProductD
    module procedure OuterProductS
    module procedure OuterProductC
  end interface operator(.x.)

  interface exp
    module procedure ExpD, ExpC
  end interface exp

  type :: EigenSolSymD
    type(DVec) :: eig
    type(DMat) :: vec
  contains
    procedure :: init => InitEigenSolSymD
    procedure :: fin => FinEigenSolSymD
    procedure :: DiagSym => DiagSymD   ! eigen values and eigen vectors
    procedure :: Eigenval => EigenvalD ! only eigen values
  end type EigenSolSymD

  type :: GenEigenSolSymD
    type(DVec) :: eig
    type(DMat) :: vec
    integer :: itype = 1
  contains
    procedure :: init => InitGenEigenSolSymD
    procedure :: fin => FinGenEigenSolSymD
    procedure :: DiagSym => DiagGenSymD   ! eigen values and eigen vectors
  end type GenEigenSolSymD

  type :: EigenSolHermite
    type(DVec) :: eig
    type(CMat) :: vec
  contains
    procedure :: init => InitEigenSolHermite
    procedure :: fin => FinEigenSolHermite
    procedure :: DiagSym => DiagHermite      ! eigen values and eigen vectors
  end type EigenSolHermite

  type :: DSingularValueDecomposition
    type(DMat) :: U, V
    type(DVec) :: Sigma
  contains
    procedure :: init => InitDSVD
    procedure :: fin => FinDSVD
    procedure :: SVD => DSVD
  end type DSingularValueDecomposition
contains

  subroutine InitEigenSolSymD(this, A)
    class(EigenSolSymD) :: this
    type(DMat), intent(in) :: A
    integer(kp) :: n
    n = A%n_row
    call this%eig%ini(n)
    call this%vec%ini(n,n)
  end subroutine InitEigenSolSymD

  subroutine FinEigenSolSymD(this)
    class(EigenSolSymD) :: this
    call this%eig%fin()
    call this%vec%fin()
  end subroutine FinEigenSolSymD

  ! LAPACK selects (lo, hi]. A requested count takes priority over bounds.
  subroutine eigen_range(n, m, qmin, qmax, selection, last, lo, hi)
    use ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_negative_inf
    integer(kp), intent(in) :: n
    integer(kp), intent(in), optional :: m
    real(dp), intent(in), optional :: qmin, qmax
    character, intent(out) :: selection
    integer(kp), intent(out) :: last
    real(dp), intent(out) :: lo, hi

    lo = ieee_value(0.d0, ieee_negative_inf)
    hi = ieee_value(0.d0, ieee_positive_inf)
    last = n
    if(present(m)) then
      selection = 'I'
      last = min(m,n)
    else
      selection = 'V'
      if(present(qmin)) lo = qmin
      if(present(qmax)) hi = qmax
      if(hi <= lo) last = 0
    end if
  end subroutine eigen_range

  subroutine DiagSymD(this, A, qmin, qmax, m, error)
    class(EigenSolSymD) :: this
    type(DMat), intent(in) :: A
    real(dp), intent(in), optional :: qmin, qmax
    integer(kp), intent(in), optional :: m
    integer(kp), intent(in), optional :: error
    real(dp), allocatable :: work(:), rcondz(:), zerrbd(:), mat(:,:)
    integer(kp), allocatable :: iwork(:), ifailv(:)
    integer(kp) :: info, lwork, n, i, num, last
    real(dp) :: lo, hi, dlamch, e, eerbd
    character :: selection
    n = A%n_row
    if(A%n_col /= n) then
      write(error_unit,'(a)') 'DiagSymD requires a square matrix'
      stop 1
    end if
    if(this%eig%n_size /= n .or. .not. allocated(this%vec%m)) call this%init(A)
    if(n == 0) return
    if(.not. present(m) .and. .not. present(qmin) .and. .not. present(qmax)) then
      this%vec = A
      allocate(work(1))
      call dsyev('v', 'u', n, this%vec%m, n, this%eig%v, work, -1, info)
      call check_lapack('DSYEV workspace query',info)
      lwork = int(work(1))
      deallocate(work)

      allocate(work(lwork))
      call dsyev('v', 'u', n, this%vec%m, n, this%eig%v, work, lwork, info)
      call check_lapack('DSYEV',info)
      deallocate(work)
      num = n
      if(present(error)) then
        allocate(rcondz(n), zerrbd(n))
        e = epsilon(1.d0)
        eerbd = e * max(abs(this%eig%v(1)), abs(this%eig%v(n)))
        call ddisna('Eigenvectors', n, n, this%eig%v, rcondz, info)
        call check_lapack('DDISNA',info)
        do i = 1, n
          zerrbd(i) = eerbd / rcondz(i)
        end do
        write(*,'(a)') 'Error estimate for eigen values'
        write(*, '(1es12.4)') eerbd
        write(*,'(a)') 'Error estimate for eigen vectors'
        write(*, '(10es12.4)') zerrbd
        deallocate(rcondz, zerrbd)
      end if

    else
      call eigen_range(n,m,qmin,qmax,selection,last,lo,hi)
      this%eig%v = 0.d0
      this%vec%m = 0.d0
      if(last <= 0) return
      allocate(mat(n,n))
      mat = A%m
      allocate(iwork(5*n), ifailv(n), work(1))
      call dsyevx('V',selection,'U',n,mat,n,lo,hi,1,last,dlamch('S'),num, &
        this%eig%v,this%vec%m,n,work,-1,iwork,ifailv,info)
      call check_lapack('DSYEVX workspace query',info)
      lwork = int(work(1))
      deallocate(work)
      allocate(work(lwork))
      call dsyevx('V',selection,'U',n,mat,n,lo,hi,1,last,dlamch('S'),num, &
        this%eig%v,this%vec%m,n,work,lwork,iwork,ifailv,info)
      call check_lapack('DSYEVX',info)
      this%eig%v(num+1:n) = 0.d0
      this%vec%m(:,num+1:n) = 0.d0
      deallocate( iwork, ifailv, work, mat )
    end if
    do i = 1, num
      if(this%vec%m(1,i) < 0.d0) this%vec%m(:,i) = -this%vec%m(:,i)
    end do
  end subroutine DiagSymD

  subroutine EigenvalD(this, A, m)
    class(EigenSolSymD) :: this
    type(DMat), intent(in) :: A
    integer(kp), intent(in) :: m
    integer(kp), allocatable :: iwork(:), ifail(:)
    real(dp), allocatable :: work(:), mat(:,:)
    real(dp) :: dlamch, unused(1,1)
    integer(kp) :: n, info, num

    n = A%n_row
    if(A%n_col /= n) then
      write(error_unit,'(a)') 'EigenvalD requires a square matrix'
      stop 1
    end if
    call this%eig%zeros(n)
    call this%vec%fin()
    if(n == 0 .or. m <= 0) return
    ! DSYEVX overwrites its matrix and returns the number found separately.
    allocate(mat(n,n))
    mat = A%m
    allocate(work(8*n), iwork(5*n), ifail(n))
    call dsyevx('N','I','U',n,mat,n,0.d0,0.d0,1,min(m,n),dlamch('S'), &
        num,this%eig%v,unused,1,work,size(work),iwork,ifail,info)
    call check_lapack('DSYEVX eigenvalues',info)
    this%eig%v(num+1:) = 0.d0
  end subroutine EigenvalD

  subroutine InitGenEigenSolSymD(this, A, B, itype)
    class(GenEigenSolSymD) :: this
    type(DMat), intent(in) :: A, B
    integer(kp), intent(in), optional :: itype
    integer(kp) :: n
    this%itype = 1
    if(present(itype)) this%itype = itype
    n = A%n_row
    if(n /= A%n_col .or. B%n_row /= n .or. B%n_col /= n) then
      write(error_unit,'(a)') 'DiagGenSymD requires equal square matrices'
      stop 1
    end if
    call this%eig%ini(n)
    call this%vec%ini(n,n)
  end subroutine InitGenEigenSolSymD

  subroutine FinGenEigenSolSymD(this)
    class(GenEigenSolSymD) :: this
    call this%eig%fin()
    call this%vec%fin()
  end subroutine FinGenEigenSolSymD

  subroutine DiagGenSymD(this, A, B)
    class(GenEigenSolSymD) :: this
    type(DMat), intent(in) :: A, B
    integer(kp) :: n, lwork, liwork, info
    integer(kp), allocatable :: iwork(:)
    real(dp), allocatable :: work(:), metric(:,:)
    n = A%n_row
    if(A%n_col /= n .or. B%n_row /= n .or. B%n_col /= n) then
      write(error_unit,'(a)') 'DiagGenSymD requires equal square matrices'
      stop 1
    end if
    if(this%itype < 1 .or. this%itype > 3) then
      write(error_unit,'(a)') 'Invalid DSYGVD problem type'
      stop 1
    end if
    call this%eig%ini(n)
    this%vec = A
    if(n == 0) return
    ! DSYGVD stores eigenvectors in A and a Cholesky factor in B.
    allocate(metric(n,n))
    metric = B%m
    allocate(work(1), iwork(1))
    call dsygvd(this%itype,'V','U',n,this%vec%m,n,metric,n,this%eig%v,work,-1,iwork,-1,info)
    call check_lapack('DSYGVD workspace query',info)
    lwork = int(work(1))
    liwork = iwork(1)
    deallocate(work,iwork)
    allocate(work(lwork), iwork(liwork))
    call dsygvd(this%itype,'V','U',n,this%vec%m,n,metric,n,this%eig%v,work,lwork,iwork,liwork,info)
    call check_lapack('DSYGVD',info)
  end subroutine DiagGenSymD

  subroutine InitEigenSolHermite(this, A)
    class(EigenSolHermite) :: this
    type(CMat), intent(in) :: A
    integer(kp) :: n
    n = A%n_row
    call this%eig%ini(n)
    call this%vec%ini(n,n)
  end subroutine InitEigenSolHermite

  subroutine FinEigenSolHermite(this)
    class(EigenSolHermite) :: this
    call this%eig%fin()
    call this%vec%fin()
  end subroutine FinEigenSolHermite

  subroutine DiagHermite(this, A, qmin, qmax, m)
    class(EigenSolHermite) :: this
    type(CMat), intent(in) :: A
    real(dp), intent(in), optional :: qmin, qmax
    integer(kp), intent(in), optional :: m
    complex(dp), allocatable :: work(:)
    real(dp), allocatable :: rwork(:)
    integer(kp) :: info, lwork, n, num, last
    integer(kp), allocatable :: iwork(:), ifail(:)
    complex(dp), allocatable :: mat(:,:)
    real(dp) :: lo, hi, dlamch
    character :: selection
    n = A%n_row
    if(A%n_col /= n) then
      write(error_unit,'(a)') 'DiagHermite requires a square matrix'
      stop 1
    end if
    if(this%eig%n_size /= n .or. .not. allocated(this%vec%m)) call this%init(A)
    if(n == 0) return
    if(present(m) .or. present(qmin) .or. present(qmax)) then
      call eigen_range(n,m,qmin,qmax,selection,last,lo,hi)
      this%eig%v = 0.d0
      this%vec%m = (0.d0,0.d0)
      if(last <= 0) return
      allocate(mat(n,n))
      mat = A%m
      allocate(work(2*n),rwork(7*n),iwork(5*n),ifail(n))
      call zheevx('V',selection,'U',n,mat,n,lo,hi,1,last,dlamch('S'),num, &
        this%eig%v,this%vec%m,n,work,size(work),rwork,iwork,ifail,info)
      call check_lapack('ZHEEVX',info)
      this%eig%v(num+1:) = 0.d0
      this%vec%m(:,num+1:) = (0.d0,0.d0)
    else
      this%vec = A
      allocate(rwork(3*n-2),work(1))
      call zheev('V','U',n,this%vec%m,n,this%eig%v,work,-1,rwork,info)
      call check_lapack('ZHEEV workspace query',info)
      lwork = int(work(1))
      deallocate(work)
      allocate(work(lwork))
      call zheev('V','U',n,this%vec%m,n,this%eig%v,work,lwork,rwork,info)
      call check_lapack('ZHEEV',info)
    end if
  end subroutine DiagHermite

  type(DMat) function ExpD(a, ord, tol_in, show_process) result(r)
    type(DMat), intent(in) :: a
    type(DMat) :: b
    integer(kp), intent(in), optional :: ord
    real(dp), intent(in), optional :: tol_in
    logical, intent(in), optional :: show_process
    real(dp) :: tol
    logical :: show
    integer(kp) :: i
    integer(kp) :: iord
    if(a%n_row /= a%n_col) then
      write(error_unit,'(a)') 'Matrix exponential requires a square matrix'
      stop 1
    end if
    call r%eye(a%n_row)
    if(a%n_row == 0) return
    iord = 12
    if(present(ord)) iord = ord
    tol = 1.d-8
    show = .false.
    if(present(tol_in)) tol = tol_in
    if(present(show_process)) show = show_process
    b = r
    do i = 1, iord
      b = (b * a) / dble(i)
      r = r + b
      if(show) then
        write(*,"(a,i4,a,es18.8)") "max value of matrix: order=",i,&
            & " maxval(A)",maxval(abs(b%m))
      end if
      if(maxval(abs(b%m)) < tol) return
    end do
    write(*,"(a,i4)") "warning: increase ord, current value is ", iord
  end function ExpD

  type(CMat) function ExpC(a, ord) result(r)
    type(CMat), intent(in) :: a
    type(CMat) :: b
    integer(kp), intent(in), optional :: ord
    integer(kp) :: i
    integer(kp) :: iord
    if(a%n_row /= a%n_col) then
      write(error_unit,'(a)') 'Matrix exponential requires a square matrix'
      stop 1
    end if
    call r%eye(a%n_row)
    if(a%n_row == 0) return
    iord = 12
    if(present(ord)) iord = ord
    b = r
    do i = 1, iord
      b = b * a / dble(i)
      r = r + b
    end do
  end function ExpC

  subroutine InitDSVD(this, A)
    class(DSingularValueDecomposition) :: this
    type(DMat), intent(in) :: A
    call this%U%ini(A%n_row, min(A%n_row, A%n_col))
    call this%Sigma%ini(min(A%n_row, A%n_col))
    call this%V%ini(min(A%n_row, A%n_col), A%n_col)
  end subroutine InitDSVD

  subroutine FinDSVD(this)
    class(DSingularValueDecomposition) :: this
    call this%U%fin()
    call this%Sigma%fin()
    call this%V%fin()
  end subroutine FinDSVD

  subroutine DSVD(this, A)
    class(DSingularValueDecomposition) :: this
    type(DMat), intent(in) :: A
    real(dp), allocatable :: work(:)
    integer(kp) :: m, n, lwork, info
    type(DMat) :: Atmp
    Atmp = A
    m = Atmp%n_row
    n = Atmp%n_col

    ! Reduced decomposition: V stores V^T, so A = U * diag(Sigma) * V.
    call this%init(A)
    if(min(m,n) == 0) return
    allocate(work(1))
    lwork = -1
    call dgesvd("S","S",m,n,Atmp%m,m,this%Sigma%v,this%U%m,m,this%V%m,min(m,n),work,lwork,info)
    call check_lapack("DGESVD workspace query",info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))
    call dgesvd("S","S",m,n,Atmp%m,m,this%Sigma%v,this%U%m,m,this%V%m,min(m,n),work,lwork,info)
    call check_lapack("DGESVD",info)
    deallocate(work)
  end subroutine DSVD
end module LinAlgLib
