module SingleDoubleComplex
  use VectorSingle, only: SVec
  use MatrixSingle, only: SMat
  use VectorDouble, only: DVec
  use MatrixDouble, only: DMat
  use VectorComplex, only: CVec
  use MatrixComplex, only: CMat
  implicit none
  public :: DVec2SVec
  public :: SVec2DVec
  public :: SVec2CVec
  public :: DVec2CVec
  public :: CVec2DVecReal
  public :: CVec2SVecReal

  public :: SMat2DMat
  public :: DMat2SMat
  public :: SMat2CMat
  public :: DMat2CMat
  public :: CMat2DMatReal
  public :: CMat2SMatReal
contains

  subroutine DVec2SVec(a,b)
    type(SVec), intent(out) :: a
    type(DVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = real(b%v)
  end subroutine DVec2SVec

  subroutine SVec2DVec(a,b)
    type(DVec), intent(out) :: a
    type(SVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = dble(b%v)
  end subroutine SVec2DVec

  subroutine SVec2CVec(a,b)
    type(CVec), intent(out) :: a
    type(SVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = dble(b%v)
  end subroutine SVec2CVec

  subroutine DVec2CVec(a,b)
    type(CVec), intent(out) :: a
    type(DVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = b%v
  end subroutine DVec2CVec

  subroutine CVec2DVecReal(a,b)
    type(DVec), intent(out) :: a
    type(CVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = dble(b%v)
  end subroutine CVec2DVecReal

  subroutine CVec2SVecReal(a,b)
    type(SVec), intent(out) :: a
    type(CVec), intent(in) :: b
    call a%ini(b%n_size)
    if(.not. allocated(b%v)) return
    a%v = real(dble(b%v))
  end subroutine CVec2SVecReal

  subroutine DMat2SMat(a,b)
    type(SMat), intent(out) :: a
    type(DMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = real(b%m)
  end subroutine DMat2SMat

  subroutine SMat2DMat(a,b)
    type(DMat), intent(out) :: a
    type(SMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = dble(b%m)
  end subroutine SMat2DMat

  subroutine SMat2CMat(a,b)
    type(CMat), intent(out) :: a
    type(SMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = dble(b%m)
  end subroutine SMat2CMat

  subroutine DMat2CMat(a,b)
    type(CMat), intent(out) :: a
    type(DMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = dble(b%m)
  end subroutine DMat2CMat

  subroutine CMat2SMatReal(a,b)
    type(SMat), intent(out) :: a
    type(CMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = real(dble(b%m))
  end subroutine CMat2SMatReal

  subroutine CMat2DMatReal(a,b)
    type(DMat), intent(out) :: a
    type(CMat), intent(in) :: b
    call a%ini(b%n_row,b%n_col)
    if(.not. allocated(b%m)) return
    a%m = dble(b%m)
  end subroutine CMat2DMatReal
end module SingleDoubleComplex
