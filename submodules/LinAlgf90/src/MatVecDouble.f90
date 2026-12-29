module MatVecDouble
  use LinAlgParameters
  use VectorDouble, only: DVec
  use MatrixDouble, only: DMat
  implicit none
  public :: OuterProductD, MVProductD, VMProductD
contains
  type(DMat) function OuterProductD(a, b) result(c)
    type(DVec), intent(in) :: a, b
    integer(kp) :: n, m
    n = a%n_size
    m = b%n_size
    ! GER adds the outer product to the destination.
    call c%zeros(n,m)
    if(min(n,m) < 1) return
    call dger(n, m, 1.d0, a%v, 1, b%v, 1, c%m, n)
  end function OuterProductD

  type(DVec) function MVProductD(a, b) result(c)
    type(DMat), intent(in) :: a
    type(DVec), intent(in) :: b
    integer(kp) :: m, k
    m = a%n_row
    k = a%n_col
    if(a%n_col /= b%n_size) then
      write(error_unit, '(a)') 'Error in MVProduct'
      stop 1
    end if
    if(min(m,k) < 1) then
      call c%zeros(m)
      return
    end if
    call c%Ini(m)
    call dgemv('n',m,k,1.d0,a%m,m,b%v,1,0.d0,c%v,1)
  end function MVProductD

  type(DVec) function VMProductD(a, b) result(c)
    type(DMat), intent(in) :: b
    type(DVec), intent(in) :: a
    integer(kp) :: m, k, n
    m = b%n_row
    k = b%n_col
    n = a%n_size
    if(m /= n) then
      write(error_unit, '(a)') 'Error in VMProduct'
      stop 1
    end if
    if(min(m,k) < 1) then
      call c%zeros(k)
      return
    end if
    call c%Ini(k)
    call dgemv('t',m,k,1.d0,b%m,m,a%v,1,0.d0,c%v,1)
  end function VMProductD
end module MatVecDouble
