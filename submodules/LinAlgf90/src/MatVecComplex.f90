module MatVecComplex
  use LinAlgParameters
  use VectorComplex, only: CVec
  use MatrixComplex, only: CMat
  implicit none
  public :: OuterProductC, MVProductC, VMProductC
contains
  type(CMat) function OuterProductC(a, b) result(c)
    type(CVec), intent(in) :: a, b
    integer(kp) :: n, m
    n = a%n_size
    m = b%n_size
    ! GER adds the outer product to the destination.
    call c%zeros(n,m)
    if(min(n,m) < 1) return
    call zgeru(n, m, (1.d0,0.d0), a%v, 1, b%v, 1, c%m, n)
  end function OuterProductC

  type(CVec) function MVProductC(a, b) result(c)
    type(CMat), intent(in) :: a
    type(CVec), intent(in) :: b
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
    call zgemv('n',m,k,(1.d0,0.d0),a%m,m,b%v,1,(0.d0,0.d0),c%v,1)
  end function MVProductC

  type(CVec) function VMProductC(a, b) result(c)
    type(CMat), intent(in) :: b
    type(CVec), intent(in) :: a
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
    call zgemv('t',m,k,(1.d0,0.d0),b%m,m,a%v,1,(0.d0,0.d0),c%v,1)
  end function VMProductC
end module MatVecComplex
