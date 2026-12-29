module MatVecSingle
  use LinAlgParameters
  use VectorSingle, only: SVec
  use MatrixSingle, only: SMat
  implicit none
  public :: OuterProductS, MVProductS, VMProductS
contains
  type(SMat) function OuterProductS(a, b) result(c)
    type(SVec), intent(in) :: a, b
    integer(kp) :: n, m
    n = a%n_size
    m = b%n_size
    ! GER adds the outer product to the destination.
    call c%zeros(n,m)
    if(min(n,m) < 1) return
    call sger(n, m, 1.0, a%v, 1, b%v, 1, c%m, n)
  end function OuterProductS

  type(SVec) function MVProductS(a, b) result(c)
    type(SMat), intent(in) :: a
    type(SVec), intent(in) :: b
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
    call sgemv('n',m,k,1.0,a%m,m,b%v,1,0.0,c%v,1)
  end function MVProductS

  type(SVec) function VMProductS(a, b) result(c)
    type(SMat), intent(in) :: b
    type(SVec), intent(in) :: a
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
    call sgemv('t',m,k,1.0,b%m,m,a%v,1,0.0,c%v,1)
  end function VMProductS
end module MatVecSingle
