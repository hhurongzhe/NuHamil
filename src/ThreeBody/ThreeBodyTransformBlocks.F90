module ThreeBodyTransformBlocks
  use ThreeBodyJacChanIso, only: ThreeBodyJacIsoChan
  implicit none
  private
  public :: matrix32, ShellWorkspace, group_lab_rows, group_angular_rows, shell_offsets
  public :: radial_column, contract_pair

  type :: matrix32
    real(4), allocatable :: x(:,:)
  end type matrix32

  ! One workspace per worker. Neither buffer spans all Jacobi shells.
  type :: ShellWorkspace
    private
    real(4), allocatable :: tile(:), tmp(:)
  end type ShellWorkspace
contains

  ! Group q = (na,la,ja,nb,lb,jb,nc,lc,jc,tab) by total oscillator energy.
  ! row maps the original lab index to the grouped index.
  subroutine group_lab_rows(q, nmax, first, row)
    integer, intent(inout) :: q(:,:)
    integer, intent(in) :: nmax
    integer, allocatable, intent(out) :: first(:), row(:)
    integer, allocatable :: ordered(:,:), energy(:)
    integer :: i, e, nl, next(0:nmax)
    nl = size(q,2)
    allocate(first(0:nmax+1), row(nl), ordered(10,nl), energy(nl))
    energy = 2*(q(1,:)+q(4,:)+q(7,:)) + q(2,:)+q(5,:)+q(8,:)
    if(any(energy > nmax)) error stop 'Lab energy outside transformation space'
    first = 0
    first(0) = 1
    do i = 1, nl
      e = energy(i)
      first(e+1) = first(e+1) + 1
    end do
    do e = 0, nmax
      first(e+1) = first(e+1) + first(e)
    end do
    next = first(0:nmax)
    do i = 1, nl
      e = energy(i)
      row(i) = next(e)
      ordered(:,row(i)) = q(:,i)
      next(e) = next(e) + 1
    end do
    q = ordered
  end subroutine group_lab_rows

  subroutine shell_offsets(jac, top, start)
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    integer, intent(in) :: top
    integer, intent(out) :: start(0:)
    integer :: n
    start(0) = 1
    do n = 0, top
      start(n+1) = start(n) + jac%cfp(n)%GetNumberAStates()
    end do
  end subroutine shell_offsets

  ! Accumulate one ordered shell pair. Monopole and NO2B store lab x AS.
  ! Full stores AS x lab; use the requested AS rows at the original stride.
  subroutine contract_pair(bra, ket, v, i, j, factor, out, r, c, work, first_bra, first_ket, nbra, nket)
    real(4), contiguous, intent(in) :: bra(:,:), ket(:,:)
    real(8), intent(in) :: v(:,:)
    integer, intent(in) :: i, j, r, c
    real(4), intent(in) :: factor
    real(4), contiguous, intent(inout) :: out(:,:)
    type(ShellWorkspace), intent(inout) :: work
    integer, optional, intent(in) :: first_bra, first_ket, nbra, nket
    integer, parameter :: width = 256
    integer :: ma, mb, na, nb, a, b, ntile, ntmp
    logical :: transposed

    transposed = present(first_bra)
    a = 1
    b = 1
    if(transposed) then
      a = first_bra
      b = first_ket
      ma = size(bra,2)
      mb = size(ket,2)
      na = nbra
      nb = nket
      ntile = min(na,width)*nb
      ntmp = min(na,width)*mb
    else
      ma = size(bra,1)
      mb = size(ket,1)
      na = size(bra,2)
      nb = size(ket,2)
      ntile = na*min(nb,width)
      ntmp = ma*min(nb,width)
    end if
    if(min(ma,mb,na,nb) == 0) return
    call reserve(work%tile, ntile)
    call reserve(work%tmp, ntmp)
    call multiply(bra, size(bra,1), ket, size(ket,1), out, size(out,1), work%tile, work%tmp)
  contains
    subroutine reserve(x, n)
      real(4), allocatable, intent(inout) :: x(:)
      integer, intent(in) :: n
      if(allocated(x)) then
        if(size(x) >= n) return
        deallocate(x)
      end if
      allocate(x(n))
    end subroutine reserve

    subroutine multiply(x, ldx, y, ldy, z, ldz, tile, tmp)
      integer, intent(in) :: ldx, ldy, ldz
      real(4), intent(in) :: x(ldx,*), y(ldy,*)
      real(4), intent(inout) :: z(ldz,*)
      real(4), intent(out) :: tile(*), tmp(*)
      integer :: off, n, k
      if(transposed) then
        do off = 0, na-1, width
          n = min(width,na-off)
          do k = 0, nb-1
            tile(k*n+1:(k+1)*n) = real(v(i+off:i+off+n-1,j+k))
          end do
          call sgemm('N','N',n,mb,nb,1.0,tile,n,y(b,1),ldy,0.0,tmp,n)
          call sgemm('T','N',ma,mb,n,factor,x(a+off,1),ldx,tmp,n,1.0,z(r,c),ldz)
        end do
      else
        do off = 0, nb-1, width
          n = min(width,nb-off)
          do k = 0, n-1
            tile(k*na+1:(k+1)*na) = real(v(i:i+na-1,j+off+k))
          end do
          call sgemm('N','N',ma,n,na,1.0,x,ldx,tile,na,0.0,tmp,ma)
          call sgemm('N','T',ma,mb,n,factor,tmp,ma,y(1,off+1),ldy,1.0,z(r,c),ldz)
        end do
      end if
    end subroutine multiply
  end subroutine contract_pair

  ! Within one oscillator shell group equal (Jab,lc,jc,la,ja,lb,jb).
  ! perm maps a sorted row to its original position. The last group
  ! boundary is one past the end. Keep tab in q so it can vary by row.
  subroutine group_angular_rows(q, m, jab, perm, groups)
    integer, intent(in) :: m, q(10,m), jab(m)
    integer, intent(out) :: perm(m)
    integer, allocatable, intent(out) :: groups(:)
    integer :: i, a, b, ng, work(m+1)
    if(m == 0) then
      allocate(groups(1))
      groups(1) = 1
      return
    end if
    do i = 1, m
      perm(i) = i
    end do
    ! Stable counting passes over the small angular quantum numbers.
    call sort_label(q(6,:))
    call sort_label(q(5,:))
    call sort_label(q(3,:))
    call sort_label(q(2,:))
    call sort_label(q(9,:))
    call sort_label(q(8,:))
    call sort_label(jab)
    ng = 1
    work(1) = 1
    do i = 2, m
      a = perm(i-1)
      b = perm(i)
      if(jab(a) == jab(b) .and. all(q(8:9,a) == q(8:9,b)) .and. &
          & all(q(2:3,a) == q(2:3,b)) .and. all(q(5:6,a) == q(5:6,b))) cycle
      ng = ng + 1
      work(ng) = i
    end do
    work(ng+1) = m+1
    allocate(groups(ng+1))
    groups = work(:ng+1)
  contains
    subroutine sort_label(label)
      integer, intent(in) :: label(:)
      integer :: k, v, last(0:maxval(label))
      last = 0
      do k = 1, m
        v = label(k)
        last(v) = last(v) + 1
      end do
      do k = 1, ubound(last,1)
        last(k) = last(k) + last(k-1)
      end do
      do k = m, 1, -1
        v = label(perm(k))
        work(last(v)) = perm(k)
        last(v) = last(v) - 1
      end do
      perm = work(:m)
    end subroutine sort_label
  end subroutine group_angular_rows

  ! One NAS column at fixed E_lab, Jab, lc and jc. Each group also has
  ! fixed la, ja, lb and jb. q(:,k) = [na,la,ja,nb,lb,jb,nc,lc,jc,tab].
  ! The second TM bracket depends on the row only through nc. Keep the
  ! original lab, lit, LLam, lam summation order for each matrix element.
  subroutine radial_column(q, m, col, jab, Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J, &
      & Lls, e3o3, e2o4, ls2j_2, tmbk_1, tmbk_2, groups, monopole)
    use MyLibrary, only: hat
    use StoreCouplings, only: SixJsStore, NineJsStore, TMbracketStore
    integer, intent(in) :: m, q(10,m), jab, Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J
    real(4), intent(out) :: col(m)
    type(SixJsStore), intent(in) :: Lls, e3o3, e2o4
    type(NineJsStore), intent(in) :: ls2j_2
    type(TMbracketStore), intent(in) :: tmbk_1, tmbk_2
    integer, intent(in), optional :: groups(:)
    logical, intent(in), optional :: monopole
    integer :: lab, lit, lit_min, lit_max, nit, LLam_min, LLam_max, LLam, lam_min, lam_max, lam
    integer :: g, ng, first, last, na, la, ja, nb, lb, jb, nc, lc, jc, limit
    integer :: k, h, active(m), nactive, allowed(m), nallowed
    real(8) :: r(m), flab(m), left(m), flit, fLLam, flam, ls, coeff
    real(8) :: right(0:Ncm+n3+(Lcm+l3)/2)
    logical :: ready(0:Ncm+n3+(Lcm+l3)/2), mon

    if(m == 0) return
    mon = .false.
    if(present(monopole)) mon = monopole
    ng = 1
    if(present(groups)) ng = size(groups)-1
    first = 1
    last = m
    lc = q(8,1)
    jc = q(9,1)
    r = 0.d0
    do lab = abs(jab-s12), jab+s12
      lit_min = max(abs(lab-l12), abs(jab-j12))
      lit_max = min(lab+l12, jab+j12, 2*Ncm+Lcm+2*n3+l3-lc)
      ! Energy conservation fixes the parity of lit and 2*nit+2*nc.
      lit_min = lit_min + modulo(2*Ncm+Lcm+2*n3+l3-lc-lit_min,2)
      if(lit_min > lit_max) cycle
      nallowed = 0
      do g = 1, ng
        if(present(groups)) then
          first = groups(g)
          last = groups(g+1)-1
        end if
        la = q(2,first)
        ja = q(3,first)
        lb = q(5,first)
        jb = q(6,first)
        if(lab < abs(la-lb) .or. lab > la+lb) cycle
        coeff = dble(2*lab+1) * ls2j_2%get(2*la,1,ja,2*lb,1,jb,2*lab,2*s12,2*jab)
        if(abs(coeff) < 1.d-16) cycle
        do k = first, last
          if(q(10,k) /= t12) cycle
          if(lit_min > 2*Ncm+Lcm+2*n3+l3-lc-2*q(7,k)) cycle
          nallowed = nallowed + 1
          allowed(nallowed) = k
          flab(k) = coeff
        end do
      end do
      if(nallowed == 0) cycle
      do lit = lit_min, lit_max, 2
        limit = (2*Ncm+Lcm+2*n3+l3-lc-lit)/2
        ls = Lls%get(2*lit,2*l12,2*lab,2*s12,2*jab,2*j12)
        if(ls == 0.d0) cycle
        nactive = 0
        do h = 1, nallowed
          k = allowed(h)
          nit = limit - q(7,k)
          if(nit < 0) cycle
          na = q(1,k)
          la = q(2,k)
          nb = q(4,k)
          lb = q(5,k)
          flit = tmbk_1%get(nit,lit,n12,l12,na,la,nb,lb,lab) * ls
          if(abs(flit) < 1.d-16) cycle
          nactive = nactive + 1
          active(nactive) = k
          left(k) = flit
        end do
        if(nactive == 0) cycle

        LLam_min = max(abs(2*j12-J), abs(2*lit-jc), abs(2*Lcm-j3))
        LLam_max = min(    2*j12+J,      2*lit+jc,      2*Lcm+j3)
        do LLam = LLam_min, LLam_max, 2
          fLLam = (-1.d0)**((LLam-jrel)/2) * dble(LLam+1) * &
              & e3o3%get(2*j12,2*lit,2*jab,jc,J,LLam) * &
              & e2o4%get(2*Lcm,j3,LLam,2*j12,J,jrel)
          if(abs(fLLam) < 1.d-16) cycle
          lam_min = max(abs(lit-lc), abs(1-LLam)/2, abs(Lcm-l3))
          lam_max = min(    lit+lc,     (1+LLam)/2,     Lcm+l3)
          do lam = lam_min, lam_max
            flam = dble(2*lam+1) * e3o3%get(2*lit,2*lc,2*lam,1,LLam,jc) * &
                & e3o3%get(2*Lcm,2*l3,2*lam,1,LLam,j3)
            ready(:limit) = .false.
            do h = 1, nactive
              k = active(h)
              nc = q(7,k)
              if(.not. ready(nc)) then
                nit = limit - nc
                right(nc) = flam * tmbk_2%get(Ncm,Lcm,n3,l3,nit,lit,nc,lc,lam)
                ready(nc) = .true.
              end if
              if(abs(right(nc)) < 1.d-16) cycle
              r(k) = r(k) + right(nc) * fLLam * flab(k) * left(k)
            end do
          end do
        end do
      end do
    end do

    do g = 1, ng
      if(present(groups)) then
        first = groups(g)
        last = groups(g+1)-1
      end if
      ja = q(3,first)
      jb = q(6,first)
      if(mon) then
        ! Convert before multiplying to avoid overflowing the integer product.
        r(first:last) = r(first:last) * sqrt(dble(ja+1)*dble(jb+1)*dble(jc+1)*dble(2*jab+1) * &
            & dble(2*s12+1)*dble(2*j12+1)*dble(j3+1)*dble(jrel+1)) * &
            & (-1.d0)**(s12+l12+1+j12+lc+l3+(jc+J)/2)
      else
        r(first:last) = r(first:last) * hat(ja) * hat(jb) * hat(jc) * hat(2*jab) * hat(2*s12) * &
            & hat(2*j12) * hat(j3) * hat(jrel) * (-1.d0)**(s12+l12+1+j12+lc+l3+(jc+J)/2)
      end if
    end do
    col = real(r)
  end subroutine radial_column
end module ThreeBodyTransformBlocks
