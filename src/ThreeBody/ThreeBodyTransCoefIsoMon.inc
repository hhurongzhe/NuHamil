#define MACRO_PASTE(A) A
#define MACRO_ADD_SUFX(STR) MACRO_PASTE(STR)PRECISION
!
! For HF Hamiltonian
!
  public ::MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)

  private
  type :: MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)
    type(MACRO_ADD_SUFX(TCoefs)), allocatable :: Chan(:)
    integer, private, allocatable :: Indices(:,:)
    integer, private, allocatable :: JacNLJJ2Index(:,:,:,:,:)
    type(ThreeBodyJacIsoSpace), pointer :: SpJac
    type(MonThreeBodyLabIsoChan), pointer :: ChLab
    integer, private :: Nmax = -1
    integer, private :: Jmax = -1
    integer, private :: J12max = -1
    integer, private :: NumberChannels = 0
#ifdef single_precision
    integer :: workers = 1
    integer, allocatable :: row(:)
    integer, private, allocatable :: first(:), labqn(:,:)
#endif
  contains
    procedure :: InitTransJac2LabChannelIsospinMon
    procedure :: FinTransJac2LabChannelIsospinMon
    procedure :: GetJ12
    procedure :: GetJ12max
    procedure :: GetJ
    procedure :: GetJmax
    procedure :: GetJacobiIndex
    procedure :: GetNcm
    procedure :: GetLcm
    procedure :: GetNumberChannels
    procedure :: GetIndex
    procedure :: GetParity
    procedure :: GetT
    procedure :: GetJ1
    procedure :: GetP1
    procedure :: GetJ2
    procedure :: GetP2
    procedure :: GetJ3
    procedure :: GetP3
    procedure :: GetNmax
    procedure :: GetMemory
#ifdef single_precision
    procedure :: contract_block
#endif
    procedure :: store_couplings
    procedure :: release_couplings
    generic :: init => InitTransJac2LabChannelIsospinMon
    generic :: fin => FinTransJac2LabChannelIsospinMon
  end type MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)

  type, private :: cfp_channel
#ifdef single_precision
    type(matrix32), allocatable :: shell(:)
#elif defined(half_precision)
    real(4), allocatable :: cfp(:,:)
#elif defined(double_precision)
    real(8), allocatable :: cfp(:,:)
#endif
  end type cfp_channel
  type(cfp_channel), allocatable, private :: jpt(:)
  logical, private :: test_mem = .false.
  type(SixJsStore), private :: Lls, e3o3, e2o4
  type(NineJsStore), private :: ls2j_2
  type(TMbracketStore), private :: tmbk_1, tmbk_2

contains

  function GetMemory(this) result(memory)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    real(8) :: memory
#ifdef single_precision
    ! Persistent channel data only. Each worker builds its own active T blocks.
    memory = 0.d0
    if(allocated(this%row)) memory = 4.d0 * dble(size(this%row) + size(this%first) + &
        & size(this%labqn) + size(this%Indices)) / 1024.d0**3
#else
    integer :: ch
    memory = 0.d0
    do ch = 1, this%GetNumberChannels()
      memory = memory + this%Chan(ch)%GetMemory()
    end do
#endif
  end function GetMemory

  function GetJacobiIndex(this, i) result(idx)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: i
    integer :: idx
    idx = this%Indices(1,i)
  end function GetJacobiIndex

  function GetNcm(this, i) result(Ncm)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: i
    integer :: Ncm
    Ncm = this%Indices(2,i)
  end function GetNcm

  function GetLcm(this, i) result(Lcm)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: i
    integer :: Lcm
    Lcm = this%Indices(3,i)
  end function GetLcm

  function GetJ12(this, i) result(J12)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: i
    integer :: J12
    J12 = this%Indices(4,i)
  end function GetJ12

  function GetJ(this, i) result(J)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: i
    integer :: J
    J = this%Indices(5,i)
  end function GetJ

  function GetJ12max(this) result(J12max)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: J12max
    J12max = this%J12max
  end function GetJ12max

  function GetNmax(this) result(Nmax)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: Nmax
    Nmax = this%Nmax
  end function GetNmax

  function GetJmax(this) result(Jmax)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: Jmax
    Jmax = this%Jmax
  end function GetJmax

  function GetNumberChannels(this) result(NChan)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: NChan
    NChan = this%NumberChannels
  end function GetNumberChannels

  function GetIndex(this, index_jacobi, Ncm, Lcm, J12, J) result(idx)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: index_jacobi, Ncm, Lcm, J12, J
    integer :: idx
#ifdef single_precision
    ! The transform traverses Indices directly. Avoid a large rank-five table.
    do idx = 1, this%GetNumberChannels()
      if(all(this%Indices(:,idx) == [index_jacobi,Ncm,Lcm,J12,J])) return
    end do
    idx = 0
#else
    idx = this%JacNLJJ2Index(index_jacobi, Ncm, Lcm, J12, J)
#endif
  end function GetIndex

  function GetParity(this) result(p)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: p
    p = this%ChLab%GetParity()
  end function GetParity

  function GetT(this) result(t)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: t
    t = this%ChLab%GetT()
  end function GetT

  function GetJ1(this) result(J1)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: j1
    j1 = this%ChLab%GetJ1()
  end function GetJ1

  function GetP1(this) result(p1)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: p1
    p1 = this%ChLab%GetP1()
  end function GetP1

  function GetJ2(this) result(J2)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: j2
    j2 = this%ChLab%GetJ2()
  end function GetJ2

  function GetP2(this) result(p2)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: p2
    p2 = this%ChLab%GetP2()
  end function GetP2

  function GetJ3(this) result(J3)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: j3
    j3 = this%ChLab%GetJ3()
  end function GetJ3

  function GetP3(this) result(p3)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: p3
    p3 = this%ChLab%GetP3()
  end function GetP3

  subroutine FinTransJac2LabChannelIsospinMon(this)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(inout) :: this
#ifdef single_precision
    deallocate(this%first, this%row, this%labqn)
#else
    integer :: ch
    do ch = 1, this%GetNumberChannels()
      call this%Chan(ch)%fin()
    end do
    deallocate(this%JacNLJJ2Index)
    deallocate(this%Chan)
#endif
    deallocate(this%Indices)
  end subroutine FinTransJac2LabChannelIsospinMon

  subroutine InitTransJac2LabChannelIsospinMon(this, ChLab, SpJac, e3max, n_threads_tcoef)
    use MyLibrary, only: triag
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(inout), target :: this
    type(MonThreeBodyLabIsoChan), intent(in), target :: ChLab
    type(ThreeBodyJacIsoSpace), intent(in), target :: SpJac
    integer, intent(in) :: e3max, n_threads_tcoef
    integer :: NChans(3), NChan
#ifndef single_precision
    integer :: ch
    type(MACRO_ADD_SUFX(TCoefs)), pointer :: tcoef
#endif
    type(sys) :: s
    real(8) :: time

    time = omp_get_wtime()
    this%ChLab => ChLab
    this%SpJac => SpJac
    this%Nmax = e3max
    NChans = count_channels(this)
    NChan = NChans(1)
    this%NumberChannels = NChan
    this%J12max = NChans(2)
    this%Jmax = NChans(3)
#ifdef single_precision
    this%workers = max(1, min(n_threads_tcoef, NChan))
    call group_lab(this)
#else
    allocate(this%JacNLJJ2Index(this%SpJac%GetNumberChannels(), &
        & 0:this%Nmax/2, 0:this%Nmax, 0:this%J12max, this%Jmax))
    allocate(this%Chan(NChan))
#endif
    allocate(this%Indices(5,NChan))
    call set_transjac2lab_indices(this)
    call timer%add(s%str("T coefficient, set indices"), omp_get_wtime()-time)

#ifndef single_precision
    do ch = 1, this%GetNumberChannels()
      tcoef => this%Chan(ch)
      tcoef%NumberLabStates = ChLab%GetNumberStates()
      allocate(tcoef%NASJacCMIndex( tcoef%GetNumberNASJacCMStates() ))
      allocate(tcoef%ASJacCMIndex( tcoef%GetNumberASJacCMStates() ))
      allocate(tcoef%LabIndex( tcoef%GetNumberLabStates() ))
      allocate(tcoef%mat( tcoef%GetNumberLabStates(), tcoef%GetNumberNASJacCMStates()))
      tcoef%NASJacCMIndex(:) = 0
      tcoef%ASJacCMIndex(:) = 0
      tcoef%LabIndex(:) = 0
#if defined(half_precision)
      tcoef%mat = 0.0
#elif defined(double_precision)
      tcoef%mat = 0.d0
#endif
    end do

    time = omp_get_wtime()
    call set_tcoef(this, n_threads_tcoef)
    call timer%add(s%str("T coefficient"), omp_get_wtime()-time)

    if(test_mem) write(*,"(a,f12.6,a)") "Memory for tcoef(AS):  ", this%GetMemory(), " GB"
    if(this%GetMemory() > 50.d0) &
        & write(*,"(a,f12.6,a)") "Warning, may be using too much memory for tcoef(AS):  ", this%GetMemory(), " GB"
#endif
  end subroutine InitTransJac2LabChannelIsospinMon

#ifdef single_precision
  ! A monopole channel fixes the orbital and spin labels. Within each energy
  ! shell only the radial quantum numbers and the pair isospin can vary.
  subroutine group_lab(this)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(inout) :: this
    type(SingleParticleOrbitIsospin), pointer :: oa, ob, oc
    integer :: i, nl, abcte(5)

    nl = this%ChLab%GetNumberStates()
    allocate(this%labqn(10,nl))
    do i = 1, nl
      abcte = this%ChLab%GetABCTE(i)
      oa => this%ChLab%sps%GetOrbit(abcte(1))
      ob => this%ChLab%sps%GetOrbit(abcte(2))
      oc => this%ChLab%sps%GetOrbit(abcte(3))
      this%labqn(:,i) = [oa%n, oa%l, oa%j, ob%n, ob%l, ob%j, oc%n, oc%l, oc%j, abcte(4)]
    end do
    call group_lab_rows(this%labqn, this%Nmax, this%first, this%row)
  end subroutine group_lab

  ! One (Jacobi channel, Ncm, Lcm, Jab, J) contribution in energy order.
  subroutine contract_block(this, k, v, out)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer, intent(in) :: k
    real(8), intent(in) :: v(:,:)
    real(4), contiguous, intent(out) :: out(:,:)
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(NonAntisymmetrizedIsoQNs3), pointer :: nas
    type(matrix32), allocatable :: t(:)
    type(ShellWorkspace) :: work
    real(4), allocatable :: raw(:,:)
    integer :: ch, ncm, lcm, jab, j, jr, ec, top, n, b, lo, m, na, nn, i
    integer :: start(0:this%Nmax+1), r, c

    ch = this%GetJacobiIndex(k)
    ncm = this%GetNcm(k)
    lcm = this%GetLcm(k)
    jab = this%GetJ12(k)
    j = this%GetJ(k)
    jac => this%SpJac%GetChannel(ch)
    jr = jac%GetJ()
    ec = 2*ncm + lcm
    top = min(this%Nmax-ec, jac%GetNmax())
    allocate(t(0:top))
    call shell_offsets(jac, top, start)

    ! T is nonzero only for E_lab = N + E_cm. Compute each radial column
    ! together, then project with the CFP block belonging to this N.
    do n = 0, top
      na = start(n+1) - start(n)
      lo = this%first(ec+n)
      m = this%first(ec+n+1) - lo
      if(na == 0 .or. m == 0) cycle
      nn = jac%cfp(n)%GetNumberNAStates()
      allocate(raw(m,nn), t(n)%x(m,na))
      do i = 1, nn
        nas => jac%GetNAS(n,i)
        call radial_column(this%labqn(:,lo:lo+m-1), m, raw(:,i), jab, ncm, lcm, &
            & nas%GetN12(), nas%GetL12(), nas%GetS12(), nas%GetJ12(), nas%GetT12(), &
            & nas%GetN3(), nas%GetL3(), nas%GetJ3(), jr, j, Lls, e3o3, e2o4, ls2j_2, &
            & tmbk_1, tmbk_2, monopole=.true.)
      end do
      call sgemm('N','N',m,na,nn,1.0,raw,m,jpt(ch)%shell(n)%x,nn,0.0,t(n)%x,m)
      deallocate(raw)
    end do

    ! V couples different shells. Keep both orientations since the final
    ! packed triangle follows the original lab order, not the shell order.
    out = 0.0
    do b = 0, top
      if(.not.allocated(t(b)%x)) cycle
      c = this%first(ec+b)
      do n = 0, top
        if(.not.allocated(t(n)%x)) cycle
        r = this%first(ec+n)
        call contract_pair(t(n)%x, t(b)%x, v, start(n), start(b), 6.0*real(j+1), out, r, c, work)
      end do
    end do
  end subroutine contract_block
#else
  subroutine set_tcoef(this, n_threads_tcoef)
    type(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(inout) :: this
    integer, intent(in) :: n_threads_tcoef
#if defined(half_precision)
    real(4), allocatable, save :: NASLab(:,:)
#elif defined(double_precision)
    real(8), allocatable, save :: NASLab(:,:)
#endif
#ifdef half_precision
    real(4), allocatable, save :: work(:,:)
    !$omp threadprivate(work)
#endif
    !$omp threadprivate(NASLab)
    real(8) :: tcoef
    integer :: idx_channel, JJ, JJab, ichJac, Ncm, Lcm, idx_jacobi, idx_lab
    type(NonAntisymmetrizedIsoQNs3), pointer :: nas
    type(OrbitsIsospin), pointer :: sps
    type(SingleParticleOrbitIsospin), pointer :: oa, ob, oc
    type(ThreeBodyJacIsoChan), pointer :: ChJac
    integer :: ABCTE(5), m1, m2, m3, Jr, E_cm, E_jac
    integer :: qns(11)
    type(sys) :: s
    !real(8) :: time

    sps => this%ChLab%sps
    !$omp parallel num_threads(n_threads_tcoef)
    !$omp do private(idx_channel, ichJac, Ncm, Lcm, JJab, JJ, E_cm, ChJac, Jr, idx_jacobi, nas, E_jac, &
    !$omp &  idx_lab, ABCTE, oa, ob, oc, tcoef, m1, m2, m3) schedule(dynamic)
    do idx_channel = 1, this%GetNumberChannels()
      allocate(NASLab( this%Chan(idx_channel)%GetNumberLabStates(), this%Chan(idx_channel)%GetNumberNASJacCMStates()))
#if defined(half_precision)
      NASLab(:,:) = 0.0
#elif defined(double_precision)
      NASLab(:,:) = 0.d0
#endif
      ichJac = this%Indices(1,idx_channel)
      Ncm    = this%Indices(2,idx_channel)
      Lcm    = this%Indices(3,idx_channel)
      JJab   = this%Indices(4,idx_channel)
      JJ     = this%Indices(5,idx_channel)
      E_cm = 2*Ncm + Lcm
      ChJac => this%SpJac%GetChannel(ichJac)
      Jr = ChJac%GetJ()
      !time = omp_get_wtime()

      do idx_jacobi = 1, this%Chan(idx_channel)%GetNumberNASJacCMStates()
        nas => ChJac%GetNAS(idx_jacobi)
        E_jac = ChJac%GetENAS(idx_jacobi) + E_cm
        do idx_lab = 1, this%Chan(idx_channel)%GetNumberLabStates()
          ABCTE = this%ChLab%GetABCTE(idx_lab)
          oa => sps%GetOrbit(ABCTE(1))
          ob => sps%GetOrbit(ABCTE(2))
          oc => sps%GetOrbit(ABCTE(3))
          if(E_jac /= ABCTE(5)) cycle
          tcoef = func_tcoef(oa%n, oa%l, oa%j, ob%n, ob%l, ob%j, oc%n, oc%l, oc%j, JJab, ABCTE(4), &
              & Ncm, Lcm, nas%GetN12(), nas%GetL12(), nas%GetS12(), nas%GetJ12(), nas%GetT12(), &
              & nas%GetN3(), nas%GetL3(), nas%GetJ3(), Jr, JJ)

#if defined(half_precision)
          NASLab(idx_lab,idx_jacobi) = real(tcoef)
#else
          NASLab(idx_lab,idx_jacobi) = tcoef
#endif
        end do
      end do
      !call timer%add(s%str("T coefficient NAS"), omp_get_wtime()-time)

      !time = omp_get_wtime()
      m1 = size(NASLab,1)
      m2 = size(NASLab,2)
      m3 = this%Chan(idx_channel)%GetNumberASJacCMStates()
#if defined(half_precision)
      allocate(work( m1,m3 ))
      call sgemm('n','n',m1,m3,m2,1.0,NASLab,m1,jpt(ichJac)%cfp(:m2,:m3),m2,0.0,work,m1)
      this%Chan(idx_channel)%mat = work
      deallocate(work)
#elif defined(double_precision)
      call dgemm('n','n',m1,m3,m2,1.d0,NASLab,m1,jpt(ichJac)%cfp(:m2,:m3),m2,0.d0,this%Chan(idx_channel)%mat,m1)
#endif
      !call timer%add(s%str("T coefficient NAS->AS"), omp_get_wtime()-time)
      deallocate( NASLab )
    end do
    !$omp end do
    !$omp end parallel

  contains
#ifdef debug
    function func_tcoef(na, la, ja, nb, lb, jb, nc, lc, jc, jab, tab, &
          & Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J) result(r)
#else
    pure function func_tcoef(na, la, ja, nb, lb, jb, nc, lc, jc, jab, tab, &
          & Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J) result(r)
#endif
      integer, intent(in) :: na, la, ja, nb, lb, jb, nc, lc, jc, jab, tab
      integer, intent(in) :: Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel
      integer, intent(in) :: J
      real(8) :: r
      real(8) :: flab, flit, fllam, flam
      ! loop variables
      integer :: lab, lab_min, lab_max
      integer :: lit, lit_min, lit_max, nit
      integer :: LLam, LLam_min, LLam_max
      integer :: lam, lam_min, lam_max

      r = 0.d0
      if(t12 /= tab) return
      lab_min = max(iabs(jab-s12), iabs(la-lb))
      lab_max = min(     jab+s12,       la+lb)
      do lab = lab_min, lab_max
        flab = dble(2*lab+1) * ls2j_2%get(2*la, 1, ja, 2*lb, 1, jb, 2*lab, 2*s12, 2*jab)
        if(abs(flab) < 1.d-16) cycle

        lit_min = max(iabs(lab-l12), iabs(jab-j12))
        lit_max = min(     lab+l12,       jab+j12, 2*na+la+2*nb+lb-2*n12-l12, 2*Ncm+lcm+2*n3+l3-2*nc-lc)
        do lit = lit_min, lit_max
          nit = (2*na + la + 2*nb + lb - 2*n12 - l12 - lit) / 2
          flit = tmbk_1%get(nit, lit, n12, l12, na, la, nb, lb, lab) * &
              & Lls%get(2*lit, 2*l12, 2*lab, 2*s12, 2*jab, 2*j12)
          if(abs(flit) < 1.d-16) cycle

          LLam_min = max(iabs(2*j12-J), iabs(2*lit-jc), iabs(2*Lcm-j3))
          LLam_max = min(     2*j12+J,       2*lit+jc,       2*Lcm+j3)
          do LLam = LLam_min, LLam_max, 2
            fLLam = (-1.d0)**( (LLam-Jrel)/2 ) * &
                & dble(LLam+1) * &
                & e3o3%get(2*j12, 2*lit, 2*jab, jc, J, LLam) * &
                & e2o4%get(2*Lcm, j3, LLam, 2*j12, J, jrel)
            if(abs(FLLam) < 1.d-16) cycle

            lam_min = max(iabs(lit-lc), iabs(1-LLam)/2, iabs(Lcm-l3))
            lam_max = min(     lit+lc,      (1+LLam)/2,     (Lcm+l3))
            do lam = lam_min, lam_max
              flam = dble(2*lam+1) * &
                  & e3o3%get(2*lit, 2*lc, 2*lam, 1, LLam, jc) * &
                  & e3o3%get(2*Lcm, 2*l3, 2*lam, 1, LLam, j3) * &
                  & tmbk_2%get(ncm, lcm, n3, l3, nit, lit, nc, lc, lam)
              if(abs(flam) < 1.d-16) cycle
              r = r + flam * fLLam * flab * flit

            end do
          end do
        end do
      end do
      r = r * sqrt(dble(ja+1)*dble(jb+1)*dble(jc+1)*dble(2*jab+1) * &
          & dble(2*s12+1)*dble(2*j12+1)*dble(j3+1)*dble(jrel+1)) * &
          & (-1.d0)**(s12+l12+1+j12+lc+l3+(jc+J)/2)
    end function func_tcoef
  end subroutine set_tcoef
#endif

  function count_channels(this) result(r)
    use MyLibrary, only: triag
    type(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    integer :: r(3)
    integer :: Nchan, J12max, Jmax
    integer :: j1, j2, j3, j12, j
    integer :: Ncm, Lcm, ichJac
    integer :: n_jac_as_nmax, n_jac_nas_nmax, NmaxJac
    type(ThreeBodyJacIsoChan), pointer :: ChJac
    j1 = this%GetJ1()
    j2 = this%GetJ2()
    j3 = this%GetJ3()

    NChan = 0
    J12max = -1
    Jmax = -1
    do j12 = abs(j1-j2)/2, (j1+j2)/2
      do j = abs(2*j12-j3), 2*j12+j3, 2
        do Ncm = 0, this%GetNmax()/2
          do Lcm = 0, this%GetNmax()
            if(2*Ncm + Lcm > this%GetNmax()) cycle

            do ichJac = 1, this%SpJac%GetNumberChannels()
              ChJac => this%SpJac%GetChannel(ichJac)
              if(triag( ChJac%GetJ(), 2*Lcm, J )) cycle
              if(ChJac%GetParity() * (-1)**Lcm /= this%GetParity() ) cycle
              if(ChJac%GetT() /= this%GetT() ) cycle
              n_jac_as_nmax = 0
              n_jac_nas_nmax= 0
              do NmaxJac = 0, this%GetNmax() - 2*Ncm - Lcm
                if(NmaxJac > ChJac%GetNmax() ) cycle
                n_jac_as_nmax = n_jac_as_nmax + ChJac%cfp(NmaxJac)%GetNumberAStates()
                n_jac_nas_nmax= n_jac_nas_nmax+ ChJac%cfp(NmaxJac)%GetNumberNAStates()
              end do
              if(n_jac_as_nmax == 0 .or. n_jac_nas_nmax == 0) cycle
              NChan = NChan + 1
              J12max = max(j12, J12max)
              Jmax = max(J, Jmax)
            end do
          end do
        end do

      end do
    end do
    r = [NChan, J12max, Jmax]
  end function count_channels

  subroutine set_transjac2lab_indices(this)
    use MyLibrary, only: triag
    type(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(inout) :: this
    integer :: Nchan
    integer :: j1, j2, j3, j12, j
    integer :: Ncm, Lcm, ichJac
    integer :: n_jac_as_nmax, n_jac_nas_nmax, NmaxJac
    type(ThreeBodyJacIsoChan), pointer :: ChJac

    j1 = this%GetJ1()
    j2 = this%GetJ2()
    j3 = this%GetJ3()
    NChan = 0
    do j12 = abs(j1-j2)/2, (j1+j2)/2
      do j = abs(2*j12-j3), 2*j12+j3, 2
        do Ncm = 0, this%GetNmax()/2
          do Lcm = 0, this%GetNmax()
            if(2*Ncm + Lcm > this%GetNmax()) cycle

            do ichJac = 1, this%SpJac%GetNumberChannels()
              ChJac => this%SpJac%GetChannel(ichJac)
              if(triag( ChJac%GetJ(), 2*Lcm, J )) cycle
              if(ChJac%GetParity() * (-1)**Lcm /= this%GetParity() ) cycle
              if(ChJac%GetT() /= this%GetT() ) cycle
              n_jac_as_nmax = 0
              n_jac_nas_nmax= 0
              do NmaxJac = 0, this%GetNmax() - 2*Ncm - Lcm
                if(NmaxJac > ChJac%GetNmax() ) cycle
                n_jac_as_nmax = n_jac_as_nmax + ChJac%cfp(NmaxJac)%GetNumberAStates()
                n_jac_nas_nmax= n_jac_nas_nmax+ ChJac%cfp(NmaxJac)%GetNumberNAStates()
              end do
              if(n_jac_as_nmax == 0 .or. n_jac_nas_nmax == 0) cycle
              NChan = NChan + 1
              this%Indices(:,Nchan) = [ichJac,Ncm,Lcm,J12,J]
#ifndef single_precision
              this%JacNLJJ2Index(ichJac, Ncm, Lcm, J12, J) = NChan
              this%Chan(NChan )%NumberASJacCMStates = n_jac_as_nmax
              this%Chan(NChan )%NumberNASJacCMStates= n_jac_nas_nmax
#endif
            end do
          end do
        end do

      end do
    end do
  end subroutine set_transjac2lab_indices

  subroutine store_couplings(this, jac, Nmax)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    type(ThreeBodyJacIsoSpace), intent(in) :: jac
    integer, intent(in) :: Nmax
    integer :: ch, N
#ifndef single_precision
    integer :: n_phys, n_orth, i, j
    type(DMat) :: cfp
#endif

    ! The orbital momenta share one HO energy budget. Bound the sum of
    ! the external 2*j values before evaluating any Wigner symbols.
    ! Lls and ls2j_2 add at most spin 1; e3o3 and e2o4 add at most 3/2.
    call Lls%init(0,2*Nmax,.false., 0,2*Nmax,.false., 0,2,.false., jsum_dmax=2*Nmax+2)
    call e3o3%init(0,2*Nmax+2,.false., 0,2*Nmax,.false., 1,2*Nmax+1,.true., &
      &         j12dmin_in=0, j12dmax_in=2*Nmax+2, j23dmin_in=1, j23dmax_in=2*Nmax+3, jsum_dmax=2*Nmax+3)
    call e2o4%init(0,2*Nmax,.false.,1,2*Nmax+1,.true., 0,2*Nmax+2,.false., &
      &         j12dmin_in=1, j12dmax_in=2*Nmax+3, j23dmin_in=1, j23dmax_in=2*Nmax+3, jsum_dmax=2*Nmax+3)
    call ls2j_2%init(0,2*Nmax,.false., 1,1,.true., 0,2*Nmax,.false., 1,1,.true., jsum_dmax=2*Nmax+2)
    call tmbk_1%init(Nmax, 1.d0)
    call tmbk_2%init(Nmax, 2.d0)
    allocate(jpt( jac%GetNumberChannels() ))
    do ch = 1, jac%GetNumberChannels()
#ifdef single_precision
      ! The native layout is AS by NAS. Store its transpose once per shell.
      allocate(jpt(ch)%shell(0:min(Nmax,jac%jpt(ch)%GetNmax())))
      do N = 0, ubound(jpt(ch)%shell,1)
        if(jac%jpt(ch)%cfp(N)%GetNumberAStates() == 0) cycle
        jpt(ch)%shell(N)%x = real(transpose(jac%jpt(ch)%cfp(N)%m))
      end do
#else
      n_phys = 0
      n_orth = 0
      do N = 0, min(Nmax,jac%jpt(ch)%GetNmax())
        n_phys = n_phys + jac%jpt(ch)%cfp(N)%GetNumberNAStates()
        n_orth = n_orth + jac%jpt(ch)%cfp(N)%GetNumberAStates()
      end do
      if(n_phys == 0 .or. n_orth == 0) cycle
      allocate(jpt(ch)%cfp(n_phys, n_orth))
      cfp = jac%jpt(ch)%GetCFPMat()
      do i = 1, n_orth
        do j = 1, n_phys
          jpt(ch)%cfp(j,i) = real(cfp%m(j,i), kind(jpt(ch)%cfp))
        end do
      end do
#endif
    end do
  end subroutine store_couplings

  subroutine release_couplings(this)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)), intent(in) :: this
    call tmbk_2%fin()
    call tmbk_1%fin()
    call ls2j_2%fin()
    call Lls%fin()
    call e3o3%fin()
    call e2o4%fin()
    deallocate(jpt)
  end subroutine release_couplings
