#define MACRO_PASTE(A) A
#define MACRO_ADD_SUFX(STR) MACRO_PASTE(STR)PRECISION
!
! For NO2B approximation related Hamiltonian
!
  public :: MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)

  private
#ifdef single_precision
  integer, parameter :: tile_size = 512
  type(matrix32), allocatable, private :: cache32(:)
  type :: SplitShell
    real(4), allocatable :: x(:,:)
    integer, allocatable :: idx(:)
    integer :: first(0:2)
  end type SplitShell
  type :: LabTile
    integer, allocatable :: edge(:,:), idx(:,:,:,:), order(:)
    real(8), allocatable :: tm1(:,:), flab(:,:,:), ha(:), hb(:)
    integer :: energy
    integer, allocatable :: row(:), q(:,:), groups(:)
  end type LabTile
#endif
  type :: MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)
    type(MACRO_ADD_SUFX(TCoefs)), allocatable :: Chan(:)
    integer, private, allocatable :: JacobiChannel(:)
    integer, private, allocatable :: Ncm(:)
    integer, private, allocatable :: Lcm(:)
    integer, private, allocatable :: JacNLcm2index(:,:,:)
    type(ThreeBodyJacIsoSpace), pointer :: SpJac
    type(ThreeBodyLabIsoChanNO2B), pointer :: ChLab
    type(MACRO_ADD_SUFX(ThreeBodyLabQNs)), allocatable :: Lab(:)
#ifdef single_precision
    type(LabTile), allocatable, private :: tiles(:)
    integer, private :: workers = 1
    logical :: scalar_blocks = .false.
#endif
    integer, private :: Nmax = -1
    integer, private :: NumberChannels = 0
  contains
    procedure :: InitTransJac2LabChannelIsospinNO2B
    procedure :: FinTransJac2LabChannelIsospinNO2B
    procedure :: GetJacobiIndex
    procedure :: GetNcm
    procedure :: GetLcm
    procedure :: GetNumberChannels
    procedure :: GetIndex
    procedure :: GetJ
    procedure :: GetParity
    procedure :: GetT
    procedure :: GetJ12
    procedure :: GetP12
    procedure :: GetJ3
    procedure :: GetP3
    procedure :: GetNmax
    procedure :: GetMemory
#ifdef single_precision
    procedure :: contract_no2b
#endif
    procedure :: store_couplings
    procedure :: release_couplings
    procedure :: GetLabFromIndex
    generic :: init => InitTransJac2LabChannelIsospinNO2B
    generic :: fin => FinTransJac2LabChannelIsospinNO2B
    generic :: GetLab => GetLabFromIndex
  end type MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)

  type, private :: cfp_channel
#if defined(single_precision) || defined(half_precision)
    real(4), allocatable :: cfp(:,:)
#elif defined(double_precision)
    real(8), allocatable :: cfp(:,:)
#endif
#ifdef single_precision
    type(SplitShell), allocatable :: shell(:)
    integer, allocatable :: start(:)
#endif
  end type cfp_channel
  type(cfp_channel), allocatable, private :: jpt(:)
  logical, private :: test_mem = .false.

  type(SixJsStore), private :: Lls, e3o3, e2o4
  type(NineJsStore), private :: ls2j_2
  type(TMbracketStore), private :: tmbk_1, tmbk_2
contains

  function GetMemory(this) result(memory)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    real(8) :: memory
    integer :: ch
    memory = 0.d0
#ifdef single_precision
    if(this%scalar_blocks) then
      ! Count persistent grouping metadata. T is streamed in contract_no2b.
      do ch = 1, size(this%tiles)
        associate(tile => this%tiles(ch))
          memory = memory + 4.d0*(size(tile%q)+size(tile%row)+size(tile%edge)+size(tile%idx)+size(tile%order))/1024.d0**3
          memory = memory + 8.d0*(size(tile%tm1)+size(tile%flab)+size(tile%ha)+size(tile%hb))/1024.d0**3
        end associate
      end do
      return
    end if
#endif
    do ch = 1, this%GetNumberChannels()
      memory = memory + this%Chan(ch)%GetMemory()
    end do
  end function GetMemory

  function GetJacobiIndex(this, i) result(idx)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer, intent(in) :: i
    integer :: idx
    idx = this%JacobiChannel(i)
  end function GetJacobiIndex

  function GetNcm(this, i) result(Ncm)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer, intent(in) :: i
    integer :: Ncm
    Ncm = this%Ncm(i)
  end function GetNcm

  function GetLcm(this, i) result(Lcm)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer, intent(in) :: i
    integer :: Lcm
    Lcm = this%Lcm(i)
  end function GetLcm

  function GetNumberChannels(this) result(NChan)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: NChan
    NChan = this%NumberChannels
  end function GetNumberChannels

  function GetIndex(this, index_jacobi, Ncm, Lcm) result(idx)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer, intent(in) :: index_jacobi, Ncm, Lcm
    integer :: idx
    idx = this%JacNLcm2Index(index_jacobi, Ncm, Lcm)
  end function GetIndex

  function GetJ(this) result(J)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: j
    j = this%ChLab%GetJ()
  end function GetJ

  function GetParity(this) result(p)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: p
    p = this%ChLab%GetParity()
  end function GetParity

  function GetT(this) result(t)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: t
    t = this%ChLab%GetT()
  end function GetT

  function GetJ12(this) result(J12)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: j12
    j12 = this%ChLab%GetJ12()
  end function GetJ12

  function GetP12(this) result(p12)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: p12
    p12 = this%ChLab%GetP12()
  end function GetP12

  function GetJ3(this) result(J3)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: j3
    j3 = this%ChLab%GetJ3()
  end function GetJ3

  function GetP3(this) result(p3)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: p3
    p3 = this%ChLab%GetP3()
  end function GetP3

  function GetNmax(this) result(Nmax)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: Nmax
    Nmax = this%Nmax
  end function GetNmax

  function GetLabFromIndex(this, i) result(r)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in), target :: this
    integer, intent(in) :: i
    type(MACRO_ADD_SUFX(ThreeBodyLabQNs)), pointer :: r
    r => null()
    if(i == 0) return
    r => this%Lab(i)
  end function GetLabFromIndex

  subroutine FinTransJac2LabChannelIsospinNO2B(this)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(inout) :: this
    integer :: ch
#ifdef single_precision
    if(allocated(this%tiles)) deallocate(this%tiles)
#endif
    if(allocated(this%Lab)) then
      do ch = 1, this%GetNumberChannels()
        call this%Chan(ch)%fin()
      end do
      deallocate(this%Lab)
    end if
    deallocate(this%JacNLcm2index)
    deallocate(this%Chan)
    deallocate(this%JacobiChannel)
    deallocate(this%Ncm)
    deallocate(this%Lcm)
  end subroutine FinTransJac2LabChannelIsospinNO2B

  subroutine InitTransJac2LabChannelIsospinNO2B(this, ChLab, SpJac, e3max, n_threads_tcoef_no2b)
    use MyLibrary, only: triag
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(inout), target :: this
    type(ThreeBodyLabIsoChanNO2B), intent(in), target :: ChLab
    type(ThreeBodyJacIsoSpace), intent(in), target :: SpJac
    integer, intent(in) :: e3max, n_threads_tcoef_no2b
    integer :: NChan, ch, n_lab, idx, i1, i2, i3, t12, j12, ABCT(4)
    type(OrbitsIsospin), pointer :: sps
    type(MACRO_ADD_SUFX(TCoefs)), pointer :: tcoef
    type(sys) :: s
    real(8) :: time


    time = omp_get_wtime()
    this%ChLab => ChLab
    this%SpJac => SpJac
    this%Nmax = e3max
    sps => ChLab%sps
    call set_transjac2lab_indices(this, NChan, .false.)
    call set_transjac2lab_indices(this, NChan, .true.)
#ifdef single_precision
    if(this%scalar_blocks) then
      block
        integer, allocatable :: q(:,:)
        allocate(q(10,ChLab%GetNumberStates()))
        do idx = 1, size(q,2)
          ABCT = ChLab%GetABCT(idx)
          associate(a => sps%orb(ABCT(1)), b => sps%orb(ABCT(2)), c => sps%orb(ABCT(3)))
            q(:,idx) = [a%n, a%l, a%j, b%n, b%l, b%j, c%n, c%l, c%j, ABCT(4)]
          end associate
        end do
        this%workers = max(1,n_threads_tcoef_no2b)
        call group_no2b(this, q)
      end block
      call timer%add(s%str("T coefficient, set indices"), omp_get_wtime()-time)
      return
    end if
#endif
    allocate(this%Lab(this%ChLab%GetNumberStates()))
    n_lab = this%ChLab%GetNumberStates()
    do idx = 1, n_lab
      ABCT = this%ChLab%GetABCT(idx)
      i1 = ABCT(1)
      i2 = ABCT(2)
      i3 = ABCT(3)
      t12= ABCT(4)
      j12= this%ChLab%GetJ12()
      call this%Lab(idx)%set(sps%GetOrbit(i1),sps%GetOrbit(i2),sps%GetOrbit(i3),j12,t12)
    end do
    call timer%add(s%str("T coefficient, set indices"), omp_get_wtime()-time)

    do ch = 1, this%GetNumberChannels()
      tcoef => this%Chan(ch)
      tcoef%NumberLabStates = ChLab%GetNumberStates()
      allocate(tcoef%NASJacCMIndex( tcoef%GetNumberNASJacCMStates() ))
      allocate(tcoef%ASJacCMIndex( tcoef%GetNumberASJacCMStates() ))
      allocate(tcoef%LabIndex( tcoef%GetNumberLabStates() ))
      allocate(tcoef%mat(tcoef%GetNumberLabStates(), tcoef%GetNumberASJacCMStates()))
      tcoef%NASJacCMIndex(:) = 0
      tcoef%ASJacCMIndex(:) = 0
      tcoef%LabIndex(:) = 0
#if defined(single_precision) || defined(half_precision)
      tcoef%mat(:,:) = 0.0
#elif defined(double_precision)
      tcoef%mat(:,:) = 0.d0
#endif
    end do

    time = omp_get_wtime()
    call set_transjac2lab_as_lab(this, n_threads_tcoef_no2b)
    call timer%add(s%str("T coefficient"), omp_get_wtime()-time)

    if(test_mem) write(*,"(a,f12.6,a)") "Memory for tcoef(AS):  ", this%GetMemory(), " GB"
    if(this%GetMemory() > 50.d0) &
        & write(*,"(a,f12.6,a)") "Warning, may be using too much memory for tcoef(AS):  ", this%GetMemory(), " GB"
  end subroutine InitTransJac2LabChannelIsospinNO2B

  subroutine set_transjac2lab_indices(this, NChan, set_mode)
    use MyLibrary, only: triag
    type(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(inout), target :: this
    integer, intent(inout) :: NChan
    logical, intent(in) :: set_mode
    integer :: Ncm, Lcm, ichJac, n_jac_as_nmax, n_jac_nas_nmax, NmaxJac
    type(ThreeBodyJacIsoChan), pointer :: ChJac
    type(ThreeBodyLabIsoChanNO2B), pointer :: ChLab

    if(set_mode) then
      this%NumberChannels = NChan
      allocate(this%JacNLcm2index(this%SpJac%GetNumberChannels(), 0:this%GetNmax()/2, 0:this%GetNmax()))
      allocate(this%Chan( this%GetNumberChannels() ))
      allocate(this%JacobiChannel( this%GetNumberChannels() ))
      allocate(this%Ncm( this%GetNumberChannels() ))
      allocate(this%Lcm( this%GetNumberChannels() ))
      this%JacNLcm2index(:,:,:) = 0
    end if

    ChLab => this%ChLab
    NChan = 0
    do Ncm = 0, this%GetNmax()/2
      do Lcm = 0, this%GetNmax()
        if(2*Ncm + Lcm > this%GetNmax()) cycle
        do ichJac = 1, this%SpJac%GetNumberChannels()
          ChJac => this%SpJac%GetChannel(ichjac)
          if(triag( ChJac%GetJ(), 2*Lcm, ChLab%GetJ() )) cycle
          if(ChJac%GetParity() * (-1)**Lcm /= ChLab%GetParity() ) cycle
          if(ChJac%GetT() /= ChLab%GetT()) cycle
          n_jac_as_nmax = 0
          n_jac_nas_nmax= 0
          do NmaxJac = 0, this%GetNmax() - 2*Ncm - Lcm
            if(NmaxJac > ChJac%GetNmax() ) cycle
            n_jac_as_nmax = n_jac_as_nmax + ChJac%cfp(NmaxJac)%GetNumberAStates()
            n_jac_nas_nmax= n_jac_nas_nmax+ ChJac%cfp(NmaxJac)%GetNumberNAStates()
          end do
          if(n_jac_as_nmax == 0 .or. n_jac_nas_nmax == 0) cycle
          NChan = NChan + 1
          if(.not. set_mode) cycle
          this%JacNLcm2index(ichJac, Ncm, Lcm) = NChan
          this%JacobiChannel( NChan ) = ichJac
          this%Ncm( NChan ) = Ncm
          this%Lcm( NChan ) = Lcm
          this%Chan(NChan )%NumberASJacCMStates = n_jac_as_nmax
          this%Chan(NChan )%NumberNASJacCMStates= n_jac_nas_nmax
        end do
      end do
    end do
  end subroutine set_transjac2lab_indices

  subroutine set_transjac2lab_as_lab(this, nthreads)
    type(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(inout) :: this
    integer, intent(in) :: nthreads
    integer :: J, Jab, idx_channel, ichJac, Ncm, Lcm, E_cm, Jr, idx_jacobi, E_jac, idx_lab, tab, E_lab
    type(ThreeBodyJacIsoChan), pointer :: ChJac
    TYPE(NONANTISYMMETRIZEDISOQNS3), POINTER :: NAS
    type(MACRO_ADD_SUFX(ThreeBodyLabQNs)), pointer :: labqns
    type(SingleParticleOrbitIsospin), pointer :: oa, ob, oc
    real(8) :: tc
    ! Per OpenMP work item. At fixed energy and NAS, jc and lc are
    ! channel constants, and nc and lit determine nit.
    real(8),allocatable :: terms(:,:,:)
    integer,allocatable :: stamp(:,:),nt(:,:)
    integer :: key
#if defined(single_precision) || defined(half_precision)
    integer :: ne,lev,ic,l,ii,ll,kk,nas0,as0,na,nb,nlab
    integer, allocatable :: rows(:,:),cnt(:)
    real(4),allocatable :: tmpmat(:,:),res(:,:)
    J=this%ChLab%GetJ()
    Jab=this%ChLab%GetJ12()
    ! Keep SGEMM in FP32. For half, assignment to mat rounds once per coefficient.
    ! CFP is block diagonal in oscillator energy. Each work item writes
    ! disjoint rows at a fixed Jacobi channel and lab energy.
    ne=this%GetNmax()
    nlab=this%ChLab%GetNumberStates()
    allocate(rows(nlab,0:ne),cnt(0:ne))
    cnt=0
    do l=1,nlab
      labqns=>this%GetLab(l)
      lev=labqns%Nmax
      if(lev>ne)cycle
      cnt(lev)=cnt(lev)+1
      rows(cnt(lev),lev)=l
    end do
    !$omp parallel do collapse(2) num_threads(nthreads) schedule(dynamic,1) default(shared) &
    !$omp & private(idx_channel,lev,ichJac,Ncm,Lcm,E_cm,ChJac,Jr,idx_jacobi,nas,E_jac,idx_lab,labqns,tab,oa,ob,oc,tc, &
    !$omp & ii,ll,kk,nas0,as0,na,nb,tmpmat,res,ic,terms,stamp,nt,key)
    do idx_channel=1,this%GetNumberChannels()
      do lev=ne,0,-1
        if(cnt(lev)==0)cycle
        Ncm=this%GetNcm(idx_channel)
        Lcm=this%GetLcm(idx_channel)
        E_cm=2*Ncm+Lcm
        E_jac=lev-E_cm
        if(E_jac<0)cycle
        ichJac=this%GetJacobiIndex(idx_channel)
        ChJac=>this%SpJac%GetChannel(ichJac)
        if(E_jac>ChJac%GetNmax())cycle
        Jr=ChJac%GetJ()
        na=ChJac%cfp(E_jac)%GetNumberNAStates()
        nb=ChJac%cfp(E_jac)%GetNumberAStates()
        if(na == 0 .or. nb == 0)cycle
        nas0=0
        as0=0
        do ic=0,E_jac-1
          nas0=nas0+ChJac%cfp(ic)%GetNumberNAStates()
          as0=as0+ChJac%cfp(ic)%GetNumberAStates()
        end do
        ll=cnt(lev)
        allocate(tmpmat(ll,na),res(ll,nb))
        allocate(terms(2*(ne+2),0:ne,0:ne/2),stamp(0:ne,0:ne/2),nt(0:ne,0:ne/2))
        stamp=0
        tmpmat=0.0
        do ii=1,na
          key=ii
          idx_jacobi=nas0+ii
          nas=>ChJac%GetNAS(idx_jacobi)
          do kk=1,ll
            idx_lab=rows(kk,lev)
            labqns=>this%GetLab(idx_lab)
            tab=labqns%t12
            if(tab/=nas%GetT12())cycle
            oa=>labqns%o1
            ob=>labqns%o2
            oc=>labqns%o3
            if(2*oa%n+oa%l+2*ob%n+ob%l-2*nas%GetN12()-nas%GetL12()<abs(jab-nas%GetJ12()))cycle
            tc=func_tcoef(oa%n,oa%l,oa%j,ob%n,ob%l,ob%j,oc%n,oc%l,oc%j,jab,tab,&
              & Ncm,Lcm,nas%GetN12(),nas%GetL12(),nas%GetS12(),nas%GetJ12(),nas%GetT12(),&
              & nas%GetN3(),nas%GetL3(),nas%GetJ3(),Jr,J,terms,stamp,nt,key)
            tmpmat(kk,ii)=real(tc)
          end do
        end do
        call sgemm('N','N',ll,nb,na,1.0,tmpmat,ll,jpt(ichJac)%cfp(nas0+1,as0+1),size(jpt(ichJac)%cfp,1),0.0,res,ll)
        do ii=1,nb
          do kk=1,ll
            this%Chan(idx_channel)%mat(rows(kk,lev),as0+ii)=res(kk,ii)
          end do
        end do
        deallocate(tmpmat,res,terms,stamp,nt)
      end do
    end do
    !$omp end parallel do

#else
    integer :: m1, m2, m3
    real(8), allocatable, save :: NASLab(:,:)
    !$omp threadprivate(NASLab)
    real(8) :: time
    type(sys) :: s

    J = this%ChLab%GetJ()
    Jab = this%ChLab%GetJ12()
    !$omp parallel private(idx_channel, ichJac, Ncm, Lcm, E_cm, ChJac, Jr, idx_jacobi, &
    !$omp & nas, E_jac, idx_lab, labqns, tab, E_lab, oa, ob, oc, tc, m1, m2, m3) num_threads(nthreads)
    !$omp do schedule(dynamic)
    do idx_channel = 1, this%GetNumberChannels()
      allocate( NASLab( this%ChLab%GetNumberStates(), this%Chan(idx_channel)%GetNumberNASJacCMStates()) )
      NASLab(:,:) = 0.d0
      Ncm = this%GetNcm(idx_channel)
      Lcm = this%GetLcm(idx_channel)
      E_cm = 2*Ncm + Lcm
      ichJac = this%GetJacobiIndex(idx_channel)
      ChJac => this%SpJac%GetChannel(ichJac)
      Jr = ChJac%GetJ()
      !time = omp_get_wtime()
      do idx_jacobi = 1, this%Chan(idx_channel)%GetNumberNASJacCMStates()
        nas => ChJac%GetNAS(idx_jacobi)
        E_jac = ChJac%GetENAS(idx_jacobi) + E_cm
        do idx_lab = 1, this%ChLab%GetNumberStates()
          labqns => this%GetLab( idx_lab )
          tab = labqns%t12
          E_lab = labqns%Nmax
          if(E_jac /= E_lab) cycle
          oa => labqns%o1
          ob => labqns%o2
          oc => labqns%o3
          tc = func_tcoef(oa%n, oa%l, oa%j, ob%n, ob%l, ob%j, oc%n, oc%l, oc%j, jab, tab, &
              & Ncm, Lcm, nas%GetN12(), nas%GetL12(), nas%GetS12(), nas%GetJ12(), nas%GetT12(), &
              & nas%GetN3(), nas%GetL3(), nas%GetJ3(), Jr, J)
          NASLab(idx_lab,idx_jacobi) = tc
        end do
      end do
      !call timer%add(s%str("T coefficient NAS"), omp_get_wtime()-time)

      !time = omp_get_wtime()
      m1 = size(NASLab,1)
      m2 = size(NASLab,2)
      m3 = this%Chan(idx_channel)%GetNumberASJacCMStates()
      call dgemm('n','n',m1,m3,m2,1.d0,NASLab,m1,jpt(ichJac)%cfp(:m2,:m3),m2,0.d0,this%Chan(idx_channel)%mat,m1)
      !call timer%add(s%str("T coefficient NAS->AS"), omp_get_wtime()-time)
      deallocate( NASLab )
    end do
    !$omp end do
    !$omp end parallel
#endif
  contains
    function func_tcoef(na,la,ja,nb,lb,jb,nc,lc,jc,Jab,tab,&
          & Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J,terms,stamp,nt,key) result(r)
      use MyLibrary, only: hat
      real(8),optional :: terms(:,0:,0:)
      integer,optional :: stamp(0:,0:),nt(0:,0:),key
      integer, intent(in) :: na,la,ja,nb,lb,jb,nc,lc,jc,jab,tab
      integer, intent(in) :: Ncm, Lcm, n12,l12,s12,j12,t12,n3,l3,j3,jrel,J
      real(8) :: r
      ! --- for tcoef ---
      integer :: lab_min, lab_max, lab, lit_min, lit_max, lit, nit
      integer :: LLam_min, LLam_max, LLam, lam_min, lam_max, lam
      real(8) :: flab, flit, fLLam, flam
      integer :: k

      r = 0.d0
      if(t12 /= tab) return
      lab_min = max(iabs(jab-s12), iabs(la-lb))
      lab_max = min(     jab+s12,       la+lb)
      do lab = lab_min, lab_max
        flab = dble(2*lab+1) * ls2j_2%get(2*la, 1, ja, 2*lb, 1, jb, 2*lab, 2*s12, 2*jab)
        if(abs(flab) < 1.d-16) cycle

        lit_min = max(iabs(lab-l12), iabs(jab-j12))
        lit_max = min(     lab+l12,       jab+j12, 2*na+la+2*nb+lb-2*n12-l12, 2*Ncm+lcm+2*n3+l3-2*nc-lc)
        lit_min=lit_min+modulo(la+lb-l12-lit_min,2)
        do lit = lit_min, lit_max, 2
          nit = (2*na + la + 2*nb + lb - 2*n12 - l12 - lit) / 2
          flit = tmbk_1%get(nit, lit, n12, l12, na, la, nb, lb, lab) * &
              & Lls%get(2*lit, 2*l12, 2*lab, 2*s12, 2*jab, 2*j12)
          if(abs(flit) < 1.d-16) cycle

#if defined(single_precision) || defined(half_precision)
          if(stamp(lit,nc)/=key) then
            stamp(lit,nc)=key
            nt(lit,nc)=0
#endif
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
#if defined(single_precision) || defined(half_precision)
              nt(lit,nc)=nt(lit,nc)+1
              terms(nt(lit,nc),lit,nc)=flam*fLLam
#else
              r = r + flam * fLLam * flab * flit
#endif

            end do
          end do
#if defined(single_precision) || defined(half_precision)
          end if
          do k=1,nt(lit,nc)
            r=r+terms(k,lit,nc)*flab*flit
          end do
#endif
        end do
      end do
      r = r * hat(ja) * hat(jb) * hat(jc) * hat(2*jab) * hat(2*s12) * hat(2*j12) * hat(j3) * hat(jrel) * &
          & (-1.d0)**( s12+l12+1+j12+lc+l3+ (jc+J)/2 )
    end function func_tcoef
  end subroutine set_transjac2lab_as_lab

#ifdef single_precision
  ! A tile contains lab rows of one energy. Initially, consecutive rows
  ! with identical angular quantum numbers share the Wigner factors.
  subroutine group_no2b(this, q)
    class(TransJac2LabChanIsospinNO2BSingle), intent(inout) :: this
    integer, intent(inout) :: q(:,:)
    integer, allocatable :: first(:), row(:), original(:)
    integer :: i, lo, hi, n, m, e, k, perm(tile_size), jab(tile_size)
    call group_lab_rows(q, this%Nmax, first, row)
    allocate(original(size(row)))
    do i = 1, size(row)
      original(row(i)) = i
    end do
    n = 0
    do e = 0, this%Nmax
      n = n + (first(e+1)-first(e)+tile_size-1)/tile_size
    end do
    allocate(this%tiles(n))
    jab = this%GetJ12()
    k = 0
    do e = this%Nmax, 0, -1
      do lo = first(e), first(e+1)-1, tile_size
        hi = min(lo+tile_size, first(e+1))-1
        m = hi-lo+1
        k = k+1
        associate(tile => this%tiles(k))
          tile%energy = e
          call group_angular_rows(q(:,lo:hi), m, jab(:m), perm(:m), tile%groups)
          tile%q = q(:,lo-1+perm(:m))
          tile%row = original(lo:hi)
          tile%order = perm(:m)
        end associate
      end do
    end do
    !$omp parallel do schedule(dynamic) num_threads(min(this%workers,max(1,n)))
    do i = 1, size(this%tiles)
      call prepare_pair(this%tiles(i), jab(1))
    end do
    !$omp end parallel do
  end subroutine group_no2b

  ! All Jacobi columns contributing to a tile share E_lab, Jab and lc,jc.
  ! Reorder the rows by (tab,nc), retaining the original output permutation.
  ! The first TM bracket then depends only on (lab,n12,l12,lit) and the row,
  ! irrespective of the CM motion, spectator and relative total angular momentum.
  subroutine prepare_pair(tile, jab)
    use MyLibrary, only: hat
    type(LabTile), intent(inout) :: tile
    integer, intent(in) :: jab
    integer :: m, nmax, e, i, k, nc, t, lo, hi, la, lb, ja, jb, n12, l12, lab, s12
    integer :: lit, nit, idx, ld, limit, perm(size(tile%row)), old(size(tile%row))
    integer, allocatable :: next(:,:)

    m = size(tile%row)
    nmax = maxval(tile%q(7,:))
    allocate(tile%edge(0:nmax+1,0:1), next(0:nmax,0:1))
    next = 0
    do i = 1, m
      nc = tile%q(7,i)
      t = tile%q(10,i)
      next(nc,t) = next(nc,t) + 1
    end do
    k = 1
    do t = 0, 1
      do nc = 0, nmax
        tile%edge(nc,t) = k
        k = k + next(nc,t)
        next(nc,t) = tile%edge(nc,t)
      end do
      tile%edge(nmax+1,t) = k
    end do
    do i = 1, m
      nc = tile%q(7,i)
      t = tile%q(10,i)
      k = next(nc,t)
      perm(k) = i
      old(i) = k
      next(nc,t) = k+1
    end do

    ! Only four spin/orbital couplings are possible at a given Jab.
    allocate(tile%flab(m,-1:1,0:1), tile%ha(m), tile%hb(m))
    tile%flab = 0.d0
    do i = 1, size(tile%groups)-1
      lo = tile%groups(i)
      hi = tile%groups(i+1)-1
      la = tile%q(2,lo)
      ja = tile%q(3,lo)
      lb = tile%q(5,lo)
      jb = tile%q(6,lo)
      tile%ha(old(lo:hi)) = hat(ja)
      tile%hb(old(lo:hi)) = hat(jb)
      do s12 = 0, 1
        do lab = max(abs(jab-s12),abs(la-lb)), min(jab+s12,la+lb)
          associate(f => tile%flab(:,lab-jab,s12))
            f(old(lo:hi)) = dble(2*lab+1)*ls2j_2%get(2*la,1,ja,2*lb,1,jb,2*lab,2*s12,2*jab)
          end associate
        end do
      end do
    end do
    where(abs(tile%flab) < 1.d-16) tile%flab = 0.d0
    ! Compose the two permutations. T rows now follow increasing lab indices
    ! within each tile, so an output strip only needs a prefix or a suffix.
    tile%order = tile%order(perm)
    tile%q = tile%q(:,perm)
    deallocate(tile%groups)

    ! Energy conservation fixes 2*nit = e - 2*nc - 2*n12 - l12 - lit.
    e = tile%energy - tile%q(8,1)
    allocate(tile%idx(0:e,0:e,0:e/2,-1:1))
    idx = 0
    do lab = max(0,jab-1), jab+1
      do n12 = 0, e/2
        do l12 = 0, e-2*n12
          ld = e-2*n12-l12
          do lit = abs(lab-l12), min(ld,lab+l12)
            if(mod(ld-lit,2) /= 0) cycle
            idx = idx + 1
            tile%idx(lit,l12,n12,lab-jab) = idx
          end do
        end do
      end do
    end do
    allocate(tile%tm1(m,idx))
    do lab = max(0,jab-1), jab+1
      do n12 = 0, e/2
        do l12 = 0, e-2*n12
          ld = e-2*n12-l12
          do lit = abs(lab-l12), min(ld,lab+l12)
            if(mod(ld-lit,2) /= 0) cycle
            idx = tile%idx(lit,l12,n12,lab-jab)
            limit = (ld-lit)/2
            do t = 0, 1
              do nc = 0, min(limit,nmax)
                nit = limit-nc
                do k = tile%edge(nc,t), tile%edge(nc+1,t)-1
                  la = tile%q(2,k)
                  lb = tile%q(5,k)
                  tile%tm1(k,idx) = 0.d0
                  if(lab < abs(la-lb) .or. lab > la+lb) cycle
                  tile%tm1(k,idx) = tmbk_1%get(nit,lit,n12,l12,tile%q(1,k),la,tile%q(4,k),lb,lab)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine prepare_pair

  ! Keep the NAS order within each pair isospin, omitting zero rows
  ! from the projection. The FP64 CFP stored in the basis is untouched.
  subroutine split_cfp(jac, n, tab)
    type(ThreeBodyJacIsoChan), intent(in), target :: jac
    integer, intent(in) :: n
    type(SplitShell), intent(out) :: tab
    type(NonAntisymmetrizedIsoQNs3), pointer :: nas
    integer :: nn, na, i, t, k
    nn = jac%cfp(n)%GetNumberNAStates()
    na = jac%cfp(n)%GetNumberAStates()
    allocate(tab%x(nn,na),tab%idx(nn))
    k = 1
    do t = 0, 1
      tab%first(t) = k
      do i = 1, nn
        nas => jac%GetNAS(n,i)
        if(nas%GetT12() /= t) cycle
        tab%idx(k) = i
        k = k+1
      end do
    end do
    tab%first(2) = k
    if(k /= nn+1) error stop 'Invalid CFP isospin partition'
    do i = 1, na
      tab%x(:,i) = real(jac%cfp(n)%m(i,tab%idx))
    end do
  end subroutine split_cfp

  ! A single operator owns this read-only copy over its lab transformation.
  ! Fall back to packing on demand above 1.5 GiB per rank.
  subroutine prepare_v32(vjac)
    type(ThreeBodyJacOpIso), intent(in) :: vjac
    integer :: i, ierr_alloc, limit, ios
    integer(8) :: n
    character(32) :: env

    if(allocated(cache32)) deallocate(cache32)
    limit = 1536
    call get_environment_variable('NUHAMIL_V32_CACHE_MIB', env, status=ios)
    if(ios == 0 .and. len_trim(env) > 0) then
      read(env,*,iostat=ios) limit
      if(ios /= 0) limit = 1536
    end if
    if(limit <= 0) return
    n = 0
    do i = 1, size(jpt)
      if(jpt(i)%start(ubound(jpt(i)%start,1)) <= 1) cycle
      if(.not.allocated(vjac%MatCh(i,i)%m)) return
      n = n + size(vjac%MatCh(i,i)%m,kind=8)
    end do
    if(n > min(limit,1536)*262144_8) return
    allocate(cache32(size(jpt)), stat=ierr_alloc)
    if(ierr_alloc /= 0) return
    do i = 1, size(jpt)
      if(jpt(i)%start(ubound(jpt(i)%start,1)) <= 1) cycle
      associate(v => vjac%MatCh(i,i)%m)
        allocate(cache32(i)%x(size(v,1),size(v,2)),stat=ierr_alloc)
        if(ierr_alloc /= 0) then
          deallocate(cache32)
          return
        end if
      end associate
    end do
    !$omp parallel do schedule(dynamic)
    do i = 1, size(jpt)
      if(.not.allocated(cache32(i)%x)) cycle
      cache32(i)%x(:,:) = real(vjac%MatCh(i,i)%m)
    end do
    !$omp end parallel do
  end subroutine prepare_v32

  subroutine pair_column(tile, m, col, jab, Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J)
    use MyLibrary, only: hat
    type(LabTile), intent(in) :: tile
    integer, intent(in) :: m, jab, Ncm, Lcm, n12, l12, s12, j12, t12, n3, l3, j3, jrel, J
    real(4), intent(out) :: col(*)
    integer :: lab, lit, lit_min, lit_max, LLam_min, LLam_max, LLam, lam_min, lam_max, lam
    integer :: lo, hi, lc, jc, limit, nc, maxnc, k, idx, ld
    real(8) :: r(m), flit, fLLam, flam, ls, tmp
    real(8) :: right(0:ubound(tile%edge,1)-1,0:tile%energy)
    logical :: ready(0:tile%energy)

    lc = tile%q(8,1)
    jc = tile%q(9,1)
    lo = tile%edge(0,t12)
    hi = tile%edge(ubound(tile%edge,1),t12)-1
    if(lo > hi) return
    col(1:hi-lo+1) = 0.0
    ld = 2*Ncm+Lcm+2*n3+l3-lc
    if(ld < 2*tile%q(7,lo)+abs(jab-j12)) return
    r(lo:hi) = 0.d0
    ready = .false.
    do lab = abs(jab-s12), jab+s12
      lit_min = max(abs(lab-l12), abs(jab-j12))
      lit_max = min(lab+l12, jab+j12, ld-2*tile%q(7,lo))
      lit_min = lit_min + modulo(ld-lit_min,2)
      do lit = lit_min, lit_max, 2
        LLam_min = max(abs(2*j12-J), abs(2*lit-jc), abs(2*Lcm-j3))
        LLam_max = min(    2*j12+J,      2*lit+jc,      2*Lcm+j3)
        if(LLam_min > LLam_max) cycle
        ls = Lls%get(2*lit,2*l12,2*lab,2*s12,2*jab,2*j12)
        if(ls == 0.d0) cycle
        idx = tile%idx(lit,l12,n12,lab-jab)
        limit = (ld-lit)/2
        maxnc = min(limit,ubound(tile%edge,1)-1)
        ! At fixed NAS, the spectator sum depends on lit and nc only.
        if(.not. ready(lit)) then
          ready(lit) = .true.
          right(:maxnc,lit) = 0.d0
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
              do nc = 0, maxnc
                if(tile%edge(nc,t12) == tile%edge(nc+1,t12)) cycle
                tmp = flam * tmbk_2%get(Ncm,Lcm,n3,l3,limit-nc,lit,nc,lc,lam)
                if(abs(tmp) < 1.d-16) cycle
                right(nc,lit) = right(nc,lit) + tmp * fLLam
              end do
            end do
          end do
        end if
        do nc = 0, maxnc
          if(right(nc,lit) == 0.d0) cycle
          !$omp simd private(flit)
          do k = tile%edge(nc,t12), tile%edge(nc+1,t12)-1
            flit = tile%tm1(k,idx) * ls
            if(abs(flit) >= 1.d-16) r(k) = r(k) + right(nc,lit) * tile%flab(k,lab-jab,s12) * flit
          end do
        end do
      end do
    end do
    col(1:hi-lo+1) = real(r(lo:hi) * tile%ha(lo:hi) * tile%hb(lo:hi) * hat(jc) * hat(2*jab) * hat(2*s12) * &
        & hat(2*j12) * hat(j3) * hat(jrel) * (-1.d0)**(s12+l12+1+j12+lc+l3+(jc+J)/2))
  end subroutine pair_column

  subroutine make_no2b_block(this, k, tile, t)
    class(TransJac2LabChanIsospinNO2BSingle), intent(in) :: this
    integer, intent(in) :: k
    type(LabTile), intent(in) :: tile
    type(matrix32), intent(out) :: t
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(NonAntisymmetrizedIsoQNs3), pointer :: nas
    integer :: n, ch, ncm, lcm, i, m, nn, na
    integer :: it, lo, hi, ii, mm, nn_tot, jrel, jab, jl
    real(4), allocatable :: raw(:,:), proj(:,:)

    ch = this%JacobiChannel(k)
    ncm = this%Ncm(k)
    lcm = this%Lcm(k)
    n = tile%energy - 2*ncm - lcm
    if(n < 0 .or. n > ubound(jpt(ch)%shell,1)) return
    if(.not.allocated(jpt(ch)%shell(n)%x)) return
    jac => this%SpJac%GetChannel(ch)
    m = size(tile%row)
    jab = this%GetJ12()
    jrel = jac%GetJ()
    jl = this%GetJ()
    associate(tab => jpt(ch)%shell(n))
      nn_tot = size(tab%x,1)
      na = size(tab%x,2)
      allocate(t%x(m,na),proj(m,na))
      do it = 0, 1
        lo = tile%edge(0,it)
        hi = tile%edge(ubound(tile%edge,1),it)-1
        if(hi < lo) cycle
        ii = tab%first(it)
        nn = tab%first(it+1)-ii
        if(nn <= 0) then
          proj(lo:hi,:) = 0.0
          cycle
        end if
        mm = hi-lo+1
        allocate(raw(mm,nn))
        do i = 1, nn
          nas => jac%GetNAS(n,tab%idx(ii+i-1))
          call pair_column(tile, m, raw(:,i), jab, ncm, lcm, &
              & nas%GetN12(), nas%GetL12(), nas%GetS12(), nas%GetJ12(), it, &
              & nas%GetN3(), nas%GetL3(), nas%GetJ3(), jrel, jl)
        end do
        call sgemm('N','N',mm,na,nn,1.0,raw,mm,tab%x(ii,1),nn_tot,0.0,proj(lo,1),m)
        deallocate(raw)
      end do
      do i = 1, na
        t%x(tile%order,i) = proj(:,i)
      end do
    end associate
  end subroutine make_no2b_block

  ! Limit resident T storage to about 512 MiB, or one subchannel if larger.
  ! Every strip owns its lower-triangle entries for the current batch.
  ! No global nl x nl scratch is needed.
  subroutine contract_no2b(this, vjac, result)
    class(TransJac2LabChanIsospinNO2BSingle), intent(in) :: this
    type(ThreeBodyJacOpIso), intent(in) :: vjac
    real(4), intent(out) :: result(:)
    ! Reuse one projected panel across up to six tiles of the same energy.
    ! Split the free lab index so every lower-triangle element has one owner.
    integer, parameter :: nket = 6, width = 512, quantum = 128
    type :: Strip
      integer :: u, w, last_w, row, m, flip
      integer(8) :: cost
    end type Strip
    type :: Buffers
      real(4), allocatable :: packed(:), tmp(:,:), block(:,:,:)
    end type Buffers
    type(Strip), allocatable :: jobs(:)
    type(Buffers) :: work
    integer, allocatable :: lo(:), hi(:)
    integer(8), allocatable :: load(:,:)
    integer :: njobs, job
    type(matrix32), allocatable :: t(:,:)
    type(sys) :: s
    integer(8), parameter :: max_elements = 128_8*1024*1024
    integer(8) :: total, extra
    integer :: first, last, k, a, ch, n, nt, workers
    real(8) :: time

    nt = size(this%tiles)
    allocate(lo(nt), hi(nt), load(nt,nt), jobs(2*nt*nt*((tile_size+quantum-1)/quantum)))
    do a = 1, nt
      lo(a) = this%tiles(a)%row(1)
      hi(a) = this%tiles(a)%row(size(this%tiles(a)%row))
    end do
    result = 0.0
    first = 1
    do while(first <= this%NumberChannels)
      total = 0
      last = first-1
      do k = first, min(first+127,this%NumberChannels)
        ch = this%JacobiChannel(k)
        extra = 0
        do a = 1, nt
          n = this%tiles(a)%energy - 2*this%Ncm(k) - this%Lcm(k)
          if(n < 0 .or. n > ubound(jpt(ch)%shell,1)) cycle
          extra = extra + size(this%tiles(a)%row,kind=8)*(jpt(ch)%start(n+1)-jpt(ch)%start(n))
        end do
        if(k > first .and. total+extra > max_elements) exit
        last = k
        total = total + extra
      end do
      allocate(t(nt,first:last))
      workers = min(this%workers, max(1,nt*max(nt,last-first+1)))
      time = omp_get_wtime()
      !$omp parallel do collapse(2) schedule(dynamic) num_threads(workers)
      do k = first, last
        do a = 1, nt
          call make_no2b_block(this, k, this%tiles(a), t(a,k))
        end do
      end do
      !$omp end parallel do
      call timer%add(s%str("T coefficient"), omp_get_wtime()-time)
      time = omp_get_wtime()
      call plan_strips()
      !$omp parallel do schedule(dynamic,1) num_threads(workers) private(work)
      do job = 1, njobs
        call accumulate_strip(jobs(job), work)
      end do
      !$omp end parallel do
      call timer%add(s%str("TMTransChannel"), omp_get_wtime()-time)
      deallocate(t)
      first = last+1
    end do
  contains
    ! Adjacent tiles of the same ket energy use the same Jacobi columns.
    ! Keep at most nket such tiles in the output buffer for one bra strip.
    subroutine plan_strips()
      integer :: u, w, v, z, l, m, mstep, i, j, gap, nc, flip
      integer(8) :: budget, all_work
      type(Strip) :: key

      load = 0
      all_work = 0
      do u = 1, nt
        m = size(this%tiles(u)%row)
        w = 1
        do while(w <= nt)
          v = w
          do while(v < min(nt,w+nket-1))
            if(this%tiles(v+1)%energy /= this%tiles(w)%energy) exit
            v = v+1
          end do
          ! Orient the product so the smaller shell usually sets the
          ! inner dimension of the second GEMM. The two directions use
          ! their own Jacobi blocks, even for real scalar interactions.
          nc = 0
          if(this%tiles(u)%energy >= this%tiles(w)%energy) then
            do z = w, v
              nc = nc + size(this%tiles(z)%row)
            end do
          end if
          if(nc > 0) then
            do l = first, last
              if(.not.allocated(t(u,l)%x) .or. .not.allocated(t(w,l)%x)) cycle
              load(u,w) = load(u,w) + size(t(w,l)%x,2,kind=8)*(size(t(u,l)%x,2)+nc)
            end do
            all_work = all_work + m*load(u,w)
          end if
          w = v+1
        end do
      end do

      ! Split large tasks along free rows only. Neither the dot products
      ! nor the accumulation over subchannels and Jacobi panels are split.
      budget = max(1_8, all_work/(2*workers))
      njobs = 0
      do w = 1, nt
        if(all(load(:,w) == 0)) cycle
        v = w
        do while(v < min(nt,w+nket-1))
          if(this%tiles(v+1)%energy /= this%tiles(w)%energy) exit
          v = v+1
        end do
        do u = 1, nt
          if(load(u,w) == 0) cycle
          m = size(this%tiles(u)%row)
          mstep = min(int(tile_size,8), budget/load(u,w))
          mstep = max(quantum, (mstep/quantum)*quantum)
          mstep = min(mstep, 2*quantum)
          do flip = 0, 1
            if(flip == 1 .and. this%tiles(w)%energy == this%tiles(u)%energy) exit
            do i = 1, m, mstep
              j = min(m,i+mstep-1)
              if(flip == 0 .and. this%tiles(u)%row(j) < minval(lo(w:v))) cycle
              if(flip == 1 .and. this%tiles(u)%row(i) > maxval(hi(w:v))) cycle
              njobs = njobs+1
              jobs(njobs) = Strip(u, w, v, i, j-i+1, flip, load(u,w)*(j-i+1))
            end do
          end do
        end do
      end do

      ! Start expensive strips first to shorten the tail of each batch.
      gap = njobs/2
      do while(gap > 0)
        do i = gap+1, njobs
          key = jobs(i)
          j = i
          do while(j > gap)
            if(jobs(j-gap)%cost >= key%cost) exit
            jobs(j) = jobs(j-gap)
            j = j-gap
          end do
          jobs(j) = key
        end do
        gap = gap/2
      end do
    end subroutine plan_strips

    subroutine accumulate_strip(task, buf)
      type(Strip), intent(in) :: task
      type(Buffers), intent(inout) :: buf
      integer :: u, w, m, ld, z, l, ec, channel, na, nb, ia, ib, off, n, i, j
      integer :: nout, ids(nket), ncol(nket), start(nket), bottom, shift, bra, ket, top, p, mx
      integer(8) :: idx

      u = task%u
      w = task%w
      m = task%m
      ld = size(this%tiles(u)%row)
      top = this%tiles(u)%row(task%row+m-1)
      bottom = this%tiles(u)%row(task%row)
      nout = 0
      mx = 0
      ! In the ordered lab basis a strip can only intersect a prefix
      ! of the other tile, or a suffix for the transposed contraction.
      do z = w, task%last_w
        if(task%flip == 0) then
          if(lo(z) > top) cycle
          shift = 0
          j = count(this%tiles(z)%row <= top)
        else
          if(hi(z) < bottom) cycle
          shift = count(this%tiles(z)%row < bottom)
          j = size(this%tiles(z)%row)-shift
        end if
        nout = nout+1
        ids(nout) = z
        start(nout) = shift
        ncol(nout) = j
        mx = max(mx,ncol(nout))
      end do
      if(nout == 0) return
      if(allocated(buf%block)) then
        if(size(buf%block,1) < m .or. size(buf%block,2) < mx .or. size(buf%block,3) < nout) then
          i = max(m, size(buf%block,1))
          j = max(mx, size(buf%block,2))
          p = max(nout, size(buf%block,3))
          deallocate(buf%block)
          allocate(buf%block(i,j,p))
        end if
      else
        allocate(buf%block(m,mx,nout))
      end if
      do p = 1, nout
        buf%block(1:m,1:ncol(p),p) = 0.0
      end do
      do l = first, last
        if(.not.allocated(t(u,l)%x) .or. .not.allocated(t(w,l)%x)) cycle
        channel = this%JacobiChannel(l)
        ec = 2*this%Ncm(l) + this%Lcm(l)
        ia = jpt(channel)%start(this%tiles(u)%energy-ec)
        ib = jpt(channel)%start(this%tiles(w)%energy-ec)
        na = size(t(u,l)%x,2)
        nb = size(t(w,l)%x,2)
        if(.not.allocated(cache32)) then
          if(allocated(buf%packed)) then
            if(size(buf%packed) < na*min(width,nb)) deallocate(buf%packed)
          end if
          if(.not.allocated(buf%packed)) allocate(buf%packed(na*min(width,nb)))
        end if
        if(allocated(buf%tmp)) then
          if(size(buf%tmp,1) < m) deallocate(buf%tmp)
        end if
        if(.not.allocated(buf%tmp)) allocate(buf%tmp(m,width))
        do off = 0, nb-1, width
          n = min(width,nb-off)
          if(allocated(cache32)) then
            if(task%flip == 0) then
              call sgemm('N','N',m,n,na,1.0,t(u,l)%x(task%row,1),ld, &
                  & cache32(channel)%x(ia,ib+off),size(cache32(channel)%x,1),0.0,buf%tmp,size(buf%tmp,1))
            else
              call sgemm('N','T',m,n,na,1.0,t(u,l)%x(task%row,1),ld, &
                  & cache32(channel)%x(ib+off,ia),size(cache32(channel)%x,1),0.0,buf%tmp,size(buf%tmp,1))
            end if
          else
            if(task%flip == 0) then
              do j = 1, n
                buf%packed(1+na*(j-1):na*j) = real(vjac%MatCh(channel,channel)%m(ia:ia+na-1,ib+off+j-1))
              end do
              call sgemm('N','N',m,n,na,1.0,t(u,l)%x(task%row,1),ld,buf%packed,na, &
                  & 0.0,buf%tmp,size(buf%tmp,1))
            else
              ! (T_w V_wu T_u^T)^T = T_u V_wu^T T_w^T. Do not substitute V_uw.
              do j = 1, na
                buf%packed(1+n*(j-1):n*j) = real(vjac%MatCh(channel,channel)%m(ib+off:ib+off+n-1,ia+j-1))
              end do
              call sgemm('N','T',m,n,na,1.0,t(u,l)%x(task%row,1),ld,buf%packed,n, &
                  & 0.0,buf%tmp,size(buf%tmp,1))
            end if
          end if
          do p = 1, nout
            z = ids(p)
            j = size(t(z,l)%x,1)
            call sgemm('N','T',m,ncol(p),n,6.0,buf%tmp,size(buf%tmp,1),t(z,l)%x(start(p)+1,off+1),j, &
                & 1.0,buf%block(1,1,p),size(buf%block,1))
          end do
        end do
      end do
      ! Select by original bra and ket indices, never by energy alone.
      if(task%flip == 0) then
        do i = 1, m
          bra = this%tiles(u)%row(task%row+i-1)
          idx = int(bra,8)*(bra-1)/2
          do p = 1, nout
            z = ids(p)
            do j = 1, ncol(p)
              ket = this%tiles(z)%row(j)
              if(ket > bra) exit
              result(idx+ket) = result(idx+ket) + buf%block(i,j,p)
            end do
          end do
        end do
      else
        do p = 1, nout
          z = ids(p)
          do j = 1, ncol(p)
            bra = this%tiles(z)%row(start(p)+j)
            idx = int(bra,8)*(bra-1)/2
            do i = 1, m
              ket = this%tiles(u)%row(task%row+i-1)
              if(ket > bra) exit
              result(idx+ket) = result(idx+ket) + buf%block(i,j,p)
            end do
          end do
        end do
      end if
    end subroutine accumulate_strip
  end subroutine contract_no2b
#endif

#ifdef single_precision
  subroutine store_couplings(this, jac, Nmax, scalar_only, vjac)
    type(ThreeBodyJacOpIso), optional, intent(in) :: vjac
#else
  subroutine store_couplings(this, jac, Nmax, scalar_only)
#endif
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(inout) :: this
    logical, optional, intent(in) :: scalar_only
    type(ThreeBodyJacIsoSpace), intent(in) :: jac
    integer, intent(in) :: Nmax
    integer :: ch, n_phys, n_orth, i, j, N
    type(DMat) :: cfp

    call Lls%init(0,2*Nmax,.false., 0,2*Nmax,.false., 0,2,.false., jsum_dmax=2*Nmax+2)
    call e3o3%init(0,2*Nmax+2,.false., 0,2*Nmax,.false., 1,2*Nmax+1,.true., &
      &         j12dmin_in=0, j12dmax_in=2*Nmax+2, j23dmin_in=1, j23dmax_in=2*Nmax+3, jsum_dmax=2*Nmax+3)
    call e2o4%init(0,2*Nmax,.false.,1,2*Nmax+1,.true., 0,2*Nmax+2,.false., &
      &         j12dmin_in=1, j12dmax_in=2*Nmax+3, j23dmin_in=1, j23dmax_in=2*Nmax+3, jsum_dmax=2*Nmax+3)
    call ls2j_2%init(0,2*Nmax,.false., 1,1,.true., 0,2*Nmax,.false., 1,1,.true., jsum_dmax=2*Nmax+2)
    call tmbk_1%init(Nmax, 1.d0)
    call tmbk_2%init(Nmax, 2.d0)
    allocate(jpt( jac%GetNumberChannels() ))
#ifdef single_precision
    ! Tensor bra and ket may have distinct channel layouts. Keep their
    ! original dense interface, including the full CFP table.
    this%scalar_blocks = .false.
    if(present(scalar_only)) this%scalar_blocks = scalar_only
    if(this%scalar_blocks) then
      do ch = 1, jac%GetNumberChannels()
        associate(channel => jac%jpt(ch))
          n = min(Nmax,channel%GetNmax())
          allocate(jpt(ch)%shell(0:n), jpt(ch)%start(0:n+1))
          call shell_offsets(channel, n, jpt(ch)%start)
          do i = 0, n
            if(channel%cfp(i)%GetNumberAStates() == 0) cycle
            call split_cfp(channel, i, jpt(ch)%shell(i))
          end do
        end associate
      end do
      if(present(vjac)) call prepare_v32(vjac)
      return
    end if
#endif
    do ch = 1, jac%GetNumberChannels()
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
    end do
  end subroutine store_couplings

  subroutine release_couplings(this)
    class(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)), intent(in) :: this
    integer :: ch
#ifdef single_precision
    if(allocated(cache32)) deallocate(cache32)
#endif
    call tmbk_2%fin()
    call tmbk_1%fin()
    call ls2j_2%fin()
    call Lls%fin()
    call e3o3%fin()
    call e2o4%fin()
    do ch = 1, size(jpt)
      if(allocated(jpt(ch)%cfp)) deallocate(jpt(ch)%cfp)
    end do
    deallocate(jpt)
  end subroutine release_couplings
