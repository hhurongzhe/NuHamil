module NNNForceHOIsospin
  use MPIFunction, only: myrank
  use omp_lib
  use ClassSys
  use LinAlgLib
  use ThreeBodyJacOpsChanIso
  implicit none
  type, extends(ThreeBodyJacOpChanIso) :: NNNForceIsospin
  contains
    procedure :: InitNNNForce
    procedure :: SetNNNForce
    generic :: init => InitNNNForce
  end type NNNForceIsospin
  type(sys), private :: sy
contains

  subroutine InitNNNForce(this,jacobi_ch)
    class(NNNForceIsospin), intent(inout) :: this
    type(ThreeBodyJacIsoChan), target, intent(in) :: jacobi_ch
    type(sys) :: s
    call this%init(jacobi_ch, jacobi_ch, s%str('NNNint'))
    this%is_init = .true.
  end subroutine InitNNNForce

  ! Only evolved interactions need a transformation on disk.
  logical function nnn_force_cached(jac, params, fv, fut)
    use NuHamilInput, only: InputParameters
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    type(InputParameters), intent(in) :: params
    type(str), optional, intent(out) :: fv, fut
    type(ThreeBodyJacOpChanIso) :: op
    type(str) :: f
    type(sys) :: s

    f = op%GetFileName(jac,params%hw,s%str('NNNint'),params,params%lambda)
    if(present(fv)) fv = f
    nnn_force_cached = s%isfile(f)
    if(params%renorm%val == 'bare') return

    f = op%GetFileName(jac,params%hw,s%str('UT'),params,params%lambda)
    if(present(fut)) fut = f
    nnn_force_cached = nnn_force_cached .and. s%isfile(f)
  end function nnn_force_cached

  subroutine cache_nnn_force(jac, params)
    use NuHamilInput, only: InputParameters
    type(ThreeBodyJacIsoChan), target, intent(in) :: jac
    type(InputParameters), intent(in) :: params
    type(NNNForceIsospin) :: v3
    type(ThreeBodyJacOpChanIso) :: U
    type(sys) :: s

    if(jac%GetNumberNAStates() < 1 .or. jac%GetNumberAStates() < 1) return
    if(params%NN_only) then
      write(*,'(a)') 'To calculate the 3BME, turn NN_only to .false.'
      return
    end if
    if(nnn_force_cached(jac, params)) return

    call v3%InitNNNForce(jac)
    if(params%renorm%val == 'bare') then
      call v3%SetNNNForce(params=params)
    else
      call U%init(jac,jac,s%str('UT'))
      call v3%SetNNNForce(U, params)
      call U%fin()
    end if
    call v3%fin()
  end subroutine cache_nnn_force

  subroutine SetNNNForce(this, U, params)
    use NuHamilInput, only: InputParameters
    class(NNNForceIsospin), intent(inout) :: this
    type(ThreeBodyJacOpChanIso), optional, intent(inout) :: U
    type(InputParameters), intent(in) :: params
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(str) :: fv, fut
    integer :: wunit = 300, runit = 301
    type(sys) :: s
    logical :: bare

    if(.not. this%is_init) then
      write(*,*) "Initialize 'this' before calling SetNNNForce: NNNForceHOIsospin.F90"
      return
    end if
    jac => this%jacobi_ch_ket
    bare = params%renorm%val == 'bare'
    if(present(U)) then
      if(.not. U%is_init) error stop "Initialize U before calling SetNNNForce"
      if(bare) call U%eye(jac%GetNumberAStates())
    else if(.not. bare) then
      error stop "SetNNNForce requires U for an evolved interaction"
    end if

    if(nnn_force_cached(jac, params, fv, fut)) then
      open(runit,file=fv%val,status='old',form='unformatted',access='stream')
      call this%readf(jac,runit,jac%GetNmax(),params%hw,&
          & params%hw_target,params%hw_conversion)
      close(runit)
      if(bare) return

      open(runit,file=fut%val,status='old',form='unformatted',access='stream')
      call U%readf(jac,runit,jac%GetNmax(),params%hw,&
          & params%hw_target,params%hw_conversion)
      close(runit)
      return
    end if

    if(bare) then
      ! Avoid subtracting a rounded NN cache from the in-memory interaction.
      this%m = 0.d0
      if(params%genuine_3bf .and. jac%GetJ() <= params%j3max_initial_3nf) then
        call set_genuine_three_body_interaction(this, params)
      end if
    else
      call set_nnn_force_ho_isospin(this,U, params)
    end if
    if(.not. s%isfile(fv)) then
      open(wunit,file=fv%val,status='new',form='unformatted',access='stream')
      call this%writef(wunit)
      close(wunit)
    end if
    if(bare) return

    if(.not. s%isfile(fut)) then
      open(wunit,file=fut%val,status='new',form='unformatted',access='stream')
      call U%writef(wunit)
      close(wunit)
    end if
  end subroutine SetNNNForce

  subroutine set_nnn_force_ho_isospin(this, U, params)
    use NuHamilInput, only: InputParameters
    use TwoBodyRelativeSpace
    use NNForceIsospin
    use TwoBodyRelOpsIso
    use ThreeBodyJacobiSpace
    type(NNNForceIsospin), intent(inout) :: this
    type(ThreeBodyJacOpChanIso), intent(inout) :: U
    type(InputParameters), intent(in) :: params ! used only for kinetic term
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(TwoBodyRelSpaceSpinIsoHOBasis) :: relspin
    type(TwoBodyRelSpaceIsoHOBasis) :: rel
    type(TwoBodyRelOpIso) :: vnn_bare_rel, vnn_sub_rel, kin_rel
    type(NNForceHOIsospin) :: vnn_bare_relspin, vnn_sub_relspin, U_bare_relspin, U_sub_relspin
    type(ThreeBodyJacOpChanIso) :: T_jac, vnn_jac, vnn_sub_jac, Generator
    type(NNNForceIsospin) :: v3n_jac
    type(DMat) :: h, h_reference
    type(InputParameters) :: input
    type(EigenSolSymD) :: diag
    real(8), allocatable :: flow_lambdas(:)
    real(8) :: alpha_start
    integer :: ndim, ilambda
    logical :: cache_flow
    type(sys) :: s


    jac => this%jacobi_ch_ket
    !call relspin%init(jac%GetFrequency(), jac%GetNmax(), params%J2max_NNint)
    call relspin%init(jac%GetFrequency(), params%N2max, params%J2max_NNint)
    !call rel%init(jac%GetFrequency(), jac%GetNmax(), params%Jmax2)
    call rel%init(jac%GetFrequency(), params%N2max, params%Jmax2)
    ! -----
    call vnn_bare_relspin%init(relspin)
    call U_bare_relspin%init(relspin)
    input = params; input%renorm = s%str("bare")
    call vnn_bare_relspin%SetNNForceHOIsospin(U_bare_relspin, input)
    ! -----
    call vnn_sub_relspin%init(relspin)
    call U_sub_relspin%init(relspin)
    call vnn_sub_relspin%SetNNForceHOIsospin(U_sub_relspin, params)

    call vnn_bare_rel%init(rel,rel,s%str('NNint'))
    call vnn_sub_rel%init(rel,rel,s%str('NNint'))
    call vnn_bare_rel%SetTwoBodyScalarSpinBreaking(vnn_bare_relspin)
    call vnn_sub_rel%SetTwoBodyScalarSpinBreaking(vnn_sub_relspin)

    call vnn_bare_relspin%fin()
    call vnn_sub_relspin%fin()
    call U_bare_relspin%fin()
    call U_sub_relspin%fin()

    call kin_rel%init(rel,rel,s%str('kinetic'))
    call kin_rel%set()

    call T_jac%init(jac,jac,s%str('kinetic'))
    call vnn_jac%init(jac,jac,s%str('NNint'))
    call vnn_sub_jac%init(jac,jac,s%str('NNint'))
    call v3n_jac%init(jac,jac,s%str('NNNint'))

    call T_jac%set(kin_rel)
    call vnn_jac%set(vnn_bare_rel)
    call vnn_sub_jac%set(vnn_sub_rel)
    if(params%genuine_3bf) then
      call set_genuine_three_body_interaction(v3n_jac,params)
    end if
    h = T_jac%DMat + vnn_jac%DMat + v3n_jac%DMat

    if(params%renorm%val == 'srg') then
      select case( params%srg_generator%val )
      case( "kinetic" )
        Generator = T_jac
      case default
        Generator = set_srg_generator( jac, params%srg_generator )
      end select
      cache_flow = .false.
      if(allocated(params%cached_lambdas)) cache_flow = size(params%cached_lambdas) > 0
      if(cache_flow) then
        call get_flow_lambdas(params%lambda, params%cached_lambdas, flow_lambdas)
        h_reference = h
        alpha_start = 0.d0
        do ilambda = 1, size(flow_lambdas)
          call three_body_srg_evolution(h, Generator, U%DMat, flow_lambdas(ilambda), &
              & params%Nmax_srg_edge, alpha_start, h_reference)
          if(abs(flow_lambdas(ilambda) - params%lambda) > 1.d-10) then
            call cache_srg_point(flow_lambdas(ilambda), h, U%DMat)
          end if
        end do
        call h_reference%fin()
        deallocate(flow_lambdas)
      else
        call three_body_srg_evolution(h, Generator, U%DMat, params%lambda, params%Nmax_srg_edge)
      end if
    else
      call diag%init(h)
      call diag%DiagSym(h)
      ndim = min(5,size(diag%eig%v))
      write(*,"(a, i4, a, 5f12.6)") "myrank=", myrank, ", Eigen values of original 3-body H:    ", &
          & diag%eig%v(1:ndim)
      call diag%fin()
    end if
    this%DMat = h - T_jac%DMat - vnn_sub_jac%DMat
    call v3n_jac%fin()
    call vnn_jac%fin()
    call vnn_sub_jac%fin()
    call T_jac%fin()

    call kin_rel%fin()
    call vnn_bare_rel%fin()
    call vnn_sub_rel%fin()
    call relspin%fin()
    call rel%fin()
  contains
    subroutine cache_srg_point(lambda_cached, h_cached, u_cached)
      real(8), intent(in) :: lambda_cached
      type(DMat), intent(in) :: h_cached, u_cached
      type(InputParameters) :: cached_input
      type(NNForceHOIsospin) :: vnn_cached_relspin, U_cached_relspin
      type(TwoBodyRelOpIso) :: vnn_cached_rel
      type(ThreeBodyJacOpChanIso) :: vnn_cached_jac, ut_cached
      type(NNNForceIsospin) :: v3_cached
      type(str) :: fv_cached, fut_cached
      integer :: cached_unit = 302

      call ut_cached%init(jac, jac, s%str('UT'))
      fv_cached = ut_cached%GetFileName(jac,params%hw,s%str('NNNint'),params,lambda_cached)
      fut_cached = ut_cached%GetFileName(jac,params%hw,s%str('UT'),params,lambda_cached)

      if(.not. s%isfile(fv_cached)) then
        cached_input = params
        cached_input%lambda = lambda_cached
        call vnn_cached_relspin%init(relspin)
        call U_cached_relspin%init(relspin)
        call vnn_cached_relspin%SetNNForceHOIsospin(U_cached_relspin, cached_input)
        call vnn_cached_rel%init(rel, rel, s%str('NNint'))
        call vnn_cached_rel%SetTwoBodyScalarSpinBreaking(vnn_cached_relspin)
        call vnn_cached_jac%init(jac, jac, s%str('NNint'))
        call vnn_cached_jac%set(vnn_cached_rel)
        call v3_cached%init(jac, jac, s%str('NNNint'))
        v3_cached%DMat = h_cached - T_jac%DMat - vnn_cached_jac%DMat
        open(cached_unit,file=fv_cached%val,status='new',form='unformatted',access='stream')
        call v3_cached%writef(cached_unit)
        close(cached_unit)
        call v3_cached%fin()
        call vnn_cached_jac%fin()
        call vnn_cached_rel%fin()
        call vnn_cached_relspin%fin()
        call U_cached_relspin%fin()
      end if

      if(.not. s%isfile(fut_cached)) then
        ut_cached%DMat = u_cached
        open(cached_unit,file=fut_cached%val,status='new',form='unformatted',access='stream')
        call ut_cached%writef(cached_unit)
        close(cached_unit)
      end if
      call ut_cached%fin()
    end subroutine cache_srg_point
  end subroutine set_nnn_force_ho_isospin

  subroutine get_flow_lambdas(lambda_final, cached_lambdas, flow_lambdas)
    real(8), intent(in) :: lambda_final, cached_lambdas(:)
    real(8), allocatable, intent(out) :: flow_lambdas(:)
    real(8), allocatable :: work(:)
    real(8) :: tmp
    integer :: i, j, n

    allocate(work(size(cached_lambdas) + 1))
    work(:size(cached_lambdas)) = cached_lambdas
    work(size(work)) = lambda_final
    do i = 1, size(work) - 1
      do j = i + 1, size(work)
        if(work(j) > work(i)) then
          tmp = work(i)
          work(i) = work(j)
          work(j) = tmp
        end if
      end do
    end do
    n = 1
    do i = 2, size(work)
      if(abs(work(i) - work(n)) > 1.d-10) then
        n = n + 1
        work(n) = work(i)
      end if
    end do
    allocate(flow_lambdas(n))
    flow_lambdas = work(:n)
    deallocate(work)
  end subroutine get_flow_lambdas

  subroutine three_body_srg_evolution(h, gen, U, lambda, Nmax_srg_edge, alpha_start, h_reference)
    use MyLibrary, only: hc, m_proton, m_neutron
    use renormalization, only: SRGSolver
    type(DMat), intent(inout) :: h, U
    type(ThreeBodyJacOpChanIso), intent(in) :: gen
    integer, intent(in) :: Nmax_srg_edge
    real(8), intent(in) :: lambda
    real(8), intent(inout), optional :: alpha_start
    type(DMat), intent(in), optional :: h_reference
    type(ThreeBodyJacIsoChan), pointer :: ms
    real(8) :: lc, alpha
    type(SRGSolver) :: sol
    real(8) :: spectra(5,2)
    logical :: first_segment
    integer :: ndim, n_zero, ket
    integer, allocatable :: rhs_zero_term(:)

    if(size(h%m,kind=8) == 0) return
    lc = lambda * hc / dsqrt(2.d0 * m_proton * m_neutron / (m_proton + m_neutron))
    alpha = (1.d0 / lc) ** 4.d0

    ! Neumann boundary for SRG flow
    ms => gen%jacobi_ch_ket
    n_zero = 0
    do ket = 1, ms%GetNumberAStates()
      if( ms%GetEAS(ket) < ms%GetNmax()-Nmax_srg_edge ) cycle
      n_zero = n_zero + 1
    end do
    allocate(rhs_zero_term(n_zero))
    n_zero = 0
    do ket = 1, ms%GetNumberAStates()
      if( ms%GetEAS(ket) < ms%GetNmax()-Nmax_srg_edge ) cycle
      n_zero = n_zero + 1
      rhs_zero_term(n_zero) = ket
    end do

    first_segment = .true.
    if (present(alpha_start)) first_segment = alpha_start == 0.d0
    call sol%init(h, 'Hflow')
    !call sol%init(h, 'Hflow', atol=1.d-6, rtol=1.d-7)
    if(n_zero==0) call sol%SRGFlow(h, gen%DMat, alpha, alpha_start=alpha_start, h_reference=h_reference, spectra=spectra)
    if(n_zero> 0) call sol%SRGFlow(h, gen%DMat, alpha, rhs_zero_term, alpha_start, h_reference, spectra)
    h = sol%h
    U = sol%U
    if(present(alpha_start)) alpha_start = alpha
    call sol%fin()
    ! The two eigensystems used to construct U also supply the diagnostics.
    ndim = min(5,size(h%m,1))
    if (first_segment) then
      write(*,"(a, i4, a, 5f12.6)") "myrank=", myrank, ", Eigen values of original 3-body H:    ", &
          & spectra(1:ndim,1)
    end if
    write(*,"(a, i4, a, 5f12.6)") "myrank=", myrank, ", Eigen values of 3-body H (after SRG): ", &
        & spectra(1:ndim,2)
  end subroutine three_body_srg_evolution

  subroutine set_genuine_three_body_interaction(this, params,verbose)
    use Profiler, only: timer
    use NuHamilInput, only: InputParameters
    class(NNNForceIsospin), intent(inout) :: this
    type(InputParameters), intent(in) :: params
    logical, intent(in), optional :: verbose
    real(8) :: ti
    ti = omp_get_wtime()
    select case(params%NNNInt%val)
    case('ChEFT_N2LO')
      call set_nnn_interaction_chEFT_n2lo(this, params, verbose)
    case('ChEFT_N3LO')
      call set_nnn_interaction_chEFT_n3lo(this, params, verbose)
    case default
      write(*,'(a)') 'Input parameter error:'
      write(*,'(2a)') 'NNNint = ', trim(params%NNNInt%val)
    end select
    call timer%Add(sy%str('SetGenuineThreeBodyForce'),omp_get_wtime()-ti)
  end subroutine set_genuine_three_body_interaction

  subroutine set_nnn_interaction_chEFT_n2lo(this, params, verbose)
    use NuHamilInput, only: InputParameters
    class(NNNForceIsospin), intent(inout) :: this
    type(InputParameters), intent(in) :: params
    logical, intent(in), optional :: verbose
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(DMat) :: work
    real(8) :: LECs(5)
    integer :: north, nphys

    LECs = [params%c1, params%c3, params%c4, params%cd, params%ce]
    jac => this%jacobi_ch_ket
    north = jac%GetNumberAStates()
    nphys = jac%GetNumberNAStates()
    if(north < 1 .or. nphys < 1) return
    call work%zeros(nphys,nphys)
    ! CFP already available by shell
    call set_nnn_int_chEFT_n2lo_isospin(work, jac, LECs, params%Regulator, &
        & params%RegulatorPower, params%Lambda_3nf_local, params%Lambda_3nf_nonlocal, &
        & params%Ngrid_3nf, params%J12max, params%save_3nf_before_lec, &
        & params%j3max_initial_3nf, params%path_to_tmp_dir, params%path_to_Hebeler_files, &
        & params%Hebeler_fn_head, params%Hebeler_fn_tails)
    call project_by_shell(this, jac, work)
    call work%fin()

    select case(params%Regulator%val)
    case("LNL","lnl",'local-non-local',"Local-Non-Local")
      call multiply_non_local_regulator_hospace(this%DMat, this%jacobi_ch_ket, params, verbose)
    case default
    end select
  end subroutine set_nnn_interaction_chEFT_n2lo

  subroutine project_by_shell(this, jac, work)
    class(NNNForceIsospin), intent(inout) :: this
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    type(DMat), intent(in) :: work
    integer :: north, nphys

    north = jac%GetNumberAStates()
    nphys = jac%GetNumberNAStates()
    ! The stored CFP blocks have AS rows and NAS columns. Compute
    ! (C^T V) C without constructing the full block-diagonal matrix.
    block
      integer :: shell, ket, ne, na, nb, nk, mk
      integer, allocatable :: nas_start(:), as_start(:)
      real(8), allocatable :: tmp(:,:)
      ne = jac%GetNmax()
      allocate(nas_start(0:ne+1), as_start(0:ne+1))
      nas_start(0) = 1
      as_start(0) = 1
      do shell = 0, ne
        nas_start(shell+1) = nas_start(shell) + jac%cfp(shell)%GetNumberNAStates()
        as_start(shell+1) = as_start(shell) + jac%cfp(shell)%GetNumberAStates()
      end do
      if (nas_start(ne+1) /= nphys+1 .or. as_start(ne+1) /= north+1) error stop 'CFP dimensions'

      ! Each task writes a disjoint set of AS rows.
      !$omp parallel do schedule(dynamic) private(ket,na,nb,nk,mk,tmp)
      do shell = ne, 0, -1
        na = nas_start(shell+1) - nas_start(shell)
        nb = as_start(shell+1) - as_start(shell)
        if (nb == 0) cycle
        allocate(tmp(nb,nphys))
        call dgemm('N','N',nb,nphys,na,1.d0,jac%cfp(shell)%m,nb, &
            & work%m(nas_start(shell),1),nphys,0.d0,tmp,nb)
        do ket = 0, ne
          nk = nas_start(ket+1) - nas_start(ket)
          mk = as_start(ket+1) - as_start(ket)
          if (mk == 0) cycle
          call dgemm('N','T',nb,mk,nk,1.d0,tmp(1,nas_start(ket)),nb,jac%cfp(ket)%m,mk, &
              & 0.d0,this%m(as_start(shell),as_start(ket)),north)
        end do
        deallocate(tmp)
      end do
      !$omp end parallel do
    end block
  end subroutine project_by_shell

  subroutine set_nnn_interaction_chEFT_n3lo(this, params, verbose)
    use NuHamilInput, only: InputParameters
    class(NNNForceIsospin), intent(inout) :: this
    type(InputParameters), intent(in) :: params
    logical, intent(in), optional :: verbose
    type(ThreeBodyJacIsoChan), pointer :: jac
    type(DMat) :: work
    real(8) :: LECs(8)
    integer :: north, nphys

    LECs = [params%c1, params%c3, params%c4, params%cd, params%ce, 0.d0, 0.d0, 0.d0]
    jac => this%jacobi_ch_ket
    north = jac%GetNumberAStates()
    nphys = jac%GetNumberNAStates()
    if(north < 1 .or. nphys < 1) return
    call work%zeros(nphys,nphys)
    call set_nnn_int_chEFT_n3lo_isospin(work, jac, LECs, params%Regulator, &
        & params%RegulatorPower, params%Lambda_3nf_local, params%Lambda_3nf_nonlocal, &
        & params%Ngrid_3nf, params%J12max, params%save_3nf_before_lec, &
        & params%j3max_initial_3nf, params%path_to_tmp_dir, params%path_to_Hebeler_files)
    call project_by_shell(this, jac, work)
    call work%fin()
  end subroutine set_nnn_interaction_chEFT_n3lo

  subroutine multiply_non_local_regulator_hospace(this, jac, params, verbose)
    use MyLibrary, only: gauss_legendre,hc
    use NuHamilInput, only: InputParameters
    type(DMat), intent(inout) :: this
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    type(InputParameters), intent(in) :: params
    logical, intent(in), optional :: verbose
    type(DMat) :: cfp, work
    real(8), allocatable :: Radial(:,:,:), p(:), pw(:)
    real(8) :: time
    integer :: north, nphys
    real(8) :: pmin = 0.d0, pmax
    integer :: NMesh = 500
    integer :: wunit=20
    type(str) :: fn
    type(sys) :: s
    real(8),allocatable:: kernel(:,:),pairs(:,:),folded(:,:)
    integer,allocatable:: ids(:,:,:)
    integer ii,jj,nn,ll,mm,idx,maxn
    north = jac%GetNumberAStates()
    nphys = jac%GetNumberNAStates()
    if(north < 1 .or. nphys < 1) return
    call work%zeros(nphys,nphys)
    cfp = jac%GetCFPMat()
    time = omp_get_wtime()
    pmax = 25.d0 * 6.d0 / sqrt(jac%GetFrequency()) ! estimated such that x^2 = p^2 * m * w / h ~ 25^2
    allocate(p(NMesh), pw(NMesh))
    call gauss_legendre(pmin,pmax,p,pw,Nmesh)
    call store_radial_wf()
    ! Tabulate each unordered radial pair once. The double integral
    ! becomes a dot product against the regulator applied to one pair.
    maxn=jac%GetNmax()
    allocate(kernel(NMesh,NMesh),ids(0:maxn/2,0:maxn/2,0:maxn))
    ids=0
    idx=0
    do ll=0,maxn
      do nn=0,(maxn-ll)/2
        do mm=0,nn
          idx=idx+1
          ids(nn,mm,ll)=idx
          ids(mm,nn,ll)=idx
        end do
      end do
    end do
    allocate(pairs(NMesh,idx),folded(NMesh,idx))
    do ll=0,maxn
      do nn=0,(maxn-ll)/2
        do mm=0,nn
          pairs(:,ids(nn,mm,ll))=pw*Radial(:,nn,ll)*Radial(:,mm,ll)
        end do
      end do
    end do
    do ii=1,NMesh
      do jj=1,NMesh
        kernel(jj,ii)=exp(-(0.5d0*(p(ii)**2+p(jj)**2)*hc**2/params%lambda_3nf_nonlocal**2)**params%RegulatorPower)
      end do
    end do
    call dgemm('N','N',NMesh,idx,NMesh,1d0,kernel,NMesh,pairs,NMesh,0d0,folded,NMesh)
    work = non_local_regulator_ho_mat()
    deallocate(ids,kernel,pairs,folded)
    call release_radial_wf()
    deallocate(p, pw)

    work = cfp%T() * work * cfp
    if(present(verbose)) then
      fn = s%str("NNN_Local_") + params%averaged_file_for_test + s%str(".bin")
      open(wunit, file=fn%val, form="unformatted", access="stream")
      write(wunit) this%m(:,:)
      close(wunit)
      fn = s%str("NonLocal_Reg_") + params%averaged_file_for_test + s%str(".bin")
      open(wunit, file=fn%val, form="unformatted", access="stream")
      write(wunit) work%m(:,:)
      close(wunit)
    end if
    this = work%T() * this * work
#ifndef MPI
    write(*,"(a,f12.6,a)") "# Multiply NonLocal regulator: ", omp_get_wtime()-time, " sec"
#endif
    call work%fin()
    call cfp%fin()
  contains
    function non_local_regulator_ho_mat() result(mat)
      type(DMat) :: mat
      integer :: ibra, iket
      type(NonAntisymmetrizedIsoQNs3), pointer :: bra, ket

      call mat%zeros(jac%GetNumberNAStates(), jac%GetNumberNAStates())
      !$omp parallel
      !$omp do private(ibra, bra, iket, ket) schedule(dynamic)
      do ibra = 1, jac%GetNumberNAStates()
        bra => jac%GetNAS(ibra)
        do iket = 1, ibra
          ket => jac%GetNAS(iket)
          if(bra%GetL12() /= ket%GetL12()) cycle
          if(bra%GetS12() /= ket%GetS12()) cycle
          if(bra%GetJ12() /= ket%GetJ12()) cycle
          if(bra%GetT12() /= ket%GetT12()) cycle
          if(bra%GetL3( ) /= ket%GetL3( )) cycle
          if(bra%GetJ3( ) /= ket%GetJ3( )) cycle
          mat%m(ibra,iket) = non_local_regulator(&
              &bra%GetN12(),ket%GetN12(),ket%GetL12(),bra%GetN3(),ket%GetN3(),ket%GetL3())
          mat%m(iket,ibra) = mat%m(ibra,iket)
          !write(*,"(6i4,es18.8)") n12, n45, n3, n6, l12, l3, FF(bra,ket)
        end do
      end do
      !$omp end do
      !$omp end parallel
    end function non_local_regulator_ho_mat

    function non_local_regulator(n12, n45, LL, n3, n6, l) result(f)
      ! < n12 LL n3 l | F | n45 LL n6 l >, F is non-local regulator.
      use MyLibrary, only: hc
      integer, intent(in) :: n12, n45, LL, n3, n6, l
      real(8) :: f
      integer :: i, k

      i=ids(n12,n45,LL)
      k=ids(n3,n6,l)
      if(min(i,k)==0)error stop 'Invalid 3NF radial pair'
      f=dot_product(folded(:,i),pairs(:,k))
    end function non_local_regulator

    subroutine store_radial_wf()
      use MyLibrary, only: m_proton, m_neutron, hc, ho_radial_wf_norm
      integer :: N, L, i
      real(8) :: a

      allocate(Radial(size(p), 0:jac%GetNmax()/2, 0:jac%GetNmax()))
      a = 0.5d0 * (m_proton + m_neutron) * hc**2 / (m_proton * m_neutron * jac%GetFrequency())
      do N = 0, jac%GetNmax()/2
        do L = 0, jac%GetNmax()
          do i = 1, size(p)
            Radial(i,N,L) = ho_radial_wf_norm(N,L,a,p(i)) * (-1.d0)**N ! momentum space phase
          end do
        end do
      end do
    end subroutine store_radial_wf

    subroutine release_radial_wf()
      deallocate(Radial)
    end subroutine release_radial_wf
  end subroutine multiply_non_local_regulator_hospace

  subroutine set_nnn_int_chEFT_n2lo_isospin(v3n, jac, &
        & LECs, Regulator, RegulatorPower, Lambda_local, Lambda_nonlocal, Ngrid, J12max, &
        & save_3nf_before_lec, J3max_initial_3nf, path_to_dir, path_to_hdf5_files, &
        & hdf5_fn_head, hdf5_fn_tails)
    type(DMat), intent(inout) :: v3n
    type(ThreeBodyJacIsoChan), pointer, intent(in) :: jac
    real(8), intent(in) :: LECs(5), Lambda_local, Lambda_nonlocal
    integer, intent(in) :: Ngrid, J12max, RegulatorPower, J3max_initial_3nf
    type(str), intent(in) :: Regulator, path_to_dir, path_to_hdf5_files, hdf5_fn_head, hdf5_fn_tails(:)
    logical, intent(in) :: save_3nf_before_lec
    type(sys) :: s
    type(str) :: fn
    integer :: iunit = 100

    select case(Regulator%val)
    case('Local', 'local','localnonlocal',"LNL","lnl",'local-non-local',"Local-Non-Local")
      fn = get_file_name_ho_partial_wave_n2lo_isospin(jac, jac%GetNmax(), s%str("Local"), RegulatorPower, &
          & Lambda_local, Lambda_nonlocal, path_to_dir)
    case('NonLocal', 'nonlocal', 'Nonlocal', 'SemiLocal', 'semilocal', 'Semilocal')
      fn = get_file_name_ho_partial_wave_n2lo_isospin(jac, jac%GetNmax(), s%str("NonLocal"), RegulatorPower, &
          & Lambda_local, Lambda_nonlocal, path_to_dir)
    case default
      write(*,'(2a)') 'In set_nnn_int_chEFT_n2lo, regulator: ', trim(Regulator%val)
      stop
    end select
    if(s%isfile(fn)) then
      open(iunit, file = fn%val, form='unformatted', access='stream',status='old')
      call read_ho_partial_wave_n2lo(v3n, jac%GetJ(), jac%GetParity(), jac%GetT(), &
          & jac%GetNumberNAStates(), jac%GetNmax(), iunit, LECs)
      close(iunit)
      return
    end if

    select case(Regulator%val)
    case('Local', 'local','localnonlocal',"LNL","lnl",'local-non-local',"Local-Non-Local")
      call set_nnn_int_chEFT_n2lo_isospin_local(v3n, jac, &
          & LECs, Lambda_local, RegulatorPower, save_3nf_before_lec, J3max_initial_3nf,path_to_dir)
    case('NonLocal', 'nonlocal', 'Nonlocal', 'SemiLocal', 'semilocal', 'Semilocal')
      !call set_nnn_int_chEFT_n2lo_isospin_nonlocal(v3n, jac, &
      !    & LECs, Ngrid, J12max, Regulator, RegulatorPower, Lambda_nonlocal)
      call set_nnn_int_ChEFT_n2lo_nonlocal_from_hdf5(v3n, jac, &
        & LECs, Regulator, RegulatorPower, J12max, Lambda_nonlocal, Ngrid, save_3nf_before_lec, J3max_initial_3nf, &
        & path_to_dir, path_to_hdf5_files, hdf5_fn_head, hdf5_fn_tails)
    case default
      write(*,'(2a)') 'In set_nnn_int_chEFT_n2lo, regulator: ', trim(Regulator%val)
    end select
  end subroutine set_nnn_int_chEFT_n2lo_isospin

  subroutine set_nnn_int_chEFT_n3lo_isospin(v3n, jac, &
        & LECs, Regulator, RegulatorPower, Lambda_local, Lambda_nonlocal, Ngrid, J12max, &
        & save_3nf_before_lec, J3max_initial_3nf, path_to_dir, path_to_hdf5_files)
    type(DMat), intent(inout) :: v3n
    type(ThreeBodyJacIsoChan), pointer, intent(in) :: jac
    real(8), intent(in) :: LECs(:), Lambda_local, Lambda_nonlocal
    integer, intent(in) :: Ngrid, J12max, RegulatorPower, J3max_initial_3nf
    type(str), intent(in) :: Regulator, path_to_dir, path_to_hdf5_files
    logical, intent(in) :: save_3nf_before_lec
    type(sys) :: s
    type(str) :: fn
    integer :: iunit = 100

    select case(Regulator%val)
    case('Local', 'local','localnonlocal',"LNL","lnl",'local-non-local',"Local-Non-Local")
      fn = get_file_name_ho_partial_wave_n3lo_isospin(jac, jac%GetNmax(), s%str("Local"), RegulatorPower, &
          & Lambda_local, Lambda_nonlocal, path_to_dir)
    case('NonLocal', 'nonlocal', 'Nonlocal', 'SemiLocal', 'semilocal', 'Semilocal')
      fn = get_file_name_ho_partial_wave_n3lo_isospin(jac, jac%GetNmax(), s%str("NonLocal"), RegulatorPower, &
          & Lambda_local, Lambda_nonlocal, path_to_dir)
    case default
      write(*,'(2a)') 'In set_nnn_int_chEFT_n2lo, regulator: ', trim(Regulator%val)
      stop
    end select
    if(s%isfile(fn)) then
      open(iunit, file = fn%val, form='unformatted', access='stream',status='old')
      call read_ho_partial_wave_n3lo(v3n, jac%GetJ(), jac%GetParity(), jac%GetT(), &
          & jac%GetNumberNAStates(), jac%GetNmax(), iunit, LECs)
      close(iunit)
      return
    end if

    select case(Regulator%val)
    case('Local', 'local','localnonlocal',"LNL","lnl",'local-non-local',"Local-Non-Local")
      write(*,'(3a)') "# Chiral EFT N3LO 3N with ", Regulator%val, " regulator is not implemented."
      write(*,*) __LINE__, __FILE__
      stop
    case('NonLocal', 'nonlocal', 'Nonlocal', 'SemiLocal', 'semilocal', 'Semilocal')
      call set_nnn_int_ChEFT_n3lo_nonlocal_from_hdf5(v3n, jac, &
        & LECs, Regulator, RegulatorPower, J12max, Lambda_nonlocal, Ngrid, save_3nf_before_lec, J3max_initial_3nf, &
        & path_to_dir, path_to_hdf5_files)
    case default
      write(*,'(2a)') 'In set_nnn_int_chEFT_n2lo, regulator: ', trim(Regulator%val)
    end select
  end subroutine set_nnn_int_chEFT_n3lo_isospin

  function get_file_name_ho_partial_wave_n2lo_isospin(jac, Nmax, Rtype, &
        & Rpower, lambda_local, lambda_nonlocal, path_to_dir) result(r)
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    integer, intent(in) :: Nmax, Rpower
    type(str), intent(in) :: Rtype, path_to_dir
    real(8), intent(in) :: lambda_local, lambda_nonlocal
    type(str) :: r
    type(str) :: Ps, dir
    type(sys) :: s

    if(jac%GetParity() == 1) Ps = "+"
    if(jac%GetParity() ==-1) Ps = "-"
    dir = path_to_dir + s%str("/ops")
    call s%mkdir(dir%val)
    r = dir + s%str("/N2LO_3NF_HOPW_J") + s%str(jac%GetJ())
    r = r + s%str("P") + Ps + s%str("T") + s%str(jac%GetT())
    r = r + s%str("_Nmax") + s%str(Nmax)
    r = r + s%str("_") + Rtype + s%str(Rpower)
    select case(Rtype%val)
    case("LNL","lnl",'local-non-local',"Local-Non-Local")
      r = r + s%str("_") + s%str(lambda_local) + s%str("_") + s%str(lambda_nonlocal)
    case('Local', 'local')
      r = r + s%str("_") + s%str(lambda_local)
    case('NonLocal', 'nonlocal', 'Nonlocal')
      r = r + s%str("_") + s%str(lambda_nonlocal)
    end select
    r = r + s%str("_hw") + s%str(jac%GetFrequency())
    r = r + s%str(".bin")
  end function get_file_name_ho_partial_wave_n2lo_isospin

  function get_file_name_ho_partial_wave_n3lo_isospin(jac, Nmax, Rtype, &
        & Rpower, lambda_local, lambda_nonlocal, path_to_dir) result(r)
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    integer, intent(in) :: Nmax, Rpower
    type(str), intent(in) :: Rtype, path_to_dir
    real(8), intent(in) :: lambda_local, lambda_nonlocal
    type(str) :: r
    type(str) :: Ps, dir
    type(sys) :: s

    if(jac%GetParity() == 1) Ps = "+"
    if(jac%GetParity() ==-1) Ps = "-"
    dir = path_to_dir + s%str("/ops")
    call s%mkdir(dir%val)
    r = dir + s%str("/N3LO_3NF_HOPW_J") + s%str(jac%GetJ())
    r = r + s%str("P") + Ps + s%str("T") + s%str(jac%GetT())
    r = r + s%str("_Nmax") + s%str(Nmax)
    r = r + s%str("_") + Rtype + s%str(Rpower)
    select case(Rtype%val)
    case("LNL","lnl",'local-non-local',"Local-Non-Local")
      r = r + s%str("_") + s%str(lambda_local) + s%str("_") + s%str(lambda_nonlocal)
    case('Local', 'local')
      r = r + s%str("_") + s%str(lambda_local)
    case('NonLocal', 'nonlocal', 'Nonlocal')
      r = r + s%str("_") + s%str(lambda_nonlocal)
    end select
    r = r + s%str("_hw") + s%str(jac%GetFrequency())
    r = r + s%str(".bin")
  end function get_file_name_ho_partial_wave_n3lo_isospin

  subroutine read_ho_partial_wave_n2lo(v, j, p, t, n, Nmax, iunit, LECs)
    type(DMat), intent(inout) :: v
    integer, intent(in) :: j, p, t, n, Nmax, iunit
    real(8), intent(in) :: LECs(:)
    integer :: j_in, p_in, t_in, Nmax_in
    real(8), allocatable :: vv(:)
    integer :: bra, ket
    integer(8) :: ndim

    v%m(:,:) = 0.d0
    read(iunit) j_in, p_in, t_in, Nmax_in, ndim
    if(j_in /= j .or. p_in /= p .or. t_in /= t .or. &
        & Nmax_in /= Nmax .or. &
        & ndim /= int(n+1,kind(ndim)) * int(n,kind(ndim)) / int(2,kind(ndim) )) then
      write(*,'(a)') 'File reading error in read_ho_partial_wave'
      stop
    end if
    allocate(vv(ndim))
    read(iunit) vv
    call add_v( LECs(1) )
    read(iunit) vv
    call add_v( LECs(2) )
    read(iunit) vv
    call add_v( LECs(3) )
    read(iunit) vv
    call add_v( LECs(4) )
    read(iunit) vv
    call add_v( LECs(5) )
    deallocate(vv)
    do bra = 1, n
      do ket = 1, bra
        v%m(ket,bra) = v%m(bra,ket)
      end do
    end do
  contains
    subroutine add_v(lec)
      real(8), intent(in) :: lec
      integer :: bra, ket
      integer(8) :: nelm
      do bra = 1, n
        do ket = 1, bra
          nelm = int(bra,kind(nelm)) * int(bra-1,kind(nelm)) / int(2,kind(nelm)) +&
              & int(ket,kind(nelm))
          v%m(bra,ket) = v%m(bra,ket) + 3.d0 * lec * vv(nelm)
        end do
      end do
    end subroutine add_v
  end subroutine read_ho_partial_wave_n2lo

  subroutine read_ho_partial_wave_n3lo(v, j, p, t, n, Nmax, iunit, LECs)
    type(DMat), intent(inout) :: v
    integer, intent(in) :: j, p, t, n, Nmax, iunit
    real(8), intent(in) :: LECs(5)
    integer :: j_in, p_in, t_in, Nmax_in
    real(8), allocatable :: vv(:)
    integer :: bra, ket
    integer(8) :: ndim

    v%m(:,:) = 0.d0
    read(iunit) j_in, p_in, t_in, Nmax_in, ndim
    if(j_in /= j .or. p_in /= p .or. t_in /= t .or. &
        & Nmax_in /= Nmax .or. &
        & ndim /= int(n+1,kind(ndim)) * int(n,kind(ndim)) / int(2,kind(ndim) )) then
      write(*,'(a)') 'File reading error in read_ho_partial_wave'
      stop
    end if
    allocate(vv(ndim))
    read(iunit) vv
    call add_v( LECs(1) )
    read(iunit) vv
    call add_v( LECs(2) )
    read(iunit) vv
    call add_v( LECs(3) )
    read(iunit) vv
    call add_v( LECs(4) )
    read(iunit) vv
    call add_v( LECs(5) )
    read(iunit) vv
    call add_v( 1.d0 )
    read(iunit) vv
    call add_v( 1.d0 )
    read(iunit) vv
    call add_v( 1.d0 )
    read(iunit) vv
    call add_v( 1.d0 )
    read(iunit) vv
    call add_v( 0.d0 )
    read(iunit) vv
    call add_v( 0.d0 )
    read(iunit) vv
    call add_v( 1.d0 )
    deallocate(vv)
    do bra = 1, n
      do ket = 1, bra
        v%m(ket,bra) = v%m(bra,ket)
      end do
    end do
  contains
    subroutine add_v(lec)
      real(8), intent(in) :: lec
      integer :: bra, ket
      integer(8) :: nelm
      do bra = 1, n
        do ket = 1, bra
          nelm = int(bra,kind(nelm)) * int(bra-1,kind(nelm)) / int(2,kind(nelm)) +&
              & int(ket,kind(nelm))
          v%m(bra,ket) = v%m(bra,ket) + 3.d0 * lec * vv(nelm)
        end do
      end do
    end subroutine add_v
  end subroutine read_ho_partial_wave_n3lo

  ! limitation: power of local regulator and non-local regulator have to be same
  subroutine set_nnn_int_chEFT_n2lo_isospin_local(this, jac, LECs, lam_local, RegulatorPower, &
      & save_3nf_before_lec, J3max_initial_3nf, path_to_dir)
    use NNNForceLocal, only: NNNIntLocal
    use MyLibrary, only: gauss_legendre
    type(DMat), intent(inout) :: this
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    real(8), intent(in) :: LECs(5), lam_local
    integer, intent(in) :: RegulatorPower, J3max_initial_3nf
    logical, intent(in) :: save_3nf_before_lec
    type(str), intent(in) :: path_to_dir
    integer(8) :: n
    type(NNNIntLocal) :: nnn_force
    real(8), allocatable :: v(:)
    type(str) :: fn
    type(sys) :: s
    !
    if (jac%GetNumberNAStates() < 1) return
    if( jac%GetJ() > J3max_initial_3nf ) return
    fn = get_file_name_ho_partial_wave_n2lo_isospin(jac, jac%GetNmax(), &
        & s%str("Local"), RegulatorPower, lam_local, 0.d0, path_to_dir)

    n = int(jac%GetNumberNAStates(),kind(n)) * int(jac%GetNumberNAStates()+1,kind(n)) / int(2,kind(n))
    allocate(v(n))
    call this%zeros(jac%GetNumberNAStates(), jac%GetNumberNAStates())

    call nnn_force%init(jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), &
        & jac%GetFrequency(), xmin_in=0.d0, xmax_in=15.d0, &
        & lambda_in = lam_local, regulator_power_in = RegulatorPower)

    if(save_3nf_before_lec) open(50, file = fn%val, form = 'unformatted', access = 'stream')
    if(save_3nf_before_lec) write(50) jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), n

    call nnn_force%set("c1")
    call set_inside(this, v, nnn_force, LECs(1))
    if(save_3nf_before_lec) write(50) v
    call nnn_force%release()

    call nnn_force%set("c3")
    call set_inside(this, v, nnn_force, LECs(2))
    if(save_3nf_before_lec) write(50) v
    call nnn_force%release()

    call nnn_force%set("c4")
    call set_inside(this, v, nnn_force, LECs(3))
    if(save_3nf_before_lec) write(50) v
    call nnn_force%release()

    call nnn_force%set("cD")
    call set_inside(this, v, nnn_force, LECs(4))
    if(save_3nf_before_lec) write(50) v
    call nnn_force%release()

    call nnn_force%set("cE")
    call set_inside(this, v, nnn_force, LECs(5))
    if(save_3nf_before_lec) write(50) v
    call nnn_force%release()
    call nnn_force%fin()

    if(save_3nf_before_lec) close(50)
    deallocate(v)
  contains

    subroutine set_inside(that, vtmp, tmp, lec)
      type(DMat), intent(inout) :: that
      real(8), intent(inout) :: vtmp(:)
      type(NNNIntLocal), intent(in) :: tmp
      real(8), intent(in) :: lec
      integer :: ibra, iket
      type(NonAntisymmetrizedIsoQNs3), pointer :: bra, ket
      integer(8) :: nelm
      real(8) :: v3

      !$omp parallel
      !$omp do private(ibra, bra, iket, ket, nelm, v3) schedule (dynamic)
      do ibra = 1, jac%GetNumberNAStates()
        bra => jac%GetNAS(ibra)
        do iket = 1, ibra
          ket => jac%GetNAS(iket)
          nelm = int(ibra,kind(nelm)) * int(ibra-1,kind(nelm)) / int(2,kind(nelm)) + &
              & int(iket,kind(nelm))
          v3 = tmp%get(bra%GetN12(),bra%GetL12(),bra%GetS12(),bra%GetJ12(),bra%GetT12(),bra%GetN3(),bra%GetL3(),bra%GetJ3(),&
              &        ket%GetN12(),ket%GetL12(),ket%GetS12(),ket%GetJ12(),ket%GetT12(),ket%GetN3(),ket%GetL3(),ket%GetJ3())
          vtmp(nelm) = v3
          that%m(ibra,iket) = this%m(ibra,iket) + 3.d0 * v3 * lec
          that%m(iket,ibra) = this%m(ibra,iket)
        end do
      end do
      !$omp end do
      !$omp end parallel
    end subroutine set_inside
  end subroutine set_nnn_int_chEFT_n2lo_isospin_local

  subroutine set_nnn_int_ChEFT_n2lo_nonlocal_from_hdf5(v, jac, &
      & LECs, Regulator, RegulatorPower, J12max, Lambda, NMesh, save_3nf_before_lec, J3max_file, &
      & path_to_dir, path_to_hdf5_files, fn_head, fn_tails)
    use NNNFFromFile, only: ChEFT3NIntHO, HDF5Term, group_hdf5_terms, accumulate_indexed_ho
    type(DMat), intent(inout) :: v
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    real(8), intent(in) :: LECs(5), Lambda
    integer, intent(in) :: RegulatorPower, J12max
    type(str), intent(in) :: Regulator, path_to_dir, path_to_hdf5_files, fn_head, fn_tails(:)
    logical, intent(in) :: save_3nf_before_lec
    integer, intent(in) :: NMesh, J3max_file
    type(str) :: fnho, fn
    type(sys) :: s
    type(ChEFT3NIntHO) :: vho
    type(HDF5Term), allocatable :: terms(:)
    integer :: n, iop, i, nterms, ig
    integer, allocatable :: q(:,:), group(:), member(:)
    type(NonAntisymmetrizedIsoQNs3), pointer :: state
    real(8), allocatable :: vtmp(:)
    real(8) :: times(3)
    integer :: wunit=50
    integer(8) :: nelm
    logical :: exists

    n = jac%GetNumberNAStates()
    call v%zeros(n, n)
    if(jac%GetJ() > J3max_file .or. n < 1) return

    ! A partial-wave cache contains unweighted terms in the input order.
    ! Only the direct path can combine terms before the linear HO transform.
    if(save_3nf_before_lec) then
      nelm = int(n,kind(nelm)) * int(n+1,kind(nelm)) / int(2,kind(nelm))
      allocate(vtmp(nelm))
      fnho = get_file_name_ho_partial_wave_n2lo_isospin(jac, jac%GetNmax(), Regulator, RegulatorPower, 0.d0, Lambda, path_to_dir)
      open(wunit, file=fnho%val, form="unformatted", access="stream")
      write(wunit) jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), nelm
    else
      allocate(q(8,n))
      do i = 1, n
        state => jac%GetNAS(i)
        q(:,i) = [state%GetN12(),state%GetL12(),state%GetS12(),state%GetJ12(), &
            & state%GetT12(),state%GetN3(),state%GetL3(),state%GetJ3()]
      end do
    end if

    allocate(terms(size(fn_tails)))
    nterms = 0
    do iop = 1, size(fn_tails)
      fn = get_hdf5_file_name(jac, fn_tails(iop), path_to_hdf5_files)
      exists = s%isfile(fn)
      if(.not.exists) then
        write(*,*) "Not found file: ", trim(fn%val)
        if(.not.save_3nf_before_lec) cycle
      end if
      nterms = nterms + 1
      if(exists) terms(nterms)%file = fn%val
      terms(nterms)%weight = get_weight(fn_tails(iop))
    end do

    if(.not.save_3nf_before_lec .and. nterms > 1) then
      allocate(group(nterms))
      call group_hdf5_terms(terms(:nterms), J12max, group)
      do ig = 1, maxval(group)
        member = pack([(i,i=1,nterms)], group == ig)
        call transform_terms(terms(member))
      end do
    else
      call transform_terms(terms(:nterms))
    end if
    if(save_3nf_before_lec) close(wunit)

  contains
    subroutine transform_terms(batch)
      type(HDF5Term), intent(in) :: batch(:)
      integer :: k
      logical :: merged
      character(64) :: label

      if(.not.save_3nf_before_lec .and. size(batch) > 1) then
        times = vho%init(jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), jac%GetFrequency(), &
            & RegulatorPower=RegulatorPower, Lambda=Lambda, J12max=J12max, MeshNum=NMesh, &
            & terms=batch, merged=merged)
        if(merged) then
          write(label,'(a,i0,a)') "combined HDF5 terms (", size(batch), ")"
          call print_times(label)
          call accumulate_indexed_ho(vho, q, 1.d0, v%m)
          call vho%fin()
          return
        end if
      end if

      do k = 1, size(batch)
        if(allocated(batch(k)%file)) then
          times = vho%init(jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), jac%GetFrequency(), &
              & batch(k)%file, RegulatorPower=RegulatorPower, Lambda=Lambda, J12max=J12max, MeshNum=NMesh)
          call print_times(batch(k)%file)
          if(save_3nf_before_lec) then
            call inside(vtmp, batch(k)%weight)
          else
            call accumulate_indexed_ho(vho, q, batch(k)%weight, v%m)
          end if
          call vho%fin()
        else
          vtmp(:) = 0.d0
        end if
        if(save_3nf_before_lec) write(wunit) vtmp
      end do
    end subroutine transform_terms

    function get_weight(fn_tail) result(lec_val)
      type(str), intent(in) :: fn_tail
      real(8) :: lec_val

      lec_val = 1.d0
      if(s%find(fn_tail, s%str('c1'))) lec_val = LECs(1)
      if(s%find(fn_tail, s%str('c3'))) lec_val = LECs(2)
      if(s%find(fn_tail, s%str('c4'))) lec_val = LECs(3)
      if(s%find(fn_tail, s%str('cD'))) lec_val = LECs(4)
      if(s%find(fn_tail, s%str('cE'))) lec_val = LECs(5)
      if(s%find(fn_head, s%str('1PV1P'))) lec_val = lec_val / 9.d0
    end function get_weight

    subroutine print_times(label)
      character(*), intent(in) :: label

      if(myrank == 0) then
        write(*,"(3a,f12.4,a,f12.4,a,f12.4,a)") "# calculating ", trim(label), ", reading file:", &
            & times(1), " sec, interpolation:", times(2), " sec, mom->HO:", times(3), " sec"
      end if
    end subroutine print_times

    subroutine inside(vv, lec_val)
      real(8), intent(out) :: vv(:)
      real(8), intent(in) :: lec_val
      integer :: ibra, iket
      integer(8) :: nelm
      type(NonAntisymmetrizedIsoQNs3), pointer :: bra, ket

      !$omp parallel
      !$omp do private(ibra, bra, iket, ket, nelm) schedule(dynamic)
      do ibra = 1, jac%GetNumberNAStates()
        bra => jac%GetNAS(ibra)
        do iket = 1, ibra
          ket => jac%GetNAS(iket)
          nelm = int(ibra,kind(nelm)) * int(ibra-1,kind(nelm)) / int(2,kind(nelm)) +&
              &  int(iket,kind(nelm))
          vv(nelm) = &
              & vho%get(bra%GetN12(),bra%GetL12(),bra%GetS12(),bra%GetJ12(),bra%GetT12(),bra%GetN3(),bra%GetL3(),bra%GetJ3(),&
              &         ket%GetN12(),ket%GetL12(),ket%GetS12(),ket%GetJ12(),ket%GetT12(),ket%GetN3(),ket%GetL3(),ket%GetJ3())
          v%m(ibra,iket) = v%m(ibra,iket) + 3.d0 * vv(nelm) * lec_val
          v%m(iket,ibra) = v%m(ibra,iket)
        end do
      end do
      !$omp end do
      !$omp end parallel
    end subroutine inside

    function get_hdf5_file_name(jac, kw, path) result(fn)
      type(ThreeBodyJacIsoChan), intent(in) :: jac
      type(str), intent(in) :: kw, path
      type(str) :: fn
      type(sys) :: s
      fn = path + s%str("/T3_") + s%str(jac%GetT()) + s%str("/J3_") + s%str(jac%GetJ()) + &
        & s%str("/PAR_") + s%str(jac%GetParity()) + &
        & s%str("/") + fn_head + s%str("_J3_") + s%str(jac%GetJ()) + s%str("_PAR_") + s%str(jac%GetParity()) + &
        & s%str("_T3_") + s%str(jac%GetT()) + s%str("_") + kw + s%str(".h5")
    end function get_hdf5_file_name

  end subroutine set_nnn_int_ChEFT_n2lo_nonlocal_from_hdf5

  subroutine set_nnn_int_ChEFT_n3lo_nonlocal_from_hdf5(v, jac, &
      & LECs, Regulator, RegulatorPower, J12max, Lambda, NMesh, save_3nf_before_lec, J3max_file, &
      & path_to_dir, path_to_hdf5_files)
    type(DMat), intent(inout) :: v
    type(ThreeBodyJacIsoChan), intent(in) :: jac
    real(8), intent(in) :: LECs(5), Lambda
    integer, intent(in) :: RegulatorPower, J12max
    type(str), intent(in) :: Regulator, path_to_dir, path_to_hdf5_files
    logical, intent(in) :: save_3nf_before_lec
    integer, intent(in) :: NMesh, J3max_file
    type(str) :: fnho
    character(20) :: Ops(12)
    integer :: n, iop
    real(8), allocatable :: vtmp(:)
    integer :: wunit=50
    integer(8) :: nelm
    Ops(1) = 'c1'
    Ops(2) = 'c3'
    Ops(3) = 'c4'
    Ops(4) = 'cD'
    Ops(5) = 'cE'
    Ops(6) = '2pi-1pi'
    Ops(7) = '2pi_const'
    Ops(8) = '2pi'
    Ops(9) = 'relcorr_2pi'
    Ops(10) = 'relcorr_CS'
    Ops(11) = 'relcorr_CT'
    Ops(12) = 'rings'
    n = jac%GetNumberNAStates()
    call v%zeros(n, n)
    if(jac%GetJ() > J3max_file) then
      v%m(:,:) = 0.d0
      return
    end if

    if (n < 1) return
    nelm = int(n,kind(nelm)) * int(n+1,kind(nelm)) / int(2,kind(nelm))
    allocate(vtmp(nelm))

    fnho = get_file_name_ho_partial_wave_n3lo_isospin(jac, jac%GetNmax(), Regulator, RegulatorPower, 0.d0, Lambda, path_to_dir)
    if(save_3nf_before_lec) open(wunit, file=fnho%val, form="unformatted", access="stream")
    if(save_3nf_before_lec) write(wunit) jac%GetJ(), jac%GetParity(), jac%GetT(), jac%GetNmax(), nelm
    do iop = 1, 12
      select case(Ops(iop))
      case("c1")
        call inside(vtmp, "N2LO_c1", LECs(1))
      case("c3")
        call inside(vtmp, "N2LO_c3", LECs(2))
      case("c4")
        call inside(vtmp, "N2LO_c4", LECs(3))
      case("cD")
        call inside(vtmp, "N2LO_cD", LECs(4))
      case("cE")
        call inside(vtmp, "N2LO_cE", LECs(5))
      case("2pi-1pi")
        call inside(vtmp, "N3LO_2pi-1pi", 1.d0)
      case("2pi_const")
        call inside(vtmp, "N3LO_2pi_const", 1.d0)
      case("2pi")
        call inside(vtmp, "N3LO_2pi", 1.d0)
      case("relcorr_2pi")
        call inside(vtmp, "N3LO_relcorr_2pi", 1.d0)
      case("relcorr_CS")
        call inside(vtmp, "N3LO_relcorr_CS", 0.d0)
      case("relcorr_CT")
        call inside(vtmp, "N3LO_relcorr_CT", 0.d0)
      case("rings")
        call inside(vtmp, "N3LO_rings", 1.d0)
      end select
      if(save_3nf_before_lec) write(wunit) vtmp
    end do
    if(save_3nf_before_lec) close(wunit)
    deallocate(vtmp)

  contains
    subroutine inside(vv, kwd, lec_val)
      use NNNFFromFile, only: ChEFT3NIntHO
      real(8), intent(inout) :: vv(:)
      character(*), intent(in) :: kwd
      real(8), intent(in) :: lec_val
      type(str) :: fn
      type(ChEFT3NIntHO) :: vho
      integer :: ibra, iket
      real(8) :: times(3)
      integer(8) :: nelm
      type(sys) :: s
      type(NonAntisymmetrizedIsoQNs3), pointer :: bra, ket

      fn = get_hdf5_file_name(jac, s%str(kwd), path_to_hdf5_files)
      vv(:) = 0.d0
      if(.not. s%isfile(fn)) then
        write(*,*) "Not found file: ", trim(fn%val)
        return
      end if
      times = vho%init(jac%GetJ(), jac%GetParity(), jac%GetT(), &
          & jac%GetNmax(), jac%GetFrequency(), fn%val, &
          &  RegulatorPower=RegulatorPower, Lambda=Lambda, &
          &  J12max=J12max, MeshNum=NMesh)
      if(myrank == 0) then
        write(*,"(3a,f12.4,a,f12.4,a,f12.4,a)") "# calculating ", trim(kwd), " term, reading file:", &
            & times(1), " sec, interpolation:", times(2), " sec, mom->HO:", times(3), " sec"
      end if
      call vho%SetLEC(1.d0)

      !$omp parallel
      !$omp do private(ibra, bra, iket, ket, nelm) schedule(dynamic)
      do ibra = 1, jac%GetNumberNAStates()
        bra => jac%GetNAS(ibra)
        do iket = 1, ibra
          ket => jac%GetNAS(iket)
          nelm = int(ibra,kind(nelm)) * int(ibra-1,kind(nelm)) / int(2,kind(nelm)) +&
              &  int(iket,kind(nelm))
          vv(nelm) = &
              & vho%get(bra%GetN12(),bra%GetL12(),bra%GetS12(),bra%GetJ12(),bra%GetT12(),bra%GetN3(),bra%GetL3(),bra%GetJ3(),&
              &         ket%GetN12(),ket%GetL12(),ket%GetS12(),ket%GetJ12(),ket%GetT12(),ket%GetN3(),ket%GetL3(),ket%GetJ3())
          v%m(ibra,iket) = v%m(ibra,iket) + 3.d0 * vv(nelm) * lec_val
          v%m(iket,ibra) = v%m(ibra,iket)
        end do
      end do
      !$omp end do
      !$omp end parallel
      call vho%fin()
    end subroutine inside

    function get_hdf5_file_name(jac, kwd, path) result(fn)
      type(ThreeBodyJacIsoChan), intent(in) :: jac
      type(str), intent(in) :: kwd, path
      type(str) :: fn
      type(sys) :: s
      fn = path + s%str("/T3_") + s%str(jac%GetT()) + s%str("/J3_") + s%str(jac%GetJ()) + &
        & s%str("/PAR_") + s%str(jac%GetParity()) + &
        & s%str("/3NF_V_J3_") + s%str(jac%GetJ()) + s%str("_PAR_") + s%str(jac%GetParity()) + &
        & s%str("_T3_") + s%str(jac%GetT()) + "_" + kwd + s%str(".h5")
    end function get_hdf5_file_name

  end subroutine set_nnn_int_ChEFT_n3lo_nonlocal_from_hdf5

  function set_srg_generator( modelspace, generator_type ) result(generator)
    use TwoBodyRelativeSpace
    use TwoBodyRelOpsIso
    type(ThreeBodyJacIsoChan), intent(in) :: modelspace
    type(str), intent(in) :: generator_type
    type(TwoBodyRelSpaceIsoHOBasis) :: rel
    type(TwoBodyRelOpIso) :: gen_rel
    type(ThreeBodyJacOpChanIso) :: generator
    call rel%init(modelspace%GetFrequency(), modelspace%GetNmax(), 0)
    call gen_rel%init(rel,rel,generator_type)
    call gen_rel%set()
    call generator%init(modelspace,modelspace,generator_type)
    call generator%set( gen_rel )
    call gen_rel%fin()
    call rel%fin()
    select case( generator_type%val )
    case("kinetic","Kinetic")
    case  default
      generator%DMat = generator%DMat * 2.d0 / 3.d0
    end select
  end function set_srg_generator

end module NNNForceHOIsospin
