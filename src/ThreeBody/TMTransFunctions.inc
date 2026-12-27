#define MACRO_PASTE(A) A
#define MACRO_ADD_SUFX(STR) MACRO_PASTE(STR)PRECISION

subroutine MACRO_ADD_SUFX(trans_to_lab_basis_isospin_)(params)
  type(InputParameters), intent(in) :: params
  integer, allocatable :: jpt(:,:), slranks(:)
  integer :: n, j, p, t, nch, loop
  type(OrbitsIsospin) :: sps
  type(ThreeBodyLabIsoSpace) :: lab
  type(ThreeBodyJacIsoSpace) :: jac
  type(MACRO_ADD_SUFX(TransJac2LabSpaceIsospin)) :: jac2lab
  real(8) :: time_ms
  character(16) :: jacobi_only
  call get_environment_variable('NUHAMIL_JACOBI_ONLY',jacobi_only)
  nch = ((params%jmax3 + 1) / 2) * 4
  allocate(jpt(3,nch), slranks(nch))
  n = 0
  do t = 1, 3, 2
    do j = 1, params%jmax3, 2
      do p = 1, -1, -2
        n = n + 1
        jpt(:,n) = [j,p,t]
      end do
    end do
  end do

  ! Before dynamic dispatch, let the sole NN writer finish the shared
  ! bare HO cache. The dispatcher synchronizes all ranks before work.
  if (nprocs>1 .and. myrank==nprocs-1 .and. params%renorm_space2%val=='ho' &
      .and. params%renorm%val=='srg' .and. .not.params%NN_only) then
    block
      type(TwoBodyRelSpaceSpinIsoHOBasis) :: relspin
      type(NNForceHOIsospin) :: bare, unitary
      type(InputParameters) :: input
      input=params
      input%renorm=sy%str('bare')
      call relspin%init(params%hw,params%N2max,params%J2max_NNint)
      call bare%init(relspin)
      call unitary%init(relspin)
      call bare%SetNNForceHOIsospin(unitary,input)
      call bare%fin()
      call unitary%fin()
      call relspin%fin()
    end block
  end if
  call parent_child_procedure(calc_each_channel, nch, slranks, time_ms)
  if(nprocs>1) call timer%add(sy%str('MPI parent-child, three-body force'), time_ms)

  ! A separate invocation can use a different thread count for lab conversion.
  if (jacobi_only=='1') then
    if(myrank==0) write(*,*) 'Jacobi stage complete',nch
    return
  end if
  if(params%only_hf_monopole) then

    if(params%no2b_channel_begin == -1) call MACRO_ADD_SUFX(trans_to_lab_monopole_)(params)
    if(params%no2b_channel_begin > 0 ) call MACRO_ADD_SUFX(trans_to_lab_monopole_writing_)(params)
    if(params%no2b_channel_begin == -100 ) call MACRO_ADD_SUFX(merge_trans_to_lab_monopole_)(params)
    return

  end if

  ! Scalar NO2B always uses FP32 lab coefficients, MPI payloads and channel
  ! files. The requested precision is applied only by the final writer.
  if(params%only_no2b_elements) then
    do loop = 1, size(params%Operators)

      if(params%no2b_channel_begin == -1) then
        select case( params%Operators(loop)%val )
        case("hamil", "NNN_c1", "NNN_c3", "NNN_c4", "NNN_TPE", &
              & "NNN_cD", "NNN_OPE", "NNN_cE", "NNN_Contact", "NNN_Genuine", &
              & "NNNfrom2N", "NNNfrom2N_central", "NNNfrom2N_spinorbit", "NNNfrom2N_tensor", "NNNfromTkin",&
              & "NNNinduced", "NNNinduced_N3LO_EM500_OPE", "NNNinduced_N3LO_EM500_TPE", "NNNinduced_N3LO_EM500_Contacts")
          call trans_to_lab_no2b_Single(params, params%Operators(loop))
        case default
          call MACRO_ADD_SUFX(trans_to_lab_no2b_tensor_)(params, params%Operators(loop))
        end select
      end if
      if(params%no2b_channel_begin > 0 ) call trans_to_lab_no2b_writing_Single(params, params%Operators(loop))
      if(params%no2b_channel_begin == -100 ) call merge_trans_to_lab_no2b_Single(params, params%Operators(loop))

    end do
    return
  end if

  do loop = 1, size(params%Operators)

    call trans_to_lab_op(params%Operators(loop))

  end do

  call jac2lab%fin()
  call jac%fin()
  call lab%fin()
  call sps%fin()

contains
  subroutine calc_each_channel(ich)
    use NNNForceHOIsospin
    use ThreeBodyJacChanIso, only: read_cache_shape
    integer, intent(in) :: ich
    type(ThreeBodyJacIsoChan) :: jac
    type(sys) :: s
    type(str) :: f
    integer :: wunit = 21, runit = 22, Nmax

    Nmax = GetRampNmax(jpt(1,ich), params%ramp)
    f = jac%GetFileName(jpt(1,ich),jpt(2,ich),jpt(3,ich),Nmax,params%path_to_tmp_dir)


    write(*,'(a, i4, a, i2, a, i2, a, i2, a, i2)') &
        &  'myrank=', myrank, ',  :Calculating for J = ', &
        &   jpt(1,ich), '/2,   P = ', jpt(2,ich), ',   T = ', jpt(3,ich), &
        &   '/2, Nmax = ', Nmax

    if(.not. s%isfile(f)) then
      call jac%init(params%hw,jpt(1,ich),jpt(2,ich),jpt(3,ich),Nmax,params%path_to_tmp_dir)
      ! -- write to file
      open(wunit,file=f%val,status='replace',form='unformatted',access='stream')
      call jac%writef(wunit)
      close(wunit)
      call jac%fin()
    end if

    ! Check the bare interaction without loading the full CFP matrices.
    if(params%renorm%val == 'bare' .and. params%only_no2b_elements .and. .not.params%hw_conversion) then
      block
        type(ThreeBodyJacIsoChan) :: desc
        call read_cache_shape(desc, f, jpt(1,ich), jpt(2,ich), jpt(3,ich), Nmax)
        if(desc%GetNumberAStates() < 1) return
        if(nnn_force_cached(desc, params)) return
      end block
    end if

    ! -- read from file
    open(runit,file=f%val,status='old',form='unformatted',access='stream')
    call jac%readf(params%hw,runit,Nmax)
    close(runit)

    call cache_nnn_force(jac, params)
    call jac%fin()
  end subroutine calc_each_channel

  subroutine trans_to_lab_op(oprtr)
    type(str), intent(in) :: oprtr
    type(MACRO_ADD_SUFX(ThreeBodyLabOpIso)) :: oplab
    type(ThreeBodyJacOpIso) :: opjac, optmp
    type(sys) :: s
    type(str) :: filename

    if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
    if(.not. lab%is_Constructed) call lab%init(sps, params%e2max, params%e3max, params%hw_target)

    call oplab%init(lab, oprtr)

    filename = oplab%GetFile(params%file_name_3n, params%NNInt, params%NNNInt, params%renorm, &
        & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
        & params%cd, params%ce, &
        & params%genuine_3bf, params%Regulator, params%RegulatorPower)

    if(s%isfile(filename)) then
      call oplab%fin()
      call lab%fin()
      call sps%fin()
      if(myrank==0) write(*,'(2a)') trim(filename%val), ' already exists.'
      return
    end if

    if(.not. jac%is_Constructed) call jac%init(params%hw,params%jmax3,params%e3max,params%ramp,params%N3max,params%path_to_tmp_dir)
    if(.not. jac2lab%is_Constructed) call jac2lab%init(jac, lab, params%e3max, params%jmax3, params%nblock, &
        & scalar_only=size(params%Operators)==1 .and. .not.oplab%reduced_me())

    call opjac%init(jac, oprtr)
    select case(oprtr%val)
    case("NNNfrom2N", "NNNfrom2N_central", "NNNfrom2N_spinorbit", "NNNfrom2N_tensor", "NNNfromTkin","NNNinduced",&
          & "NNNinduced_N3LO_EM500_OPE", "NNNinduced_N3LO_EM500_TPE", "NNNinduced_N3LO_EM500_Contacts")
      if(s%isfile(opjac%GetFileName(params))) then
        call opjac%set(params)
      else
        call set_induced_nnn(opjac, params)
        call opjac%writef(params)
        if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
      end if
    case("NNN_c1", "NNN_c3", "NNN_c4", "NNN_TPE", "NNN_cD", "NNN_OPE", "NNN_cE", "NNN_Contact", "NNN_Genuine")
      if(s%isfile(opjac%GetFileName(params))) then
        call opjac%set(params)
      else
        call set_nnn_component(opjac, params)
        call opjac%writef(params)
        if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
      end if
    case default
      if(s%isfile(opjac%GetFileName(params))) then
        call opjac%set(params)
      else
        call opjac%set(params)
        if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
      end if
    end select

    if(params%spin_tensor_decomposition /= -1) then
      select case(params%spin_tensor_decomposition)
      case(0, 1, 2, 3)
        optmp = opjac%SpinTensorDecomposition(params%spin_tensor_decomposition)
        opjac = optmp
      case(4) ! C + LS
        optmp = opjac%SpinTensorDecomposition(0) + opjac%SpinTensorDecomposition(1)
        opjac = optmp
      case(5) ! C + T
        optmp = opjac%SpinTensorDecomposition(0) + opjac%SpinTensorDecomposition(2)
        opjac = optmp
      case(6) ! C + k3
        optmp = opjac%SpinTensorDecomposition(0) + opjac%SpinTensorDecomposition(3)
        opjac = optmp
      case(7) ! C + LS + T
        optmp = opjac%SpinTensorDecomposition(0) + opjac%SpinTensorDecomposition(1) + opjac%SpinTensorDecomposition(2)
        opjac = optmp
      case(-100) ! C + LS + T + (k=3)
        optmp = opjac%SpinTensorDecomposition(0) + opjac%SpinTensorDecomposition(1) + &
            & opjac%SpinTensorDecomposition(2) + opjac%SpinTensorDecomposition(3)
        opjac = optmp
      case default
        write(*,*) 'Unknown value of spin_tensor_decomposition', __LINE__, __FILE__
      end select
    end if

    call oplab%TMtrans(jac2lab,opjac)
    if(myrank == 0) then
      if(params%averaged_file_for_test%val == "none") call oplab%writef(filename)
      if(params%averaged_file_for_test%val /= "none") call oplab%writef(filename, params%averaged_file_for_test)
    end if

    call opjac%fin()
    call oplab%fin()
  end subroutine trans_to_lab_op
end subroutine MACRO_ADD_SUFX(trans_to_lab_basis_isospin_)

subroutine MACRO_ADD_SUFX(trans_to_lab_monopole_)(params)
  type(InputParameters), intent(in) :: params
  type(OrbitsIsospin) :: sps
  type(MonThreeBodyLabIsoSpace) :: spmon
  type(ThreeBodyJacOpIso) :: opjac
  type(ThreeBodyJacIsoSpace) :: jac
  type(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)) :: jac2lab
  type(MACRO_ADD_SUFX(ThreeBodyMonopoleIso)) :: opmon
  real(8) :: time_ms
  type(sys) :: s
  type(str) :: filename
#ifdef MPI
  integer(8) :: n1d
  integer :: tag_channel=15
  integer :: tag_me_temp=16
#endif

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call spmon%init(sps, params%e2max, params%e3max)
  call opmon%init(spmon)

  filename = opmon%GetFileName(params%file_name_3n, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    call opmon%fin()
    call spmon%fin()
    call sps%fin()
    if(myrank==0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  if(.not. jac%is_Constructed) &
      & call jac%init(params%hw, params%jmax3, params%e3max, params%ramp, params%N3max, params%path_to_tmp_dir)
  call opjac%init(jac, s%str('NNNint'))
  if(s%isfile(opjac%GetFileName(params))) then
    call opjac%set(params)
  else
    call opjac%set(params)
    if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
  end if
  call jac2lab%store_couplings(jac,params%e3max)
#ifndef MPI
  write(*,*)
  write(*,'("############################################################")')
  write(*,'(4x, "doing transformaion to sp basis ...")')
  write(*,'(a,i4)') "    Number of threads for tcoef reordering: ", params%n_threads_tcoef
  write(*,'("############################################################")')
  write(*,*)
#endif

  call parent_child_procedure_data_transfer(trans_to_lab_monopole_channel, receive_data, spmon%GetNumberChannels(), time_ms)
  if(nprocs>1) call timer%add(sy%str('MPI parent-child, TMtrans'), time_ms)

  call jac2lab%release_couplings()
  if(myrank == 0) call opmon%writef(filename)

  call opjac%fin()
contains
  subroutine trans_to_lab_monopole_channel(loop)
    integer, intent(in) :: loop
    type(MonThreeBodyLabIsoChan), pointer :: channel
    integer :: T, j1, p1, j2, p2, j3, p3, ch
#ifdef MPI
    integer :: n_states
#endif
#if defined(half_precision) && defined(MPI)
    integer(2), allocatable :: v(:)
#endif

    ch = spmon%GetSortedChannelIndex(loop)
    channel => spmon%GetChannel(ch)
    T = channel%GetT()
    J1 = channel%GetJ1()
    P1 = channel%GetP1()
    J2 = channel%GetJ2()
    P2 = channel%GetP2()
    J3 = channel%GetJ3()
    P3 = channel%GetP3()
    call jac2lab%init(channel, jac, params%e3max, params%n_threads_tcoef)

    write(*,"(a,i4)",advance='no') "myrank=", myrank
    write(*,"(a,i3)",advance='no') ", T=", T
    write(*,"(a,i3)",advance='no') "/2, J1=", J1
    write(*,"(a,i3)",advance='no') "/2, P1=", P1
    write(*,"(a,i3)",advance='no') ", J2=", J2
    write(*,"(a,i3)",advance='no') "/2, P2=", P2
    write(*,"(a,i3)",advance='no') ", J3=", J3
    write(*,"(a,i3)",advance='no') "/2, P3=", P3
    write(*,"(a,f10.4)",advance='no') ", Mem(ME): ", opmon%MatCh(ch)%GetMemory()*1.d3
    write(*,"(a,f10.4)",advance='no') " MB, Mem(Tc): ", jac2lab%GetMemory()
    write(*,"(a,i8,a,i8)") " GB, ", loop, "/", spmon%GetNumberChannels()

    call opmon%MatCh(ch)%trans(jac2lab, opjac)
#ifdef MPI
    if(myrank /= 0) then
      n_states = channel%GetNumberStates()
      n1d = int(n_states,8) * (n_states+1_8) / 2_8
      call mpi_send(ch,1,mpi_integer,0,tag_channel,mpi_comm_world,ierr)
#if defined(half_precision)
      allocate(v(n1d))
      v(:) = opmon%MatCh(ch)%v(:)%i16
      call send_i2(v, n1d, 0, tag_me_temp)
      deallocate(v)
#elif defined(single_precision)
      call send_r4(opmon%MatCh(ch)%v, n1d, 0, tag_me_temp)
#elif defined(double_precision)
      call send_r8(opmon%MatCh(ch)%v, n1d, 0, tag_me_temp)
#endif
    end if
#endif
    call jac2lab%fin()
  end subroutine trans_to_lab_monopole_channel

  subroutine receive_data()
#ifdef MPI
    integer :: ch, n_states
    real(8) :: t1
    integer(8) :: n1d
#if defined(half_precision) && defined(MPI)
    integer(2), allocatable :: v(:)
#endif
    call mpi_recv(ch, 1, mpi_integer, mpi_any_source, tag_channel,mpi_comm_world, istatus, ierr)
    t1 = omp_get_wtime()
    n_states = spmon%Chan(ch)%GetNumberStates()
    n1d = int(n_states,8) * (n_states+1_8) / 2_8
#if defined(half_precision)
    allocate(v(n1d))
    call recv_i2(v, n1d, istatus(mpi_source), tag_me_temp)
    opmon%MatCh(ch)%v(:)%i16 = v(:)
    deallocate(v)
#elif defined(single_precision)
    call recv_r4(opmon%MatCh(ch)%v, n1d, istatus(mpi_source), tag_me_temp)
#elif defined(double_precision)
    call recv_r8(opmon%MatCh(ch)%v, n1d, istatus(mpi_source), tag_me_temp)
#endif
    call timer%add(sy%str("Gathering data to parent node"), omp_get_wtime()-t1)
#endif
  end subroutine receive_data
end subroutine MACRO_ADD_SUFX(trans_to_lab_monopole_)

subroutine MACRO_ADD_SUFX(merge_trans_to_lab_monopole_)(params)
  type(InputParameters), intent(in) :: params
  type(OrbitsIsospin) :: sps
  type(MonThreeBodyLabIsoSpace) :: spmon
  type(MACRO_ADD_SUFX(ThreeBodyMonopoleIso)) :: opmon
  type(sys) :: s
  type(str) :: filename
  integer :: i_ch

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call spmon%init(sps, params%e2max, params%e3max)
  if(myrank == 0) then
    call opmon%init(spmon)
    write(*,"(a,f12.6,a)") "# HF relevant matrix elements: ", opmon%GetMemory(), " GB"
  end if

  filename = opmon%GetFileName(params%file_name_3n, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    if(myrank == 0) call opmon%fin()
    call spmon%fin()
    call sps%fin()
    if(myrank == 0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  do i_ch = 1, spmon%GetNumberChannels()
    call merge_channel(i_ch)
  end do
  if(myrank == 0) call opmon%writef(filename)
contains
  subroutine merge_channel(ich_in)
    integer, intent(in) :: ich_in
    integer :: loop
    type(MonThreeBodyLabIsoChan), pointer :: channel
    integer :: runit=22
    type(sys) :: s
    type(str) :: fn

    loop = spmon%GetSortedChannelIndex(ich_in)
    channel => spmon%GetChannel(loop)

    write(*,"(a,i4)",advance='no') "myrank=", myrank
    write(*,"(a,i3)",advance='no') ", T=", channel%GetT()
    write(*,"(a,i3)",advance='no') "/2, J1=", channel%GetJ1()
    write(*,"(a,i3)",advance='no') "/2, P1=", channel%GetP1()
    write(*,"(a,i3)",advance='no') ", J2=", channel%GetJ2()
    write(*,"(a,i3)",advance='no') "/2, P2=", channel%GetP2()
    write(*,"(a,i3)",advance='no') ", J3=", channel%GetJ3()
    write(*,"(a,i3)",advance='no') "/2, P3=", channel%GetP3()
    write(*,"(a,f10.4)",advance='no') ", Mem(ME): ", opmon%MatCh(loop)%GetMemory()*1.d3
    write(*,"(a,i8,a,i8)") " MB, ", ich_in, "/", spmon%GetNumberChannels()

    fn = get_file_name(ich_in)
    if(.not. s%isfile( fn )) then
      write(*,*) "Error, file doesn't exist: ", fn%val
      stop
    end if
    open(runit, file=fn%val, form="unformatted", access="stream")
    read(runit) opmon%MatCh(loop)%v(:)
    close(runit)
  end subroutine merge_channel

  function get_file_name(ch) result(f)
    integer, intent(in) :: ch
    type(str) :: f
    type(sys) :: s
    f = params%path_to_tmp_dir + s%str("/") + params%no2b_temp_dir + s%str("/monopole_temp_ch") + s%str(ch) + s%str(".bin")
  end function get_file_name
end subroutine MACRO_ADD_SUFX(merge_trans_to_lab_monopole_)

subroutine MACRO_ADD_SUFX(trans_to_lab_monopole_writing_)(params)
  type(InputParameters), intent(in) :: params
  type(OrbitsIsospin) :: sps
  type(ThreeBodyJacOpIso) :: opjac
  type(ThreeBodyJacIsoSpace) :: jac
  type(MonThreeBodyLabIsoSpace) :: spmon
  type(MACRO_ADD_SUFX(ThreeBodyMonopoleIso)) :: opmon
  type(sys) :: s
  type(str) :: filename
  real(8) :: time_ms
  type(MACRO_ADD_SUFX(TransJac2LabChanIsospinMon)) :: jac2lab
  integer :: i_ch

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call spmon%init(sps, params%e2max, params%e3max)
  call opmon%init(spmon)
  if( params%no2b_channel_begin > spmon%GetNumberChannels() ) return

  filename = opmon%GetFileName(params%file_name_3n, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    call spmon%fin()
    call sps%fin()
    if(myrank == 0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  if(.not. jac%is_Constructed) &
      & call jac%init(params%hw, params%jmax3, params%e3max, params%ramp, params%N3max, params%path_to_tmp_dir)
  call opjac%init(jac, s%str('NNNint'))
  if(s%isfile(opjac%GetFileName(params))) then
    call opjac%set(params)
  else
    call opjac%set(params)
    if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
  end if
  call jac2lab%store_couplings(jac,params%e3max)
  if(myrank == 0) then
    write(*,*)
    write(*,'("############################################################")')
    write(*,'(4x, "Doing transformaion to sp basis ...")')
    write(*,'(a,i4)') "    Number of threads for tcoef reordering: ", params%n_threads_tcoef
    write(*,'("############################################################")')
    write(*,*)
  end if

  do i_ch = params%no2b_channel_begin, min( params%no2b_channel_end, spmon%GetNumberChannels() )
    call trans_to_lab_monopole_channel_writing(i_ch)
  end do
  if(nprocs>1) call timer%add(sy%str('MPI parent-child, TMtrans'), time_ms)
  call jac2lab%release_couplings()
  call opjac%fin()
  call spmon%fin()
contains
  subroutine trans_to_lab_monopole_channel_writing(ich_in)
    integer, intent(in) :: ich_in
    integer :: loop
    type(MonThreeBodyLabIsoChan), pointer :: channel
    real(8) :: t1, t2
    integer :: wunit = 25
    type(str) :: fn
    type(sys) :: s

    loop = spmon%GetSortedChannelIndex(ich_in)
    if( s%isfile(get_file_name(ich_in)) ) return
    channel => spmon%GetChannel(loop)
    t1 = omp_get_wtime()
    call jac2lab%init(channel, jac, params%e3max, params%n_threads_tcoef)
    t2 = omp_get_wtime()

    write(*,"(a,i4)",advance='no') "myrank=", myrank
    write(*,"(a,i3)",advance='no') ", T=", channel%GetT()
    write(*,"(a,i3)",advance='no') "/2, J1=", channel%GetJ1()
    write(*,"(a,i3)",advance='no') "/2, P1=", channel%GetP1()
    write(*,"(a,i3)",advance='no') ", J2=", channel%GetJ2()
    write(*,"(a,i3)",advance='no') "/2, P2=", channel%GetP2()
    write(*,"(a,i3)",advance='no') ", J3=", channel%GetJ3()
    write(*,"(a,i3)",advance='no') "/2, P3=", channel%GetP3()
    write(*,"(a,f10.4)",advance='no') ", Mem(ME): ", opmon%MatCh(loop)%GetMemory()*1.d3
    write(*,"(a,f10.4)",advance='no') " MB, Mem(Tc): ", jac2lab%GetMemory()
    write(*,"(a,i8,a,i8)") " GB, ", ich_in, "/", spmon%GetNumberChannels()

    call opmon%MatCh(loop)%trans(jac2lab, opjac)
    fn = get_file_name(ich_in)
    open(wunit, file=fn%val, form="unformatted", access="stream")
    write(wunit) opmon%MatCh(loop)%v(:)
    close(wunit)
    call jac2lab%fin()
  end subroutine trans_to_lab_monopole_channel_writing

  function get_file_name(ch) result(f)
    integer, intent(in) :: ch
    type(str) :: f, dir
    type(sys) :: s
    dir = params%path_to_tmp_dir + s%str("/") + params%no2b_temp_dir
    call s%mkdir(dir%val)
    f = dir + s%str("/monopole_temp_ch") + s%str(ch) + s%str(".bin")
  end function get_file_name
end subroutine MACRO_ADD_SUFX(trans_to_lab_monopole_writing_)

#ifdef single_precision
! All J contributions to a final channel stay on one worker in original
! sorted order. Estimate the workload from the size and multiplicity.
subroutine group_by_final_channel(lab_no2b, spno2b, start_group, member, task_order)
  type(ThreeBodyLabIsoSpaceNO2B), intent(in), target :: lab_no2b
  type(NO2BThreeBodyIsoSpace), intent(in) :: spno2b
  integer, allocatable, intent(out) :: start_group(:), member(:), task_order(:)
  integer :: n, ng, i, m, c, j
  integer, allocatable :: group(:), count_ch(:)
  integer(8), allocatable :: weight(:)
  type(ThreeBodyLabIsoChanNO2B), pointer :: entry
  n = lab_no2b%GetNumberChannels()
  ng = spno2b%GetNumberChannels()
  allocate(group(n), count_ch(ng), weight(ng), start_group(ng+1), member(n), task_order(ng))
  count_ch = 0
  do i = 1, n
    entry => lab_no2b%GetChannel(lab_no2b%GetSortedChannelIndex(i))
    c = spno2b%GetIndex(entry%GetT(), entry%GetJ12(), entry%GetP12(), entry%GetJ3(), entry%GetP3())
    group(i) = c
    count_ch(c) = count_ch(c)+1
  end do
  start_group(1) = 1
  do c = 1, ng
    m = spno2b%Chan(c)%GetNumberStates()
    start_group(c+1) = start_group(c)+count_ch(c)
    weight(c) = int(m,8)*(m+1_8)/2*count_ch(c)
  end do
  count_ch = 0
  do i = 1, n
    c = group(i)
    member(start_group(c)+count_ch(c)) = i
    count_ch(c) = count_ch(c)+1
  end do
  do j = 1, ng
    c = maxloc(weight,dim=1)
    task_order(j) = c
    weight(c) = -1
  end do
end subroutine group_by_final_channel

! A complete group is one FP32 triangle. At range boundaries keep the
! individual sorted channel numbers so any later partition can resume.
subroutine find_no2b_shards(dir, opname, ch, ids, group_file, part, grouped, found)
  type(str), intent(in) :: dir, opname
  integer, intent(in) :: ch, ids(:)
  type(str), intent(out) :: group_file, part(:)
  logical, intent(out) :: grouped, found(:)
  type(sys) :: s
  integer :: i

  group_file = dir + s%str("/no2b_group_") + opname + s%str("_ch") + s%str(ch) + s%str(".bin")
  grouped = s%isfile(group_file)
  do i = 1, size(ids)
    part(i) = dir + s%str("/no2b_part_") + opname + s%str("_ch") + s%str(ids(i)) + s%str(".bin")
    found(i) = s%isfile(part(i))
    if(grouped .and. found(i)) then
      write(*,'(a,i0,2a)') "Duplicate NO2B channel ", ids(i), " in ", dir%val
      error stop "Overlapping NO2B shards"
    end if
  end do
end subroutine find_no2b_shards

! Omitting values checks a checkpoint without rereading its whole triangle.
subroutine no2b_shard_io(params, opname, fn, ch, m, ids, values, writing)
  use iso_c_binding, only: c_char, c_int, c_null_char
  type(InputParameters), intent(in) :: params
  type(str), intent(in) :: opname, fn
  integer, intent(in) :: ch, m, ids(:)
  real(4), optional, intent(inout) :: values(:)
  logical, optional, intent(in) :: writing
  character(64) :: suffix
  character(:), allocatable :: label, stored_label, temp
  integer :: unit, ios, nhead, meta(16), stored_meta(16), stored_ids(size(ids))
  integer(8) :: n, bytes, expected, ticks
  real(8) :: scales(10), stored_scales(10)
  logical :: save_record
  interface
    function publish(old, new) bind(c, name="link") result(rc)
      import c_char, c_int
      character(kind=c_char), intent(in) :: old(*), new(*)
      integer(c_int) :: rc
    end function publish
    function remove_temp(path) bind(c, name="unlink") result(rc)
      import c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: rc
    end function remove_temp
  end interface

  save_record = .false.
  if(present(writing)) save_record = writing
  n = int(m,8)*(m+1_8)/2
  if(present(values)) then
    if(size(values,kind=8) /= n) error stop "Incorrect NO2B triangle size"
  end if
  meta = [ch, m, size(ids), params%emax, params%lmax, params%e2max, &
      & params%e3max, params%N3max, params%jmax3, params%j3max_initial_3nf, params%J12max, &
      & params%RegulatorPower, params%spin_tensor_decomposition, merge(1,0,params%genuine_3bf), &
      & params%Ngrid_3nf, params%N2max]
  scales = [params%hw, params%hw_target, params%lambda, params%c1, params%c3, params%c4, params%cd, &
      & params%ce, params%lambda_3nf_local, params%lambda_3nf_nonlocal]
  label = opname%val//"|"//params%renorm%val//"|"//params%ramp%val//"|"//params%NNInt%val//"|"// &
      & params%NNNInt%val//"|"//params%Regulator%val//"|"//params%srg_generator%val//"|"// &
      & params%fname_jacobi_op_for_trans2lab%val
  inquire(iolength=nhead) meta, scales, label, ids
  expected = nhead + 4_8*n

  if(save_record) then
    if(.not. present(values)) error stop "Invalid NO2B shard write"
    ! Publish only a closed, complete record. A competing writer cannot
    ! overwrite a previously published checkpoint.
    call system_clock(ticks)
    write(suffix,'(".tmp.",i0,".",i0)') myrank, ticks
    temp = fn%val//trim(suffix)
    open(newunit=unit, file=temp, form="unformatted", access="stream", status="new", action="write")
    write(unit) meta, scales, label, ids
    write(unit) values
    close(unit)
    inquire(file=temp, size=bytes)
    if(bytes /= expected) error stop "Incomplete NO2B shard write"
    ios = publish(temp//c_null_char, fn%val//c_null_char)
    if(remove_temp(temp//c_null_char) /= 0) write(*,'(2a)') "Could not remove ", temp
    if(ios /= 0) then
      write(*,'(2a)') "Could not publish NO2B shard: ", fn%val
      error stop "Check for competing writers and hard-link support"
    end if
    return
  end if

  open(newunit=unit, file=fn%val, form="unformatted", access="stream", status="old", action="read")
  inquire(unit=unit, size=bytes)
  if(bytes /= expected) go to 100
  allocate(character(len(label)) :: stored_label)
  read(unit,iostat=ios) stored_meta, stored_scales, stored_label, stored_ids
  if(ios /= 0) go to 100
  if(any(stored_meta /= meta) .or. any(stored_scales /= scales)) go to 100
  if(stored_label /= label .or. any(stored_ids /= ids)) go to 100
  if(present(values)) then
    read(unit,iostat=ios) values
    if(ios /= 0) go to 100
  end if
  close(unit)
  return
100 close(unit)
  write(*,'(2a)') "Incomplete or incompatible NO2B shard: ", fn%val
  error stop "Check NO2B parameters and regenerate the invalid shard"
end subroutine no2b_shard_io

subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_)(params, opname)
  type(InputParameters), intent(in) :: params
  type(str), intent(in) :: opname
  type(OrbitsIsospin) :: sps
  type(NO2BThreeBodyIsoSpace) :: spno2b
  type(ThreeBodyJacOpIso) :: opjac, optmp
  type(ThreeBodyJacIsoSpace) :: jac
  type(ThreeBodyLabIsoSpaceNO2B) :: lab_no2b
  type(MACRO_ADD_SUFX(ThreeBodyNO2BIso)) :: opno2b
  type(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)) :: jac2lab
  type(sys) :: s
  type(str) :: filename
  real(8) :: time_ms
#ifdef MPI
  integer :: tag_channel=15
  integer :: tag_me_temp=16
#ifdef single_precision
  integer, allocatable :: start_group(:), member(:), task_order(:)
  real(4), allocatable :: partial(:)
  logical :: grouped
#endif
#endif

  filename = opno2b%GetFileName(params%file_name_3n, opname, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    if(myrank == 0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  if(.not. jac%is_Constructed) &
      & call jac%init(params%hw, params%jmax3, params%e3max, params%ramp, params%N3max, params%path_to_tmp_dir)
  if(myrank == 0) then
    write(*,"(a,f12.6,a)") "# 3N Jacobi space: ", jac%GetMemory(), " GB"
  end if

  call opjac%init(jac, OpName)

  select case(opname%val)
  case("NNNfrom2N", "NNNfrom2N_central", "NNNfrom2N_spinorbit", "NNNfrom2N_tensor", "NNNfromTkin","NNNinduced",&
          & "NNNinduced_N3LO_EM500_OPE", "NNNinduced_N3LO_EM500_TPE", "NNNinduced_N3LO_EM500_Contacts")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call set_induced_nnn(opjac, params)
      call opjac%writef(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case("NNN_c1", "NNN_c3", "NNN_c4", "NNN_TPE", "NNN_cD", "NNN_OPE", "NNN_cE", "NNN_Contact", "NNN_Genuine")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call set_nnn_component(opjac, params)
      call opjac%writef(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case("hamil")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call opjac%set(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case default
    if(myrank==0) write(*,*) "Not supported", __LINE__, " in ", __FILE__
    return
  end select

  if(params%spin_tensor_decomposition /= -1) then
    optmp = opjac%SpinTensorDecomposition(params%spin_tensor_decomposition)
    opjac = optmp
  end if

  call jac2lab%store_couplings(jac,params%e3max,scalar_only=.true.,vjac=opjac)
  if(myrank == 0) then
    write(*,*)
    write(*,'("############################################################")')
    write(*,'(4x, "Doing transformaion to sp basis ...")')
    write(*,'(a,i4)') "    Number of threads for tcoef reordering: ", params%n_threads_tcoef
    write(*,'("############################################################")')
    write(*,*)
  end if

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call lab_no2b%init(sps, params%e2max, params%e3max)
  call spno2b%init(sps, params%e2max, params%e3max)
  if(myrank == 0) then
    call opno2b%init(spno2b)
    write(*,"(a,f12.6,a)") "# NO2B relevant matrix elements: ", opno2b%GetMemory(), " GB"
  end if

  filename = opno2b%GetFileName(params%file_name_3n, opname, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

#if defined(single_precision) && defined(MPI)
  ! The dispatcher needs one initial job per worker before receiving.
  grouped = nprocs > 1
  if(grouped) then
    call group_by_final_channel(lab_no2b, spno2b, start_group, member, task_order)
    call parent_child_procedure_data_transfer(trans_to_lab_group, receive_data, max(size(task_order),nprocs-1), time_ms)
    deallocate(start_group, member, task_order)
  else
    call parent_child_procedure_data_transfer(trans_to_lab_no2b_channel, receive_data, lab_no2b%GetNumberChannels(), time_ms)
  end if
#else
  call parent_child_procedure_data_transfer(trans_to_lab_no2b_channel, receive_data, lab_no2b%GetNumberChannels(), time_ms)
#endif
  if(nprocs>1) call timer%add(sy%str('MPI parent-child, TMtrans: '), time_ms)
  call jac2lab%release_couplings()
  if(myrank == 0) call opno2b%writef(filename,params%lab_3bme_precision%val)
  call opjac%fin()
  if(myrank == 0) call lab_no2b%fin()
contains
#if defined(single_precision) && defined(MPI)
  subroutine trans_to_lab_group(job)
    integer, intent(in) :: job
    integer :: c, m, j
    ! An idle worker still owes the dispatcher one reply in a small space.
    if(job > size(task_order)) then
      call mpi_send(0,1,mpi_integer,0,tag_channel,mpi_comm_world,ierr)
      return
    end if
    c = task_order(job)
    m = spno2b%Chan(c)%GetNumberStates()
    allocate(partial(int(m,8)*(m+1_8)/2))
    partial = 0.0
    do j = start_group(c), start_group(c+1)-1
      call trans_to_lab_no2b_channel(member(j))
    end do
    call mpi_send(c,1,mpi_integer,0,tag_channel,mpi_comm_world,ierr)
    call send_r4(partial, size(partial,kind=8), 0, tag_me_temp)
    deallocate(partial)
  end subroutine trans_to_lab_group

#endif
  subroutine trans_to_lab_no2b_channel(ich_in)
    integer, intent(in) :: ich_in
    integer :: loop
    type(MACRO_ADD_SUFX(ThreeBodyLabOpIsoChan)) :: oplab_ch
    type(MACRO_ADD_SUFX(ThreeBodyNO2BChIso)) :: oplab_ch_no2b
    type(ThreeBodyLabIsoChanNO2B), pointer :: ch_original
    type(NO2BThreeBodyIsoChan), pointer :: ch_averaged
    integer :: J, P, T, J12, P12, J3, P3, ch
    real(8) :: t1, t2, t3, t4
#ifdef MPI
    integer :: n_states
#ifdef half_precision
    integer(2), allocatable :: tmp(:)
#endif /* half_precision */
    integer(8) :: n1d
#endif /* MPI */

    loop = lab_no2b%GetSortedChannelIndex(ich_in)
    ch_original => lab_no2b%GetChannel(loop)
    J = ch_original%GetJ()
    P = ch_original%GetParity()
    T = ch_original%GetT()
    J12 = ch_original%GetJ12()
    P12 = ch_original%GetP12()
    J3  = ch_original%GetJ3()
    P3  = ch_original%GetP3()
    ch = spno2b%GetIndex(T,J12,P12,J3,P3)
    ch_averaged => spno2b%GetChannel(ch)

    call oplab_ch%init( ch_original, ch_original )
    call oplab_ch_no2b%init( ch_averaged, ch_averaged )
    t1 = omp_get_wtime()
    call jac2lab%init(ch_original, jac, params%e3max, params%n_threads_tcoef)
    t2 = omp_get_wtime()

    write(*,"(a,i4,a,i3,a,i3,a,i2,a,i3,a,i3,a,i3,a,i3,a,f10.4,a,f10.4,a,i8,a,i8)") &
        & "myrank=", myrank, ", J=", J, "/2, P=", P, ", T=", T, "/2, J12=",&
        & J12, ", P12=", P12, ", J3=", J3, "/2, P3=", P3, ", Mem(ME): ", &
        & oplab_ch_no2b%GetMemory()*1.d3, " MB, Mem(Tc): ", jac2lab%GetMemory(), &
        & " GB, ", ich_in, "/", lab_no2b%GetNumberChannels()

    call oplab_ch%trans(jac2lab, opjac)
    t3 = omp_get_wtime()
    call oplab_ch_no2b%AngleAverage(oplab_ch)
    t4 = omp_get_wtime()
#if defined(single_precision) && defined(MPI)
    if(grouped) then
      partial = partial + oplab_ch_no2b%v
      call jac2lab%fin()
      call oplab_ch%fin()
      call oplab_ch_no2b%fin()
      return
    end if
#endif

#ifdef MPI
    if(myrank /= 0) then
      n_states = ch_averaged%GetNumberStates()
      n1d = int(n_states,8) * (n_states+1_8) / 2_8
      call mpi_send(ch,1,mpi_integer,0,tag_channel,mpi_comm_world,ierr)
#if defined(half_precision)
      allocate( tmp( n1d ))
      tmp(:) = oplab_ch_no2b%v(:)%i16
      call send_i2(tmp, n1d, 0, tag_me_temp)
      deallocate(tmp)
#elif defined(single_precision)
      call send_r4(oplab_ch_no2b%v, n1d, 0, tag_me_temp)
#elif defined(double_precision)
      call send_r8(oplab_ch_no2b%v, n1d, 0, tag_me_temp)
#endif /* precision */
    end if
#endif /* MPI */
    if(myrank == 0) then
      opno2b%MatCh(ch)%v(:) = opno2b%MatCh(ch)%v(:) + oplab_ch_no2b%v(:)
    end if

    call jac2lab%fin()
    call oplab_ch%fin()
    call oplab_ch_no2b%fin()
  end subroutine trans_to_lab_no2b_channel

  subroutine receive_data()
#ifdef MPI
    integer :: ch, n_states
    real(8) :: t1
    integer(8) :: n1d
#if defined(half_precision)
    integer(2), allocatable :: tmp(:)
    type(my_real16), allocatable :: tmp16(:)
#elif defined(single_precision)
    real(4), allocatable :: tmp(:)
#elif defined(double_precision)
    real(8), allocatable :: tmp(:)
#endif /* precision */
    call mpi_recv(ch,1,mpi_integer,mpi_any_source,tag_channel,mpi_comm_world,istatus,ierr)
    if(ch == 0) return
    t1 = omp_get_wtime()
    n_states = spno2b%Chan(ch)%GetNumberStates()
    n1d = int(n_states,8) * (n_states+1_8) / 2_8
#ifdef single_precision
    if(grouped) then
      call recv_r4(opno2b%MatCh(ch)%v, n1d, istatus(mpi_source), tag_me_temp)
      call timer%add(sy%str("Gathering data to parent node"), omp_get_wtime()-t1)
      return
    end if
#endif
    allocate(tmp(n1d))
#if defined(half_precision)
    allocate(tmp16(n1d))
    call recv_i2(tmp, n1d, istatus(mpi_source), tag_me_temp)
    tmp16(:)%i16 = tmp(:)
#elif defined(single_precision)
    call recv_r4(tmp, n1d, istatus(mpi_source), tag_me_temp)
#elif defined(double_precision)
    call recv_r8(tmp, n1d, istatus(mpi_source), tag_me_temp)
#endif /* precision */
#if defined(half_precision)
    opno2b%MatCh(ch)%v(:) = opno2b%MatCh(ch)%v(:) + tmp16(:)
    deallocate(tmp16)
#elif defined(single_precision) || defined(double_precision)
    opno2b%MatCh(ch)%v(:) = opno2b%MatCh(ch)%v(:) + tmp(:)
#endif /* precision */
    deallocate(tmp)
    call timer%add(sy%str("Gathering data to parent node"), omp_get_wtime()-t1)
#endif /* MPI */
  end subroutine receive_data
end subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_)

subroutine MACRO_ADD_SUFX(merge_trans_to_lab_no2b_)(params, opname)
  type(InputParameters), intent(in) :: params
  type(str), intent(in) :: opname
  type(OrbitsIsospin) :: sps
  type(ThreeBodyLabIsoSpaceNO2B) :: lab_no2b
  type(NO2BThreeBodyIsoSpace) :: spno2b
  type(MACRO_ADD_SUFX(ThreeBodyNO2BIso)) :: opno2b
  type(sys) :: s
  type(str) :: filename, dir
  integer :: ch
  integer, allocatable :: start_group(:), member(:), task_order(:)

  if(myrank /= 0) return

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call lab_no2b%init(sps, params%e2max, params%e3max)
  call spno2b%init(sps, params%e2max, params%e3max)
  call opno2b%init(spno2b)
  write(*,"(a,f12.6,a)") "# NO2B relevant matrix elements: ", opno2b%GetMemory(), " GB"

  filename = opno2b%GetFileName(params%file_name_3n, opname, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    call opno2b%fin()
    call lab_no2b%fin()
    call spno2b%fin()
    call sps%fin()
    write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  dir = params%path_to_tmp_dir + s%str("/") + params%no2b_temp_dir
  call group_by_final_channel(lab_no2b, spno2b, start_group, member, task_order)
  do ch = 1, spno2b%GetNumberChannels()
    call merge_group(ch, member(start_group(ch):start_group(ch+1)-1))
  end do
  call opno2b%writef(filename,params%lab_3bme_precision%val)
  call opno2b%fin()
  call lab_no2b%fin()
  call spno2b%fin()
  call sps%fin()
contains
  subroutine merge_group(c, ids)
    integer, intent(in) :: c, ids(:)
    type(str) :: group_file, part(size(ids))
    logical :: grouped, found(size(ids))
    real(4), allocatable :: tmp(:)
    integer :: i, m

    if(size(ids) == 0) return
    m = spno2b%Chan(c)%GetNumberStates()
    call find_no2b_shards(dir, opname, c, ids, group_file, part, grouped, found)
    if(grouped) then
      call no2b_shard_io(params, opname, group_file, c, m, ids, opno2b%MatCh(c)%v)
      return
    end if
    allocate(tmp(int(m,8)*(m+1_8)/2))
    do i = 1, size(ids)
      if(.not. found(i)) then
        write(*,'(a,i0,2a)') "Missing NO2B channel ", ids(i), " in ", dir%val
        error stop "Incomplete NO2B channel coverage"
      end if
      call no2b_shard_io(params, opname, part(i), c, m, ids(i:i), tmp)
      opno2b%MatCh(c)%v(:) = opno2b%MatCh(c)%v(:) + tmp(:)
    end do
  end subroutine merge_group
end subroutine MACRO_ADD_SUFX(merge_trans_to_lab_no2b_)

subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_writing_)(params, opname)
  type(InputParameters), intent(in) :: params
  type(str), intent(in) :: opname
  type(OrbitsIsospin) :: sps
  type(ThreeBodyJacOpIso) :: opjac, optmp
  type(ThreeBodyJacIsoSpace) :: jac
  type(ThreeBodyLabIsoSpaceNO2B) :: lab_no2b
  type(NO2BThreeBodyIsoSpace) :: spno2b
  type(MACRO_ADD_SUFX(ThreeBodyNO2BIso)) :: opno2b
  type(sys) :: s
  type(str) :: filename, dir
  real(8) :: time_ms
  type(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)) :: jac2lab
  integer :: job, ch, first, last
  integer, allocatable :: start_group(:), member(:), task_order(:)

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call lab_no2b%init(sps, params%e2max, params%e3max)
  call spno2b%init(sps, params%e2max, params%e3max)
  if( params%no2b_channel_begin > lab_no2b%GetNumberChannels() ) return

  filename = opno2b%GetFileName(params%file_name_3n, opname, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, &
      & params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    call lab_no2b%fin()
    call spno2b%fin()
    call sps%fin()
    if(myrank == 0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  if(.not. jac%is_Constructed) &
      & call jac%init(params%hw, params%jmax3, params%e3max, params%ramp, params%N3max, params%path_to_tmp_dir)
  call opjac%init(jac, opname)
  select case(opname%val)
  case("NNNfrom2N", "NNNfrom2N_central", "NNNfrom2N_spinorbit", "NNNfrom2N_tensor", "NNNfromTkin","NNNinduced",&
        & "NNNinduced_N3LO_EM500_OPE", "NNNinduced_N3LO_EM500_TPE", "NNNinduced_N3LO_EM500_Contacts")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call set_induced_nnn(opjac, params)
      call opjac%writef(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case("NNN_c1", "NNN_c3", "NNN_c4", "NNN_TPE", "NNN_cD", "NNN_OPE", "NNN_cE", "NNN_Contact", "NNN_Genuine")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call set_nnn_component(opjac, params)
      call opjac%writef(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case("hamil", "Hamil")
    if(s%isfile(opjac%GetFileName(params))) then
      call opjac%set(params)
    else
      call opjac%set(params)
      if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
    end if
  case default
    if(myrank==0) write(*,*) "unsupported operator:", trim(opname%val)
    return
  end select
  if(params%spin_tensor_decomposition /= -1) then
    optmp = opjac%SpinTensorDecomposition(params%spin_tensor_decomposition)
    opjac = optmp
  end if
  call jac2lab%store_couplings(jac,params%e3max,scalar_only=.true.,vjac=opjac)
  if(myrank == 0) then
    write(*,*)
    write(*,'("############################################################")')
    write(*,'(4x, "Doing transformaion to sp basis ...")')
    write(*,'(a,i4)') "    Number of threads for tcoef reordering: ", params%n_threads_tcoef
    write(*,'("############################################################")')
    write(*,*)
  end if

  dir = params%path_to_tmp_dir + s%str("/") + params%no2b_temp_dir
  if(myrank == 0) call s%mkdir(dir%val)
#ifdef MPI
  if(nprocs > 1) call mpi_barrier(mpi_comm_world, ierr)
#endif
  time_ms = omp_get_wtime()
  first = params%no2b_channel_begin
  last = min(params%no2b_channel_end, lab_no2b%GetNumberChannels())
  call group_by_final_channel(lab_no2b, spno2b, start_group, member, task_order)
  ! Every final channel has a single writer, including for partial ranges.
  do job = myrank+1, size(task_order), nprocs
    ch = task_order(job)
    call write_group(ch, member(start_group(ch):start_group(ch+1)-1))
  end do
  if(nprocs>1) call timer%add(sy%str('MPI NO2B shards, TMtrans'), omp_get_wtime()-time_ms)
  call jac2lab%release_couplings()
  call opjac%fin()
  call spno2b%fin()
  call lab_no2b%fin()
  call sps%fin()
contains
  subroutine write_group(c, ids)
    integer, intent(in) :: c, ids(:)
    type(str) :: group_file, part(size(ids))
    logical :: grouped, found(size(ids)), selected(size(ids))
    real(4), allocatable :: partial(:)
    integer :: i, m

    selected = ids >= first .and. ids <= last
    if(.not. any(selected)) return
    m = spno2b%Chan(c)%GetNumberStates()
    call find_no2b_shards(dir, opname, c, ids, group_file, part, grouped, found)
    if(grouped) then
      call no2b_shard_io(params, opname, group_file, c, m, ids)
      return
    end if
    if(all(selected) .and. .not. any(found)) then
      allocate(partial(int(m,8)*(m+1_8)/2))
      partial = 0.0
      do i = 1, size(ids)
        call trans_to_lab_no2b_channel_writing(ids(i), partial)
      end do
      call no2b_shard_io(params, opname, group_file, c, m, ids, partial, writing=.true.)
      return
    end if

    ! Do not combine already rounded subtotals if a group straddles jobs.
    do i = 1, size(ids)
      if(.not. selected(i)) cycle
      if(found(i)) then
        call no2b_shard_io(params, opname, part(i), c, m, ids(i:i))
        cycle
      end if
      if(.not. allocated(partial)) allocate(partial(int(m,8)*(m+1_8)/2))
      partial = 0.0
      call trans_to_lab_no2b_channel_writing(ids(i), partial)
      call no2b_shard_io(params, opname, part(i), c, m, ids(i:i), partial, writing=.true.)
    end do
  end subroutine write_group

  subroutine trans_to_lab_no2b_channel_writing(ich_in, partial)
    integer, intent(in) :: ich_in
    real(4), intent(inout) :: partial(:)
    integer :: loop
    type(MACRO_ADD_SUFX(ThreeBodyLabOpIsoChan)) :: oplab_ch
    type(MACRO_ADD_SUFX(ThreeBodyNO2BChIso)) :: oplab_ch_no2b
    type(ThreeBodyLabIsoChanNO2B), pointer :: ch_original
    type(NO2BThreeBodyIsoChan), pointer :: ch_averaged
    integer :: J, P, T, J12, P12, J3, P3
    integer :: ch
    real(8) :: t1, t2
    loop = lab_no2b%GetSortedChannelIndex(ich_in)
    ch_original => lab_no2b%GetChannel(loop)
    J = ch_original%GetJ()
    P = ch_original%GetParity()
    T = ch_original%GetT()
    J12 = ch_original%GetJ12()
    P12 = ch_original%GetP12()
    J3  = ch_original%GetJ3()
    P3  = ch_original%GetP3()
    ch = spno2b%GetIndex(T,J12,P12,J3,P3)
    ch_averaged => spno2b%GetChannel(ch)

    call oplab_ch%init( ch_original, ch_original )
    call oplab_ch_no2b%init( ch_averaged, ch_averaged )
    t1 = omp_get_wtime()
    call jac2lab%init(ch_original, jac, params%e3max, params%n_threads_tcoef)
    t2 = omp_get_wtime()

    write(*,"(a,i4,a,i3,a,i3,a,i2,a,i3,a,i3,a,i3,a,i3,a,f10.4,a,i8,a,i8)") &
        & "myrank=", myrank, ", J=", J, "/2, P=", P, ", T=", T, "/2, J12=",&
        & J12, ", P12=", P12, ", J3=", J3, "/2, P3=", P3, &
        & ", Mem(Tc): ", jac2lab%GetMemory(), &
        & " GB, ", ich_in, "/", lab_no2b%GetNumberChannels()

    call oplab_ch%trans(jac2lab, opjac)
    call oplab_ch_no2b%AngleAverage(oplab_ch)
    partial(:) = partial(:) + oplab_ch_no2b%v(:)
    call jac2lab%fin()
    call oplab_ch_no2b%fin()
    call oplab_ch%fin()
  end subroutine trans_to_lab_no2b_channel_writing

end subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_writing_)

#endif

subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_tensor_)(params, opname)
  type(InputParameters), intent(in) :: params
  type(str), intent(in) :: opname
  type(OrbitsIsospin) :: sps
  type(NO2BThreeBodyIsoSpace) :: spno2b
  type(ThreeBodyJacOpIso) :: opjac
  type(ThreeBodyJacIsoSpace) :: jac
  type(ThreeBodyLabIsoSpaceNO2B) :: lab_no2b
  type(MACRO_ADD_SUFX(ThreeBodyTensorNO2BIso)) :: opno2b
  type(sys) :: s
  type(str) :: filename
  real(8) :: time_ms
#ifdef MPI
  integer :: tag_channel=15
  integer :: tag_me_temp=16
#endif
  type(ThreeBodyLabIsoChanNO2B), pointer :: chbra, chket
  integer :: cnt, nloops, ichbra, ichket
  integer, allocatable :: ibras(:), ikets(:)
  type(OperatorDef) :: op_def
  type(MACRO_ADD_SUFX(TransJac2LabChanIsospinNO2B)) :: tr_bra, tr_ket

  filename = opno2b%GetFileName(params%file_name_3n, opname, params%NNInt, params%NNNInt, params%renorm, &
      & params%lambda, params%hw_target, params%emax, params%e2max, params%e3max, &
      & params%cd, params%ce, params%genuine_3bf, params%Regulator, params%RegulatorPower)

  if(s%isfile(filename)) then
    if(myrank == 0) write(*,'(2a)') trim(filename%val), ' already exists.'
    return
  end if

  if(.not. jac%is_Constructed) &
      & call jac%init(params%hw, params%jmax3, params%e3max, params%ramp, params%N3max, params%path_to_tmp_dir)
  if(myrank == 0) then
    write(*,"(a,f12.6,a)") "# 3N Jacobi space: ", jac%GetMemory(), " GB"
  end if

  call opjac%init(jac, OpName)
  if(s%isfile(opjac%GetFileName(params))) then
    call opjac%set(params)
  else
    call opjac%set(params)
    if(params%fname_jacobi_op_for_trans2lab%val /= "none") return
  end if
  call tr_ket%store_couplings(jac,params%e3max)

  if(myrank == 0) then
    write(*,*)
    write(*,'("############################################################")')
    write(*,'(4x, "Doing transformaion to sp basis ...")')
    write(*,'(a,i4)') "    Number of threads for tcoef reordering: ", min(params%n_threads_tcoef,omp_get_max_threads())
    write(*,'("############################################################")')
    write(*,*)
  end if

  if(.not. sps%is_Constructed) call sps%init(params%emax, params%lmax)
  call lab_no2b%init(sps, params%e2max, params%e3max)
  call spno2b%init(sps, params%e2max, params%e3max)
  if(myrank == 0) then
    call opno2b%init(spno2b, OpName)
    write(*,"(a,f12.6,a)") "# NO2B relevant matrix elements: ", opno2b%GetMemory(), " GB"
  end if
  call op_def%InitOpDef( OpName, .false. )

  cnt = 0
  do ichbra = 1, lab_no2b%GetNumberChannels()
    chbra => lab_no2b%GetChannel( lab_no2b%GetSortedChannelIndex(ichbra))
    do ichket = 1, ichbra
      chket => lab_no2b%GetChannel( lab_no2b%GetSortedChannelIndex(ichket))
      if(triag( chbra%GetJ(), chket%GetJ(), 2*op_def%GetOpJ() ) ) cycle
      if(triag( chbra%GetJ12(), chket%GetJ12(), op_def%GetOpJ() ) ) cycle
      if(triag( chbra%GetT(), chket%GetT(), 2*op_def%GetOpT() ) ) cycle
      if(chbra%GetParity() * chket%GetParity() * op_def%GetOpP()==-1 ) cycle
      if(chbra%GetJ3() /= chket%GetJ3() ) cycle
      if(chbra%GetP3() /= chket%GetP3() ) cycle
      cnt = cnt + 1
    end do
  end do
  nloops = cnt
  allocate(ibras(nloops))
  allocate(ikets(nloops))
  cnt = 0
  do ichbra = 1, lab_no2b%GetNumberChannels()
    chbra => lab_no2b%GetChannel( lab_no2b%GetSortedChannelIndex(ichbra))
    do ichket = 1, ichbra
      chket => lab_no2b%GetChannel( lab_no2b%GetSortedChannelIndex(ichket))
      if(triag( chbra%GetJ(), chket%GetJ(), 2*op_def%GetOpJ() ) ) cycle
      if(triag( chbra%GetJ12(), chket%GetJ12(), op_def%GetOpJ() ) ) cycle
      if(triag( chbra%GetT(), chket%GetT(), 2*op_def%GetOpT() ) ) cycle
      if(chbra%GetParity() * chket%GetParity() * op_def%GetOpP()==-1 ) cycle
      if(chbra%GetJ3() /= chket%GetJ3() ) cycle
      if(chbra%GetP3() /= chket%GetP3() ) cycle
      cnt = cnt + 1
      ibras(cnt) = lab_no2b%GetSortedChannelIndex(ichbra)
      ikets(cnt) = lab_no2b%GetSortedChannelIndex(ichket)
    end do
  end do
  call parent_child_procedure_data_transfer(trans_to_lab_no2b_channel, receive_data, nloops, time_ms)
  if(nprocs>1) call timer%add(sy%str('MPI parent-child, TMtrans: '), time_ms)
  call tr_ket%release_couplings()
  if(myrank == 0) call opno2b%writef(filename)
  call opjac%fin()
  if(myrank == 0) call lab_no2b%fin()
contains
  subroutine trans_to_lab_no2b_channel(loop)
    integer, intent(in) :: loop
    type(MACRO_ADD_SUFX(ThreeBodyLabTensorIsoChan)) :: oplab_ch
    type(MACRO_ADD_SUFX(ThreeBodyTensorNO2BChIso)) :: oplab_ch_no2b
    type(ThreeBodyLabIsoChanNO2B), pointer :: chbra_original, chket_original
    type(NO2BThreeBodyIsoChan), pointer :: chbra_averaged, chket_averaged
    integer :: Jbra, Pbra, Tbra, J12bra, P12bra, J3bra, P3bra, chbra
    integer :: Jket, Pket, Tket, J12ket, P12ket, J3ket, P3ket, chket
    real(8) :: t1, t2, t3, t4
#if defined(half_precision)
    real(4) :: flip
#elif defined(single_precision)
    real(4) :: flip
#elif defined(double_precision)
    real(8) :: flip
#endif
#ifdef MPI
    integer :: chbraket(2)
#if defined(half_precision)
    integer(2), allocatable :: tmp(:,:)
#endif /* half_precision */
    integer(8) :: n1d
#endif /* MPI */

    chbra_original => lab_no2b%GetChannel( ibras(loop) )
    chket_original => lab_no2b%GetChannel( ikets(loop) )

    Jbra = chbra_original%GetJ()
    Pbra = chbra_original%GetParity()
    Tbra = chbra_original%GetT()
    J12bra = chbra_original%GetJ12()
    P12bra = chbra_original%GetP12()
    J3bra  = chbra_original%GetJ3()
    P3bra  = chbra_original%GetP3()

    Jket = chket_original%GetJ()
    Pket = chket_original%GetParity()
    Tket = chket_original%GetT()
    J12ket = chket_original%GetJ12()
    P12ket = chket_original%GetP12()
    J3ket  = chket_original%GetJ3()
    P3ket  = chket_original%GetP3()

    chbra = spno2b%GetIndex(Tbra,J12bra,P12bra,J3bra,P3bra)
    chbra_averaged => spno2b%GetChannel(chbra)
    chket = spno2b%GetIndex(Tket,J12ket,P12ket,J3ket,P3ket)
    chket_averaged => spno2b%GetChannel(chket)

    call oplab_ch%init( chbra_original, chket_original )
    call oplab_ch_no2b%init( chbra_averaged, chket_averaged )
    t1 = omp_get_wtime()
    call tr_bra%init(chbra_original, jac, params%e3max, params%n_threads_tcoef)
    call tr_ket%init(chket_original, jac, params%e3max, params%n_threads_tcoef)
    t2 = omp_get_wtime()

    write(*,"(a,i4,a,i6,a,i6,a,i6,a,i6,a,f8.4,a,f8.4,a,f8.4,a,i6,a,i8)") &
        & "myrank=", myrank, &
        & ", bra: ", ibras(loop), ", ket: ", ikets(loop), &
        & ", bra(avraged): ", chbra, ", ket(averaged): ", chket, &
        & ", Mem(ME): ", oplab_ch_no2b%GetMemory()*1.d3, " MB, Mem(TcBra): ", tr_bra%GetMemory(), &
        & " GB, Mem(TcKet): ", tr_ket%GetMemory(), " GB, ", loop, "/", nloops

    call oplab_ch%trans(tr_bra, tr_ket, opjac)
    t3 = omp_get_wtime()
    call oplab_ch_no2b%AngleAverage( oplab_ch, op_def )
    t4 = omp_get_wtime()
#ifdef MPI
    if(myrank /= 0) then
      chbraket = [chbra,chket]
      n1d = int(chbra_averaged%GetNumberStates(), kind(n1d)) * int(chket_averaged%GetNumberStates(), kind(n1d))
      call mpi_send(chbraket(1),2,mpi_integer,0,tag_channel,mpi_comm_world,ierr)
#if defined(half_precision)
      allocate( tmp( chbra_averaged%GetNumberStates(), chket_averaged%GetNumberStates() ))
      tmp(:,:) = oplab_ch_no2b%m(:,:)%i16
      call send_i2(tmp, n1d, 0, tag_me_temp)
      deallocate(tmp)
#elif defined(single_precision)
      call send_r4(oplab_ch_no2b%m, n1d, 0, tag_me_temp)
#elif defined(double_precision)
      call send_r8(oplab_ch_no2b%m, n1d, 0, tag_me_temp)
#endif /* precision */
    end if
#endif /* MPI */
    if(myrank == 0) then
      flip = real( (-1.d0)**( (J12ket-J12bra)+(Tket-Tket)/2 ), kind=kind(flip) )
      if( chbra < chket ) then
        opno2b%MatCh(chket,chbra)%m = opno2b%MatCh(chket,chbra)%m + transpose(oplab_ch_no2b%m) * flip
      else
        opno2b%MatCh(chbra,chket)%m = opno2b%MatCh(chbra,chket)%m + oplab_ch_no2b%m
      end if
    end if

    call tr_bra%fin()
    call tr_ket%fin()
    call oplab_ch%fin()
    call oplab_ch_no2b%fin()
  end subroutine trans_to_lab_no2b_channel

  subroutine receive_data()
#ifdef MPI
    integer :: nbra, nket
    real(8) :: t1
    integer(8) :: n1d
#if defined(single_precision)
    real(4), allocatable :: tmp(:,:)
    real(4) :: flip
#elif defined(half_precision)
    integer(2), allocatable :: tmp(:,:)
    type(my_real16), allocatable :: tmp16(:,:)
    real(4) :: flip
#elif defined(double_precision)
    real(8), allocatable :: tmp(:,:)
    real(8) :: flip
#endif /* precisoin */
    integer :: chbraket(2), ichbra, ichket
    type(NO2BThreeBodyIsoChan), pointer :: chbra, chket
    call mpi_recv(chbraket,2,mpi_integer,mpi_any_source,tag_channel,mpi_comm_world,istatus,ierr)
    t1 = omp_get_wtime()
    ichbra = chbraket(1)
    ichket = chbraket(2)
    chbra => spno2b%GetChannel(ichbra)
    chket => spno2b%GetChannel(ichket)
    nbra = chbra%GetNumberStates()
    nket = chket%GetNumberStates()
    n1d = int( nbra, kind(n1d)) * int( nket, kind(n1d) )
    allocate(tmp(nbra,nket))
    flip = real( (-1.d0)**( (2*chket%GetJ12()+chket%GetT()-2*chbra%GetJ12()-chbra%GetT())/2 ), kind=kind(flip) )
#if defined(half_precision)
    allocate(tmp16(nbra,nket))
    call recv_i2(tmp, n1d, istatus(mpi_source), tag_me_temp)
    tmp16(:,:)%i16 = tmp(:,:)
#elif defined(single_precision)
    call recv_r4(tmp, n1d, istatus(mpi_source), tag_me_temp)
#elif defined(double_precision)
    call recv_r8(tmp, n1d, istatus(mpi_source), tag_me_temp)
#endif /* precision */

#if defined(half_precision)
    if( ichbra < ichket ) then
      if( flip > 0.0 ) then
        opno2b%MatCh(ichket,ichbra)%m = opno2b%MatCh(ichket,ichbra)%m + transpose(tmp16)
      else
        opno2b%MatCh(ichket,ichbra)%m = opno2b%MatCh(ichket,ichbra)%m - transpose(tmp16)
      end if
    else
      opno2b%MatCh(ichbra,ichket)%m = opno2b%MatCh(ichbra,ichket)%m + tmp16
    end if
    deallocate(tmp16)
#elif defined(single_precision) || defined(double_precision)
    if( ichbra < ichket ) then
      opno2b%MatCh(ichket,ichbra)%m = opno2b%MatCh(ichket,ichbra)%m + transpose(tmp)*flip
    else
      opno2b%MatCh(ichbra,ichket)%m = opno2b%MatCh(ichbra,ichket)%m + tmp
    end if
#endif /* precision */
    deallocate(tmp)
    call timer%add(sy%str("Gathering data to parent node"), omp_get_wtime()-t1)
#endif /* MPI */
  end subroutine receive_data
end subroutine MACRO_ADD_SUFX(trans_to_lab_no2b_tensor_)
