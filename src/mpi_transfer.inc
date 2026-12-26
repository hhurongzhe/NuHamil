  ! Contiguous arrays use Fortran sequence association, including rank-two matrices.
  subroutine SEND_CHUNKS(buf, n, dest, tag)
    BUFFER_TYPE, intent(in) :: buf(*)
    integer(8), intent(in) :: n
    integer, intent(in) :: dest, tag
    integer(8) :: first
    do first = 1_8, n, mpi_chunk_elements
      call MPI_Send(buf(first), chunk_count(first,n), BUFFER_MPI, dest, tag, MPI_COMM_WORLD, ierr)
    end do
  end subroutine SEND_CHUNKS

  subroutine RECV_CHUNKS(buf, n, source, tag)
    BUFFER_TYPE, intent(out) :: buf(*)
    integer(8), intent(in) :: n
    integer, intent(in) :: source, tag
    integer(8) :: first
    do first = 1_8, n, mpi_chunk_elements
      call MPI_Recv(buf(first), chunk_count(first,n), BUFFER_MPI, source, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
    end do
  end subroutine RECV_CHUNKS

  subroutine BCAST_CHUNKS(buf, n, root)
    BUFFER_TYPE, intent(inout) :: buf(*)
    integer(8), intent(in) :: n
    integer, intent(in) :: root
    integer(8) :: first
    do first = 1_8, n, mpi_chunk_elements
      call MPI_Bcast(buf(first), chunk_count(first,n), BUFFER_MPI, root, MPI_COMM_WORLD, ierr)
    end do
  end subroutine BCAST_CHUNKS
