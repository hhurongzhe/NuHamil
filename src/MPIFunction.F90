module MPIFunction
#ifdef MPI
  use mpi
#endif
  use omp_lib
  implicit none
  integer :: myrank = 0, nprocs = 1, ierr = 0
#ifdef MPI
  integer :: idest, idummy
  integer :: istatus(mpi_status_size)
  integer :: procs
  ! Bound both the MPI count and the byte length (at most 1 GiB for real(8)).
#ifndef NUHAMIL_MPI_CHUNK
#define NUHAMIL_MPI_CHUNK 134217728
#endif
  integer(8), parameter :: mpi_chunk_elements = NUHAMIL_MPI_CHUNK
#endif
contains
#ifdef MPI
  pure integer function chunk_count(first,n)
    integer(8), intent(in) :: first,n
    chunk_count = int(min(mpi_chunk_elements,n-first+1_8))
  end function

#define BUFFER_TYPE integer(2)
#define BUFFER_MPI MPI_INTEGER2
#define SEND_CHUNKS send_i2
#define RECV_CHUNKS recv_i2
#define BCAST_CHUNKS bcast_i2
#include "mpi_transfer.inc"
#undef BCAST_CHUNKS
#undef RECV_CHUNKS
#undef SEND_CHUNKS
#undef BUFFER_MPI
#undef BUFFER_TYPE

#define BUFFER_TYPE real(4)
#define BUFFER_MPI MPI_REAL4
#define SEND_CHUNKS send_r4
#define RECV_CHUNKS recv_r4
#define BCAST_CHUNKS bcast_r4
#include "mpi_transfer.inc"
#undef BCAST_CHUNKS
#undef RECV_CHUNKS
#undef SEND_CHUNKS
#undef BUFFER_MPI
#undef BUFFER_TYPE

#define BUFFER_TYPE real(8)
#define BUFFER_MPI MPI_REAL8
#define SEND_CHUNKS send_r8
#define RECV_CHUNKS recv_r8
#define BCAST_CHUNKS bcast_r8
#include "mpi_transfer.inc"
#undef BCAST_CHUNKS
#undef RECV_CHUNKS
#undef SEND_CHUNKS
#undef BUFFER_MPI
#undef BUFFER_TYPE
#endif

  subroutine parent_child_procedure(Method, ntotal, slranks, time)
    interface
      subroutine Method(cnt)
        integer, intent(in) :: cnt
      end subroutine Method
    end interface
    integer, intent(in) :: ntotal
    integer, allocatable, intent(inout) :: slranks(:)
    integer :: num_loops
    real(8), intent(out) :: time
#ifdef MPI
    integer :: i
#endif

    if(.not.allocated(slranks)) allocate(slranks(ntotal))
    slranks = 0
    time = 0.d0
    if(nprocs==1) then
      do num_loops=1, ntotal
        call Method(num_loops)
      end do
      return
    end if
    time = omp_get_wtime()
#ifdef MPI
    if(myrank == 0)then
      write(*,*)
      write(*,'(a)')"Parent-child procedure"
      write(*,'(a, i8)')"Total # of sets = ", ntotal
    end if
    call mpi_barrier(mpi_comm_world, ierr)
#endif
    if(myrank == 0) then
      do num_loops = 1, ntotal
#ifdef MPI
        call mpi_recv(idummy,1,mpi_integer,mpi_any_source,1,mpi_comm_world,istatus,ierr)
        idest = istatus(mpi_source)
        slranks(num_loops) = idest
        call mpi_send(num_loops,1,mpi_integer,idest,1,mpi_comm_world,ierr)
      end do
      do i = 1, nprocs-1 ! finalize process
        call mpi_recv(idummy,1,mpi_integer,mpi_any_source,1,mpi_comm_world,istatus,ierr)
        idest = istatus(mpi_source)
        num_loops = 0
        call mpi_send(num_loops,1,mpi_integer,idest,1,mpi_comm_world,ierr)
      end do
    else
      do
        call mpi_send(idummy,1,mpi_integer,0,1,mpi_comm_world,ierr)
        call mpi_recv(num_loops,1,mpi_integer,0,1,mpi_comm_world,istatus,ierr)
        if(num_loops == 0) exit
#endif
        call Method(num_loops)
      end do
    end if
#ifdef MPI
    call mpi_barrier(mpi_comm_world, ierr)
    if(myrank == 0) then
      write(*,'(a)')"End: Parent-child procedure"
    end if
#endif
    time = omp_get_wtime() - time
  end subroutine parent_child_procedure

  subroutine parent_child_procedure_data_transfer(Method, receive_data, ntotal, time)
    interface
      subroutine Method(cnt)
        integer, intent(in) :: cnt
      end subroutine Method

      subroutine receive_data()
      end subroutine receive_data
    end interface
    integer, intent(in) :: ntotal
    integer :: num_loops, n_run
    real(8), intent(out) :: time
    integer :: i_recv
#ifdef MPI
    integer :: i
#endif

    time = 0.d0
    if(nprocs==1) then
      do num_loops=1, ntotal
        call Method(num_loops)
      end do
      return
    end if
    time = omp_get_wtime()
#ifdef MPI
    if(myrank == 0)then
      write(*,*)
      write(*,'(a)')"Parent-child procedure"
      write(*,'(a, i8)')"Total # of sets = ", ntotal
    end if
    call mpi_barrier(mpi_comm_world, ierr)
#endif
    if(myrank == 0) then
      n_run = 0
      i_recv = 0
      do num_loops = 1, ntotal
#ifdef MPI
        call mpi_recv(idummy,1,mpi_integer,mpi_any_source,1,mpi_comm_world,istatus,ierr)
        idest = istatus(mpi_source)
        call mpi_send(num_loops,1,mpi_integer,idest,1,mpi_comm_world,ierr)
        n_run = n_run+1
        if(n_run >= nprocs-1) call receive_data()
      end do
      do i = 1, nprocs-2
        if(n_run >= nprocs-1) call receive_data()
      end do
      do i = 1, nprocs-1 ! finalize process
        call mpi_recv(idummy,1,mpi_integer,mpi_any_source,1,mpi_comm_world,istatus,ierr)
        idest = istatus(mpi_source)
        num_loops = 0
        call mpi_send(num_loops,1,mpi_integer,idest,1,mpi_comm_world,ierr)
      end do
    else
      do
        call mpi_send(idummy,1,mpi_integer,0,1,mpi_comm_world,ierr)
        call mpi_recv(num_loops,1,mpi_integer,0,1,mpi_comm_world,istatus,ierr)
        if(num_loops == 0) exit
#endif
        call Method(num_loops)
      end do
    end if
#ifdef MPI
    call mpi_barrier(mpi_comm_world, ierr)
    if(myrank == 0) then
      write(*,'(a)')"End: Parent-child procedure"
    end if
#endif
    time = omp_get_wtime() - time
  end subroutine parent_child_procedure_data_transfer
end module MPIFunction
