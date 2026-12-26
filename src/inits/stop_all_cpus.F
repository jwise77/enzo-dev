#include "../enzo/fortran.def"
!-----------------------------------------------------------------------
!  Emergency termination helper for inits FFT wrappers: under USE_MPI,
!  logs calling rank to stderr and calls MPI_Abort with rank-encoded
!  error code -(8000000 + id); otherwise calls exit.
!-----------------------------------------------------------------------
      subroutine stop_all_cpus

        implicit none
#include "../enzo/fortran_types.def"

#ifdef USE_MPI
        include 'mpif.h'
#endif

        integer(kind=4)       error_code
        integer(kind=4)       id, ierr

#ifdef USE_MPI
        call mpi_comm_rank( MPI_COMM_WORLD, id, ierr )
        write(0,'("MPI_Abort called from processor ", i8)') id
        error_code = -(8000000+id)
        call mpi_abort( MPI_COMM_WORLD, error_code, ierr )
#else
        id = 0
        call exit
#endif

        return
      end
