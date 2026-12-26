#include "fortran.def"

c=======================================================================
c  Initialize the Fortran intrinsic RNG stream from integer seed
c  in_seed (broadcast across all seed words via random_seed).
c=======================================================================
      subroutine init_random_seed(in_seed)

        implicit none
#include "fortran_types.def"

        integer(kind=4) in_seed

        integer(kind=4) i, n
        integer(kind=4), allocatable :: seed(:)

        call random_seed(size=n)
        allocate(seed(n))
        do i = 1, n
c        Offset by one to avoid the poor RNG stream generated
c        when the seed is set to 0.
          seed(i) = in_seed+1
        end do
        call random_seed(put=seed)
        return
      end
