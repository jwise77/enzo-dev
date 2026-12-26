#include "../enzo/fortran.def"
!     Check whether a 1D FFT dimension is a power of 2 (for NR fourn and mkl_st1).
!     Input: in (integer(kind=4) grid length).
!     Returns: 0 if in is a power of 2 (1, 2, 4, ...), 1 if in > 2 is not,
!     and -1 if in < 1. Pure serial helper.
!     Written by: Robert Harkness (November 2003).
      function power_of_2(in)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) power_of_2
        integer(kind=4) in, n, m

        if( in < 1 ) then
          power_of_2 = -1
          return
        end if

        if( in == 1 ) then
          power_of_2 = 0
          return
        end if

        if( in == 2 ) then
          power_of_2 = 0
          return
        end if

        if( in > 2 ) then

          power_of_2 = -1
          n = in

          do

            if( n > 2 ) then

              m = mod(n, 2)

              if ( m .ne. 0 ) then
                power_of_2 = 1
                return
              end if

              n = n/2

            else

              power_of_2 = 0
              return

            end if

          end do

        end if

        return

      end
