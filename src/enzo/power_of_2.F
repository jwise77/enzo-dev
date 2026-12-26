#include "fortran.def"
c     Check whether positive integer `in` is an exact power of two by
c     repeatedly dividing by 2. Returns 0 if `in` is a power of two
c     (including 1 and 2), 1 if `in > 2` has an odd factor, and -1 if
c     `in < 1`.
      function power_of_2(in)

        implicit none
#include "fortran_types.def"

        integer(kind=4) power_of_2
        integer(kind=4) in, n, m

        if( in .lt. 1 ) then
          power_of_2 = -1
          return
        end if

        if( in .eq. 1 ) then
          power_of_2 = 0
          return
        end if

        if( in .eq. 2 ) then
          power_of_2 = 0
          return
        end if

        if( in .gt. 2 ) then

          power_of_2 = -1
          n = in

          do while (.true.)
c           Divide out factors of 2 until reaching 2 or an odd remainder.
            if( n .gt. 2 ) then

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
