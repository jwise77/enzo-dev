#include "fortran.def"
      function power_of_2(in)

        implicit none
#include "fortran_types.def"

        INTG_PREC power_of_2
        INTG_PREC in, n, m

        if( in .lt. 1_IKIND ) then
          power_of_2 = -1_IKIND
          return
        end if

        if( in .eq. 1_IKIND ) then
          power_of_2 = 0_IKIND
          return
        end if

        if( in .eq. 2_IKIND ) then
          power_of_2 = 0_IKIND
          return
        end if

        if( in .gt. 2_IKIND ) then

          power_of_2 = -1_IKIND
          n = in

          do while (.true.)

            if( n .gt. 2_IKIND ) then

              m = mod(n, 2_IKIND)

              if ( m .ne. 0_IKIND ) then
                power_of_2 = 1_IKIND
                return
              end if

              n = n/2_IKIND

            else

              power_of_2 = 0_IKIND
              return

            end if

          end do

        end if

        return

      end
