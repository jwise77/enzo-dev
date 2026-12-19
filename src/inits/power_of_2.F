#include "../enzo/fortran.def"
      function power_of_2(in)

!     Check for power-of-2 dimension for NR FFT

!     Written by: Robert Harkness
!     Date:       November, 2003

        implicit none
#include "../enzo/fortran_types.def"

        INTG_PREC power_of_2
        INTG_PREC in, n, m

        if( in < 1_IKIND ) then
          power_of_2 = -1_IKIND
          return
        end if

        if( in == 1_IKIND ) then
          power_of_2 = 0_IKIND
          return
        end if

        if( in == 2_IKIND ) then
          power_of_2 = 0_IKIND
          return
        end if

        if( in > 2_IKIND ) then

          power_of_2 = -1_IKIND
          n = in

          do

            if( n > 2_IKIND ) then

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
