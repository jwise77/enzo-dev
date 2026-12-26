#include "../enzo/fortran.def"
!=======================================================================
!//////////////////////  SUBROUTINE MAKE_FIELD  \\\\\\\\\\\\\\\\\\\\\\\\

      subroutine make_field_kpreserving(field, nx, ny, nz,
     &                      in, jn, kn, itype, iseed, box,
     &                      PSTable, PSMin, PSStep, kfcutoff, irangen)

!  COMPUTES RANDOM GAUSSIAN FIELD FROM SPECIFIED POWER SPECTRUM
!
!  written by: Greg Bryan
!  date:       June, 1997
!  modified:   Robert Harkness
!  date:       November, 2003
!
!  PURPOSE:
!
!  INPUTS:
!        i,j,kn      = real dimensions of green
!        nx,ny,nz    = active dimensions of green
!        itype       = field type (0 - density, 1/2/3 - x/y/z displacement)
!        iseed       = random number seed (negative)
!        box         = size
!        PSTable     = Table of precomputed PS values
!        PSMin       = minimum x value in PSTable
!        PSStep      = x step in PSTable
!        kfcutoff    = high k filter (sharp) in units of the fundamental
!        irangen     = random number generator (0=drand48, 1=ran1)
!
!  Outputs:
!        field       = gaussian random field
!
!  LOCALS:
!        num_dim     = number of dimensions to be used for force law
!        nx,y,zmid   = midpoint (+1) of the grid in each axis
!        nx,y,zd2    = number of grid points divided by 2 for each axis

        implicit NONE
#include "../enzo/fortran_types.def"

!     Arguments

        integer(kind=4) :: in, jn, kn, nx, ny, nz,
     &             itype, iseed, kfcutoff, irangen
        R_PREC ::    field(in, jn, kn), box,
     &             PSMin, PSStep, PSTable(1)

!     Locals

        integer(kind=4) :: i, ix, iy, j, jy, jz, n, nmax, ny1, nz1
        R_PREC ::    twopi, kcutoffsq, dk
        CMPLX_PREC :: z

        integer(kind=4) :: long_seed

!     Set constants

        twopi  = 8.0_RKIND*atan(1.0_RKIND)
        dk     = twopi/box
        kcutoffsq = 1.e30_RKIND
        if (kfcutoff .gt. 0) kcutoffsq = (kfcutoff*dk)**2

!     Initialize random # generator with random seed

        long_seed = iseed
        call enzo_seed(long_seed, irangen)
!     Loop over k-box sizes, so that we fill k-space from low-k outwards

        nmax = max(nx, max(ny, nz))/2
        do n=1,nmax

          do i=-n+1, n
            do j=-n+1, n

!              1) +i plane

              if (n .le. nx/2 .and.
     &            i .ge. -ny/2+1 .and. i .le. ny/2 .and.
     &            j .ge. -nz/2+1 .and. j .le. nz/2) then

                iy = mod(i+ny,ny)+1
                jz = mod(j+nz,nz)+1

                call processk(n,i,j, dk, PSMin, PSStep, PSTable,
     &                        itype, z, kcutoffsq, box, irangen)

                field((n+1)*2-1,iy,jz) = REAL(z,RKIND)
                field((n+1)*2  ,iy,jz) = aimag(z)

              endif

!              2) +j and -j plane
!                 (the i .ne. n is to avoid overlapping with (1))

              if (i .ge. 0 .and. i .ne. n .and.
     &            i .le. nx/2 .and. n .le. ny/2 .and.
     &            j .ge. -nz/2+1 .and. j .le. nz/2) then

                ix  = mod(i+nx,nx)+1
                ny1 = mod(1-n+ny,ny)+1
                jz  = mod(j+nz,nz)+1

                call processk(i,n,j, dk, PSMin, PSStep, PSTable,
     &                        itype, z, kcutoffsq, box, irangen)

                field(ix*2-1,n+1,jz) = REAL(z,RKIND)
                field(ix*2  ,n+1,jz) = aimag(z)

                call processk(i,1-n,j, dk, PSMin, PSStep,
     &               PSTable, itype, z, kcutoffsq, box, irangen)

                field(ix*2-1,ny1,jz) = REAL(z,RKIND)
                field(ix*2  ,ny1,jz) = aimag(z)

              endif

!              3) +k and -k plane
!                 (the logic involving j is to avoid overlapping with (2))

              if (i .ge. 0 .and. i .ne. n .and.
     &            j .ne. -n+1 .and. j .ne. n .and.
     &            i .le. nx/2 .and. n .le. nz/2 .and.
     &            j .ge. -ny/2+1 .and. j .le. ny/2) then

                ix  = mod(i+nx,nx)+1
                jy  = mod(j+ny,ny)+1
                nz1 = mod(1-n+nz,nz)+1

                call processk(i,j,n, dk, PSMin, PSStep, PSTable,
     &                        itype, z, kcutoffsq, box, irangen)

                field(ix*2-1,jy,n+1) = REAL(z,RKIND)
                field(ix*2  ,jy,n+1) = aimag(z)

                call processk(i,j,1-n, dk, PSMin, PSStep,
     &               PSTable, itype, z, kcutoffsq, box, irangen)

                field(ix*2-1,jy,nz1) = REAL(z,RKIND)
                field(ix*2  ,jy,nz1) = aimag(z)

              endif

            enddo
          enddo

        enddo

        do i=1, in
          do j=1, jn
            do n=1, kn
              field(i,j,n) = field(i,j,n) * REAL(nx*ny*nz,RKIND)
            enddo
          enddo
        enddo

!     Clear the zero wavenumber position

        field(1,1,1) = 0.0_RKIND
        field(2,1,1) = 0.0_RKIND

!     Adjust the field to satisfy the conjugate relations that
!     are implied by a zero imaginary part.

        call adjfft(field, nx, ny, nz, in, jn)

        return
      end


!===================================================================
!     Sample one k-space mode (i, j, k) from the tabulated power spectrum
!     PSTable (log-k grid starting at PSMin with spacing PSStep) and apply a
!     sharp high-k cutoff kcutoffsq (dk^2 units). Inputs: integer wavevector
!     (i,j,k), fundamental wavenumber dk=2*pi/box, box size, RNG selector
!     irangen (0=drand48, 1=ran1), and itype (0=density; 1..3=Zel'dovich
!     displacement converted to box fraction via i*k_dir/(k^2*box)).
!     Output: complex mode amplitude z (CMPLX_PREC).
      subroutine processk(i, j, k, dk, PSMin, PSStep, PSTable,
     &                    itype, z, kcutoffsq, box, irangen)

        implicit none
#include "../enzo/fortran_types.def"

!     Parameter

        R_PREC, parameter :: twopi = 2._RKIND*3.14159265358979324_RKIND

!     Arguments

        integer(kind=4) :: i, j, k, itype, irangen
        R_PREC ::    dk, PSMin, PSStep, PSTable(*)
        R_PREC ::    kcutoffsq, box
        CMPLX_PREC :: z

!     Locals

        integer(kind=4) :: index
        R_PREC :: psval, kdir, klog, ang, amp, kmodsq
        R_PREC :: ranf_min

!     External function

        R_PREC :: enzo_ranf

!     Define table lookup function

        R_PREC ::    Table1, Table2, Step, Min, Tablex, TableLookUp
        integer(kind=4) :: Tablei

        TableLookUp(Table1, Table2, Step, Min, Tablei, Tablex) =
     &              Table1 + (Tablex - REAL(Tablei-1,RKIND)*Step - Min)
     &              / Step * (Table2 - Table1)


        kmodsq = max(i**2 + j**2 + k**2, 1)*dk**2
        klog   = 0.5_RKIND*log(kmodsq)
        index = int((klog - PSMin)/PSStep,4)
        psval = TableLookUp(PSTable(index), PSTable(index+1),
     &                      PSStep, PSMin, index, klog)
        psval = psval * dk**3

        if (kmodsq .gt. kcutoffsq) psval = 0.0_RKIND

!     Generate a complex number with random phase and amplitude
!     Gaussian distributed with a mean of sqrt(psval) with the
!     Box-Muller method.  Note we have supressed a factor of
!     sqrt(2) since we must also divide by this factor to account
!     for the dreary fact that we are really generating two random
!     fields (if we were doing a complex-to-complex transform
!     this would show up when we discarded the perfectly
!     good imaginary component of the transformed field).  whew.

        ranf_min = 1.e-37_RKIND

        ang = twopi*enzo_ranf(irangen)
        amp = sqrt(-log(max(enzo_ranf(irangen),ranf_min)) * psval)
        z   = cmplx(cos(ang), sin(ang), RKIND) * amp

!     Process this on the basis of itype:
!      0)   density field - just leave it be.
!      1-3) displacement field - multiply by vec(k)/k^2
!           (and then convert from Mpc to fraction of box).

        if (itype .ne. 0) then
          kdir = 0._RKIND
          if (itype .eq. 1) kdir = REAL(i,RKIND)*dk
          if (itype .eq. 2) kdir = REAL(j,RKIND)*dk
          if (itype .eq. 3) kdir = REAL(k,RKIND)*dk
          z = z * cmplx(0._RKIND,1._RKIND) * kdir / (kmodsq * box)
        endif

        return
      end
