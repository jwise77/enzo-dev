#include "../enzo/fortran.def"

! Purpose:
!   Dispatches in-place 1D, 2D, or 3D complex-to-complex FFTs for inits to either
!   a native multidimensional library routine or a 1D stride-1 backend wrapped by
!   wrapper1d/wrapper2d/wrapper3d.
!
! Interface & Sign Convention:
!   x(dim1, dim2, dim3) is transformed in place using the first rank active
!   dimensions (rank in {1, 2, 3}). dir = -1 selects the unscaled forward
!   transform and dir = +1 selects the inverse transform scaled by 1/N per
!   dimension; C++ callers (e.g., FastFourierTransformPrepareComplex) negate
!   their +1/-1 direction flag before invoking fortfft.
!
! Algorithm Steps:
!   Step 1: Record start wall-clock times (t0 is currently unused; t2 - t1 is
!           printed) and declare external 1D stride-1 backend entry points.
!   Step 2: Select dispatch mode (method = 1 native multidimensional, method = 2
!           1D stride-1 via wrapper*d) and backend choice from build macros
!           (SP2, ALTIX, CRAYX1, XT3, MKL), defaulting to method = 2 and "s90".
!   Step 3: Dispatch the active rank (3, 2, or 1) to the chosen backend; an
!           unrecognized choice under method = 1 falls through to method = 2.
!   Step 4: Print elapsed FFT wall-clock time (t2 - t1) to error_unit.
!
! Execution & Notes:
!   Serial host-only inits utility (no MPI, OpenMP, or GPU offload). Because
!   method is set to 2 unconditionally and no build macro selects "nr",
!   "ffte", or "s66", reaching those cases requires editing choice.
      subroutine fortfft(x, rank, dim1, dim2, dim3, dir)

        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4), intent(in) :: rank, dim1, dim2, dim3, dir
        CMPLX_PREC, intent(inout) :: x(dim1, dim2, dim3)

        integer(kind=4) :: method

        character(len=8) :: choice

        real(kind=real64) :: t0, t1, t2, wall_clock

!      external :: cray_st1
        external :: acml_st1
        external :: ffte_st1
        external :: mkl_st1
        external :: ibm_st1
        external :: sgi_st1
        external :: s90_st1
        external :: s66_st1
        external :: nr_st1

        ! Step 1: Capture start wall-clock timestamps before backend selection.
        t0 = wall_clock()
        t1 = wall_clock()

        ! Step 2: Select dispatch mode (1 = explicit 1D/2D/3D native calls,
        ! 2 = 1D stride-1 FFT via wrapper*d) and compile-time backend choice.
        method = 2

        if (method == 1) then

#ifdef SP2
          choice = "power"
#define GOT_FFT_1
#endif

#ifdef CRAYX1
          choice = "crayx1"
#define GOT_FFT_1
#endif

        end if

        ! Stride-1 backend selection; last matching platform macro wins.
        if (method == 2) then

#ifdef SP2
          choice = "power"
#define GOT_FFT_2
#endif

#ifdef ALTIX
          choice = "altix"
#define GOT_FFT_2
#endif

#ifdef CRAYX1
          choice = "crayx1"
#define GOT_FFT_2
#endif

#ifdef XT3
          choice = "acml"
#define GOT_FFT_2
#endif

#ifdef MKL
          choice = "mkl"
#define GOT_FFT_2
#endif

        end if

        ! Fall back to stride-1 S90 when no platform macro sets a backend.
#ifndef GOT_FFT_1
        method = 2
#endif

#ifndef GOT_FFT_2
        choice = "s90"
#endif

!     method = 2
!     choice = "s90"
!     choice = "s66"
!     choice = "ffte"

        ! Step 3: Dispatch rank-3 transforms in place over (dim1, dim2, dim3).
        if (rank == 3) then

          ! Native 3D backend path; unknown choice falls through to method = 2.
          if (method == 1) then

            select case (choice)

            case default
              write (error_unit, '("No native 3D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
              write (error_unit, '("Cray X1 3D FFT")')
              call cray_3d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
              write (error_unit, '("IBM ESSL 3D FFT")')
              call ibm_3d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
              write (error_unit, '("Numerical Recipes 3D FFT - power of 2 only")')
              call nr_3d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          ! Stride-1 3D path via wrapper3d; unknown choice defaults to s90_st1.
          if (method == 2) then

            select case (choice)

            case default
              write (error_unit, '("3D Stride 1 call to S90 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
              write (error_unit, '("3D Stride 1 call to IBM ESSL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
              write (error_unit, '("3D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
              write (error_unit, '("3D Stride 1 call to ACML FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
              write (error_unit, '("3D Stride 1 call to MKL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
              write (error_unit, '("3D Stride 1 call to FFTE")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
              write (error_unit, '("3D Stride 1 call to S90 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
              write (error_unit, '("3D Stride 1 call to S66 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
              write (error_unit, '("3D Stride 1 call to Numerical Recipes FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

        ! Dispatch rank-2 transforms in place over (dim1, dim2).
        if (rank == 2) then

          ! Native 2D backend path; unknown choice falls through to method = 2.
          if (method == 1) then

            select case (choice)

            case default
              write (error_unit, '("No native 2D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
              write (error_unit, '("Cray X1 2D FFT")')
              call cray_2d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
              write (error_unit, '("IBM ESSL 2D FFT")')
              call ibm_2d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
              write (error_unit, '("Numerical Recipes 2D FFT - power of 2 only")')
              call nr_2d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          ! Stride-1 2D path via wrapper2d; unknown choice defaults to s90_st1.
          if (method == 2) then

            select case (choice)

            case default
              write (error_unit, '("2D Stride 1 call to S90 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
              write (error_unit, '("2D Stride 1 call to IBM ESSL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
              write (error_unit, '("2D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
              write (error_unit, '("2D Stride 1 call to ACML FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
              write (error_unit, '("2D Stride 1 call to MKL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
              write (error_unit, '("2D Stride 1 call to FFTE")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
              write (error_unit, '("2D Stride 1 call to S90 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
              write (error_unit, '("2D Stride 1 call to S66 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
              write (error_unit, '("2D Stride 1 call to Numerical Recipes FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

        ! Dispatch rank-1 transforms in place over (dim1).
        if (rank == 1) then

          ! Native 1D backend path; unknown choice falls through to method = 2.
          if (method == 1) then

            select case (choice)

            case default
              write (error_unit, '("No native 1D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
              write (error_unit, '("Cray X1 1D FFT")')
              call cray_1d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
              write (error_unit, '("IBM ESSL 1D FFT")')
              call ibm_1d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
              write (error_unit, '("Numerical Recipes 1D FFT - power of 2 only")')
              call nr_1d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          ! Stride-1 1D path via wrapper1d; unknown choice defaults to s90_st1.
          if (method == 2) then

            select case (choice)

            case default
              write (error_unit, '("1D Stride 1 call to S90 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
              write (error_unit, '("1D Stride 1 call to IBM ESSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
              write (error_unit, '("1D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
              write (error_unit, '("1D Stride 1 call to ACML SCSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
              write (error_unit, '("1D Stride 1 call to MKL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
              write (error_unit, '("1D Stride 1 call to FFTE")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
              write (error_unit, '("1D Stride 1 call to S90 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
              write (error_unit, '("1D Stride 1 call to S66 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
              write (error_unit, '("1D Stride 1 call to Numerical Recipes FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

        ! Step 4: Report elapsed FFT wall-clock time (t2 - t1; t0 is unused).
        t2 = wall_clock()

        write (error_unit, '("FFT time = ",f10.6)') t2 - t1

      end subroutine fortfft
