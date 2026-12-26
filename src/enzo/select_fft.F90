#include "fortran.def"

! Purpose: Central Fortran dispatcher for in-place 1D, 2D, and 3D complex-to-complex
! FFTs called from Enzo's FastFourierTransformPrepareComplex driver.
!
! Inputs/Outputs: `x(dim1, dim2, dim3)` holds CMPLX_PREC data transformed in place;
! `rank` selects 1D, 2D, or 3D execution; `dir` selects transform sign/normalization
! (-1 forward unnormalized, +1 inverse scaled by 1/prod(dims) under stride-1
! wrappers; callers typically pass dir_inv = -direction).
!
! Algorithm:
!   Step 1: Select dispatch mode (`method`: 1 = native multi-D, 2 = stride-1 wrapper)
!     and backend (`choice`) from compile-time macros (SP2, CRAYX1, ALTIX, XT3, MKL);
!     currently `method = 2` is forced and defaults to "s90" (singleton::fftn), while
!     XT3 and MKL override to "ffte".
!   Step 2: Dispatch 3D transform via native 3D routine or wrapper3d + 1D callback.
!   Step 3: Dispatch 2D transform via native 2D routine or wrapper2d + 1D callback.
!   Step 4: Dispatch 1D transform via native 1D routine or wrapper1d + 1D callback.
!
! Parallelism: Thread safety and OpenMP pencil parallelization are delegated to the
! selected wrapper*d / backend routine; this dispatcher holds no mutable global state.
      subroutine fortfft(x, rank, dim1, dim2, dim3, dir)

        use, intrinsic :: iso_fortran_env, only: real64
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, dim1, dim2, dim3, dir
        CMPLX_PREC, intent(inout) :: x(dim1, dim2, dim3)

        integer(kind=4) :: method

        character(len=8) :: choice

        real(kind=real64) :: t0, t1, t2, wall_clock

        external :: cray_st1
        external :: acml_st1
        external :: ffte_st1
        external :: mkl_st1
        external :: ibm_st1
        external :: sgi_st1
        external :: s90_st1
        external :: s66_st1
        external :: nr_st1

!     t0 = wall_clock()
!     t1 = wall_clock()

!     Step 1: Choose FFT dispatch method and backend from compile-time macros.
        method = 2  ! FFT method
        !  1 = 1D, 2D & 3D explicit calls
        !  2 = 1D stride-1 FFT with wrappers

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
!       choice = "acml"
          choice = "ffte"
#define GOT_FFT_2
#endif

#ifdef MKL
!       choice = "mkl"
          choice = "ffte"
#define GOT_FFT_2
#endif

        end if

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

!     Step 2: Dispatch 3D transform (native multi-D call or stride-1 wrapper3d).
        if (rank == 3) then

          if (method == 1) then

            select case (choice)

            case default
!             write(0,'("No native 3D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
!             write(0,'("Cray X1 3D FFT")')
              call cray_3d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
!             write(0,'("IBM ESSL 3D FFT")')
              call ibm_3d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
!             write(0,'("Numerical Recipes 3D FFT - power of 2 only")')
              call nr_3d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          if (method == 2) then

            select case (choice)

            case default
!             write(0,'("3D Stride 1 call to S90 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
!             write(0,'("3D Stride 1 call to IBM ESSL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
!             write(0,'("3D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
!             write(0,'("3D Stride 1 call to ACML FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
!             write(0,'("3D Stride 1 call to MKL FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
!             write(0,'("3D Stride 1 call to FFTE")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
!             write(0,'("3D Stride 1 call to S90 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
!             write(0,'("3D Stride 1 call to S66 FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
!             write(0,'("3D Stride 1 call to Numerical Recipes FFT")')
              call wrapper3d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

!     Step 3: Dispatch 2D transform (native multi-D call or stride-1 wrapper2d).
        if (rank == 2) then

          if (method == 1) then

            select case (choice)

            case default
!             write(0,'("No native 2D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
!             write(0,'("Cray X1 2D FFT")')
              call cray_2d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
!             write(0,'("IBM ESSL 2D FFT")')
              call ibm_2d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
!             write(0,'("Numerical Recipes 2D FFT - power of 2 only")')
              call nr_2d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          if (method == 2) then

            select case (choice)

            case default
!             write(0,'("2D Stride 1 call to S90 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
!             write(0,'("2D Stride 1 call to IBM ESSL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
!             write(0,'("2D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
!             write(0,'("2D Stride 1 call to ACML FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
!             write(0,'("2D Stride 1 call to MKL FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
!             write(0,'("2D Stride 1 call to FFTE")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
!             write(0,'("2D Stride 1 call to S90 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
!             write(0,'("2D Stride 1 call to S66 FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
!             write(0,'("2D Stride 1 call to Numerical Recipes FFT")')
              call wrapper2d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

!     Step 4: Dispatch 1D transform (native multi-D call or stride-1 wrapper1d).
        if (rank == 1) then

          if (method == 1) then

            select case (choice)

            case default
!             write(0,'("No native 1D FFT - calling stride 1 FFT")')
              method = 2

            case ("crayx1")
!             write(0,'("Cray X1 1D FFT")')
              call cray_1d(x, rank, dim1, dim2, dim3, dir)

            case ("power")
!             write(0,'("IBM ESSL 1D FFT")')
              call ibm_1d(x, rank, dim1, dim2, dim3, dir)

            case ("nr")
!             write(0,'("Numerical Recipes 1D FFT - power of 2 only")')
              call nr_1d(x, rank, dim1, dim2, dim3, dir)

            end select

          end if

          if (method == 2) then

            select case (choice)

            case default
!             write(0,'("1D Stride 1 call to S90 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("power")
!             write(0,'("1D Stride 1 call to IBM ESSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, ibm_st1)

            case ("altix")
!             write(0,'("1D Stride 1 call to ALTIX SCSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, sgi_st1)

            case ("acml")
!             write(0,'("1D Stride 1 call to ACML SCSL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, acml_st1)

            case ("mkl")
!             write(0,'("1D Stride 1 call to MKL FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, mkl_st1)

            case ("ffte")
!             write(0,'("1D Stride 1 call to FFTE")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, ffte_st1)

            case ("s90")
!             write(0,'("1D Stride 1 call to S90 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s90_st1)

            case ("s66")
!             write(0,'("1D Stride 1 call to S66 FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, s66_st1)

            case ("nr")
!             write(0,'("1D Stride 1 call to Numerical Recipes FFT")')
              call wrapper1d(x, rank, dim1, dim2, dim3, dir, nr_st1)

            end select

          end if

        end if

!     t2 = wall_clock()

!     write(0,'("FFT time = ",f10.6)') t2-t1

      end subroutine fortfft
