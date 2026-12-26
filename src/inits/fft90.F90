#include "../enzo/fortran.def"
module singleton
  !-----------------------------------------------------------------------------
  ! Multivariate Fast Fourier Transform
  !
  ! Fortran 90 Implementation of Singleton's mixed-radix algorithm,
  ! RC Singleton, Stanford Research Institute, Sept. 1968.
  !
  ! Adapted from fftn.c, translated from Fortran 66 to C by Mark Olesen and
  ! John Beale.
  !
  ! Fourier transforms can be computed either in place, using assumed size
  ! arguments, or by generic function, using assumed shape arguments.
  !
  !
  ! Public:
  !
  !   fftkind                              kind parameter of COMPLEX arguments
  !                                        and function results.
  !
  !   fft(array, dim, inv, stat)           generic transform function
  !    COMPLEX(fftkind), DIMENSION(:,...,:), INTENT(IN)           :: array
  !    INTEGER(fftkind), DIMENSION(:),       INTENT(IN),  OPTIONAL:: dim
  !    LOGICAL,                              INTENT(IN),  OPTIONAL:: inv
  !    INTEGER(fftkind),                     INTENT(OUT), OPTIONAL:: stat
  !
  !   fftn(array, shape, dim, inv, stat)   in place transform subroutine
  !    COMPLEX(fftkind), DIMENSION(*), INTENT(INOUT)        :: array
  !    INTEGER(fftkind), DIMENSION(:), INTENT(IN)           :: shape
  !    INTEGER(fftkind), DIMENSION(:), INTENT(IN),  OPTIONAL:: dim
  !    LOGICAL,                        INTENT(IN),  OPTIONAL:: inv
  !    INTEGER(fftkind),               INTENT(OUT), OPTIONAL:: stat
  !
  !
  ! Formal Parameters:
  !
  !   array    The COMPLEX array to be transformed. array can be of arbitrary
  !            rank (i.e. up to seven).
  !
  !   shape    With subroutine fftn, the shape of the array to be transformed
  !            has to be passed separately, since fftradix - the internal trans-
  !            formation routine - will treat array always as one dimensional.
  !            The product of elements in shape must be the number of
  !            elements in array.
  !            Although passing array with assumed shape would have been nicer,
  !            I prefered assumed size in order to prevent the compiler from
  !            using a copy-in-copy-out mechanism. That would generally be
  !            necessary with fftn passing array to fftradix and with fftn
  !            being prepared for accepting non consecutive array sections.
  !            Using assumed size, it's up to the user to pass an array argu-
  !            ment, that can be addressed as continous one dimensional array
  !            without copying. Otherwise, transformation will not really be
  !            performed in place.
  !            On the other hand, since the rank of array and the size of
  !            shape needn't match, fftn is appropriate for handling more than
  !            seven dimensions.
  !            As far as function fft is concerned all this doesn't matter,
  !            because the argument will be copied anyway. Thus no extra
  !            shape argument is needed for fft.
  !
  ! Optional Parameters:
  !
  !   dim      One dimensional integer array, containing the dimensions to be
  !            transformed. Default is (/1,...,N/) with N being the rank of
  !            array, i.e. complete transform. dim can restrict transformation
  !            to a subset of available dimensions. Its size must not exceed the
  !            rank of array or the size of shape respectivly.
  !
  !   inv      If .true., inverse transformation will be performed. Default is
  !            .false., i.e. forward transformation.
  !
  !   stat     If present, a system dependent nonzero status value will be
  !            returned in stat, if allocation of temporary storage failed.
  !
  !
  ! Scaling:
  !
  !   Transformation results will always be scaled by the square root of the
  !   product of sizes of each dimension in dim. (See examples below)
  !
  !
  ! Examples:
  !
  !   Let A be a L*M*N three dimensional COMPLEX array. Then
  !
  !     result = fft(A)
  !
  !   will produce a three dimensional transform, scaled by sqrt(L*M*N), while
  !
  !     call fftn(A, SHAPE(A))
  !
  !   will do the same in place.
  !
  !     result = fft(A, dim=(/1,3/))
  !
  !   will transform with respect to the first and the third dimension, scaled
  !   by sqrt(L*N).
  !
  !     result = fft(fft(A), inv=.true.)
  !
  !   should (approximately) reproduce A.
  !   With B having the same shape as A
  !
  !     result = fft(fft(A) * CONJG(fft(B)), inv=.true.)
  !
  !   will correlate A and B.
  !
  !
  ! Remarks:
  !
  !   Following changes have been introduced with respect to fftn.c:
  !   - COMPLEX arguments and results are of type COMPLEX, rather than
  !     real an imaginary part separately.
  !   - increment parameter (magnitude of isign) has been dropped,
  !     inc is always one, direction of transform is given by inv.
  !   - maxf and maxp have been dropped. The amount of temporary storage
  !     needed is determined by the fftradix routine. Both fftn and fft
  !     can handle any size of array. (Maybe they take a lot of time and
  !     memory, but they will do it)
  !
  !   Redesigning fftradix in a way, that it handles assumed shape arrays
  !   would have been desirable. However, I found it rather hard to do this
  !   in an efficient way. Problems were:
  !   - to prevent stride multiplications when indexing arrays. At least our
  !     compiler was not clever enough to discover that in fact additions
  !     would do the job as well. On the other hand, I haven't been clever
  !     enough to find an implementation using array operations.
  !   - fftradix is rather large and different versions would be necessaray
  !     for each possible rank of array.
  !   Consequently, in place transformation still needs the argument stored
  !   in a consecutive bunch of memory and can't be performed on array
  !   sections like A(100:199:-3, 50:1020). Calling fftn with such sections
  !   will most probably imply copy-in-copy-out. However, the function fft
  !   works with everything it gets and should be convenient to use.
  !
  ! Michael Steffens, 09.12.96, <Michael.Steffens@mbox.muk.uni-hannover.de>
  !-----------------------------------------------------------------------------
  implicit none
#include "../enzo/fortran_types.def"

  private
  public :: fft, fftn, fftkind, fftintk, fftlogk

  integer, parameter :: fftkind = RKIND  !--- adjust here for other precisions
  integer, parameter :: fftintk = 4  !--- adjust here for other precisions
  integer, parameter :: fftlogk = 4  !--- adjust here for other precisions

  real(fftkind), parameter :: sin60 = 0.86602540378443865_fftkind
  real(fftkind), parameter :: cos72 = 0.30901699437494742_fftkind
  real(fftkind), parameter :: sin72 = 0.95105651629515357_fftkind
  real(fftkind), parameter :: pi = 3.14159265358979323_fftkind

  interface fft
    module procedure fft1d
    module procedure fft2d
    module procedure fft3d
    module procedure fft4d
    module procedure fft5d
    module procedure fft6d
    module procedure fft7d
  end interface

contains

  ! Generic 1D wrapper returning a copy transformed by fftn (unitary scaling).
  ! Note: optional dim is currently ignored and omitted from the fftn call.
  function fft1d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension(size(array, 1)) :: ft
    !--- local arrays
    integer(fftintk), dimension(1) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, inv=inv, stat=stat)

  end function fft1d

  ! Generic 2D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft2d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension(size(array, 1), size(array, 2)) :: ft
    !--- local arrays
    integer(fftintk), dimension(2) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft2d

  ! Generic 3D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft3d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), &
      dimension(size(array, 1), size(array, 2), size(array, 3)) :: ft
    !--- local arrays
    integer(fftintk), dimension(3) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft3d

  ! Generic 4D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft4d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :, :, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension( &
      size(array, 1), size(array, 2), size(array, 3), size(array, 4)) :: ft
    !--- local arrays
    integer(fftintk), dimension(4) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft4d

  ! Generic 5D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft5d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :, :, :, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension( &
      size(array, 1), size(array, 2), size(array, 3), size(array, 4), &
      size(array, 5)) :: ft
    !--- local arrays
    integer(fftintk), dimension(5) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft5d

  ! Generic 6D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft6d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :, :, :, :, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension( &
      size(array, 1), size(array, 2), size(array, 3), size(array, 4), &
      size(array, 5), size(array, 6)) :: ft
    !--- local arrays
    integer(fftintk), dimension(6) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft6d

  ! Generic 7D wrapper copying array and calling fftn with unitary scaling.
  ! Optional dim selects axes; inv selects inverse; stat reports alloc errors.
  function fft7d(array, dim, inv, stat) result(ft)
    !--- formal parameters
    complex(fftkind), dimension(:, :, :, :, :, :, :), intent(in) :: array
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- intrinsics used
    intrinsic SIZE, SHAPE
    !--- function result
    complex(fftkind), dimension( &
      size(array, 1), size(array, 2), size(array, 3), size(array, 4), &
      size(array, 5), size(array, 6), size(array, 7)) :: ft
    !--- local arrays
    integer(fftintk), dimension(7) :: arrshape

    ft = array
    arrshape = shape(array)
    call fftn(ft, arrshape, dim, inv, stat)

  end function fft7d

  ! In-place multivariate complex FFT using Singleton's mixed-radix algorithm.
  ! Inputs: contiguous array(*), full logical shape(:), optional axis subset
  ! dim(:), inverse flag inv (default .false.), optional allocation status stat.
  ! Output: array scaled by 1/sqrt(product(shape(d))) along transformed axes;
  ! serial host routine (no copy-in-copy-out only if array is contiguous).
  subroutine fftn(array, shape, dim, inv, stat)
    !--- formal parameters
    complex(fftkind), dimension(*), intent(inout) :: array
    integer(fftintk), dimension(:), intent(in) :: shape
    integer(fftintk), dimension(:), intent(in), optional :: dim
    logical(fftlogk), intent(in), optional :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- local arrays
    integer(fftintk), dimension(size(shape)) :: d
    !--- local scalars
    logical(fftlogk) :: inverse
    integer(fftintk) :: i, ndim, ntotal
    real(fftkind) :: scale
    !--- intrinsics used
    intrinsic PRESENT, MIN, PRODUCT, SIZE, SQRT

    !--- optional parameter settings
    if (present(inv)) then
      inverse = inv
    else
      inverse = .false.
    end if
    if (present(dim)) then
      ndim = min(size(dim), size(d))
      d(1:ndim) = dim(1:ndim)
    else
      ndim = size(d)
      d = [(i, i=1, size(d))]
    end if

    ntotal = product(shape)
    scale = sqrt(1.0_fftkind/product(shape(d(1:ndim))))
    do i = 1, ntotal
      array(i) = array(i)*scale
    end do
    do i = 1, ndim
      call fftradix(array, ntotal, shape(d(i)), product(shape(1:d(i))), &
                    inverse, stat)
      if (present(stat)) then
        if (stat /= 0) return
      end if
    end do

  end subroutine fftn

  ! Purpose:
  !   Execute one 1D mixed-radix Singleton FFT pass along a single axis of a
  !   contiguous flattened multidimensional complex array in place.
  !
  ! Algorithm and reference:
  !   R. C. Singleton (1968), Stanford Research Institute mixed-radix FFT with
  !   dynamic temporary storage (adapted from Mark Olesen and John Beale's C
  !   translation). Supports arbitrary prime factors using specialized kernels
  !   for 2, 3, 4, and 5 plus a general odd-factor DFT using sine/cosine tables.
  !
  ! Algorithm steps:
  !   Step 1: Set exponential sign constants (inv) and stride geometry (nt, ns, jc).
  !   Step 2: Factorize npass into symmetric square factors and square-free core.
  !   Step 3: Size and allocate scratch arrays (ctmp, sine, cosine, perm).
  !   Step 4: Run butterfly transform passes and two-stage in-place permutation.
  !
  ! Preconditions:
  !   array(1:ntotal) must be contiguous host memory; nspan/npass gives the
  !   element stride along the active axis. Serial execution; propagates
  !   allocation failures via stat when present.
  subroutine fftradix(array, ntotal, npass, nspan, inv, stat)
    !--- formal parameters
    integer(fftintk), intent(in) :: ntotal, npass, nspan
    complex(fftkind), dimension(*), intent(inout) :: array
    logical(fftlogk), intent(in) :: inv
    integer(fftintk), intent(out), optional :: stat
    !--- local arrays
    integer(fftintk), dimension(bit_size(0)) :: factor
    complex(fftkind), dimension(:), allocatable :: ctmp
    real(fftkind), dimension(:), allocatable :: sine, cosine
    integer(fftintk), dimension(:), allocatable :: perm
    !--- local scalars
    integer(fftintk) :: ii, kspan, ispan
    integer(fftintk) :: j, jc, jf, jj, k, k1, k2, k3, k4, kk, kt, nn, ns, nt
    integer(fftintk) :: maxfactor, nfactor, nperm
    character(len=256) :: alloc_errmsg
    real(fftkind) :: s60, c72, s72, pi2
    real(fftkind) :: radf
    real(fftkind) :: c1, c2, c3, cd, ak
    real(fftkind) :: s1, s2, s3, sd
    complex(fftkind) :: cc, cj, ck, cjp, cjm, ckp, ckm
    !--- intrinsics used
    intrinsic MAXVAL, MOD, PRESENT, ISHFT, BIT_SIZE, SIN, COS, &
      CMPLX, real, AIMAG

    ! Step 1: Set sign conventions for inverse/forward pass and stride geometry.
    if (npass <= 1) return

    c72 = cos72
    if (inv) then
      s72 = sin72
      s60 = sin60
      pi2 = pi
    else
      s72 = -sin72
      s60 = -sin60
      pi2 = -pi
    end if

    nt = ntotal
    ns = nspan
    kspan = ns

    nn = nt - 1
    jc = ns/npass
    radf = pi2*jc
    pi2 = pi2*2.0_fftkind  !-- use 2 PI from here on

    ! Step 2: Factorize npass into mirrored square factors and square-free core.
    call factorize

    maxfactor = maxval(factor(:nfactor))
    if (nfactor - ishft(kt, 1) > 0) then
      nperm = max(nfactor + 1, product(factor(kt + 1:nfactor - kt)) - 1)
    else
      nperm = nfactor + 1
    end if

    ! Step 3: Allocate workspace sized to maxfactor and permutation length nperm.
    ! Propagate allocation failures through stat when the caller provides it.
    if (present(stat)) then
      allocate (ctmp(maxfactor), stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      allocate (sine(maxfactor), stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      allocate (cosine(maxfactor), stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      ! Step 4: Execute butterfly stages and two-stage in-place permutation.
      call transform
      deallocate (sine, stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      deallocate (cosine, stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      allocate (perm(nperm), stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      call permute
      deallocate (perm, stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
      deallocate (ctmp, stat=stat, errmsg=alloc_errmsg)
      if (stat /= 0) return
    else
      allocate (ctmp(maxfactor), sine(maxfactor), cosine(maxfactor))
      call transform
      deallocate (sine, cosine)
      allocate (perm(nperm))
      call permute
      deallocate (perm, ctmp)
    end if

  contains

    ! Factorize host variable npass into factor(1:nfactor) with mirrored square
    ! factors (kt pairs) bracketing the square-free core so permute can reorder
    ! results in two stages. Reads npass; writes factor, nfactor, kt in host
    ! scope. Serial internal helper of fftradix.
    subroutine factorize
      nfactor = 0
      k = npass
      do while (mod(k, 16_fftintk) == 0)
        nfactor = nfactor + 1
        factor(nfactor) = 4
        k = k/16
      end do
      j = 3
      jj = 9
      do
        do while (mod(k, jj) == 0)
          nfactor = nfactor + 1
          factor(nfactor) = j
          k = k/jj
        end do
        j = j + 2
        jj = j*j
        if (jj > k) exit
      end do
      ! Extract remaining factors: place square factors before square-free core.
      if (k <= 4) then
        kt = nfactor
        factor(nfactor + 1) = k
        if (k /= 1) nfactor = nfactor + 1
      else
        if (k - ishft(k/4, 2) == 0) then
          nfactor = nfactor + 1
          factor(nfactor) = 2
          k = k/4
        end if
        kt = nfactor
        j = 2
        do
          if (mod(k, j) == 0) then
            nfactor = nfactor + 1
            factor(nfactor) = j
            k = k/j
          end if
          j = ishft((j + 1)/2, 1) + 1
          if (j > k) exit
        end do
      end if
      ! Mirror the kt square factors after the square-free core.
      if (kt > 0) then
        j = kt
        do
          nfactor = nfactor + 1
          factor(nfactor) = factor(j)
          j = j - 1
          if (j == 0) exit
        end do
      end if
    end subroutine factorize

    ! Purpose:
    !   Apply Singleton's decimation-in-frequency mixed-radix butterfly passes
    !   across factor(1:nfactor) on host array(1:nt) in place, advancing
    !   twiddle factors by trigonometric recurrence with norm renormalization.
    !
    ! Governing kernels:
    !   Uses specialized radix-2, radix-4, radix-3, and radix-5 butterflies
    !   plus a general odd-prime DFT kernel using precomputed half-angle
    !   cosine/sine tables cached for repeated factor jf.
    !
    ! Algorithm steps:
    !   Step 1: Compute base twiddle increment (sd, cd) and dispatch factor(ii).
    !   Step 2: Apply factor-2 or factor-4 butterflies (with fused twiddles).
    !   Step 3: Apply factor-3, factor-5, or general odd-prime butterflies.
    !   Step 4: Multiply odd-factor stages (except final) by twiddle rotations.
    !
    ! Residency and invariants:
    !   Serial internal helper sharing fftradix workspace (ctmp, sine, cosine);
    !   array must remain contiguous host memory of length ntotal.
    subroutine transform
      ii = 0
      jf = 0
      do
        ! Step 1: Compute base twiddle increment (sd, cd) for factor(ii).
        sd = radf/kspan
        cd = sin(sd)
        cd = 2.0_fftkind*cd*cd
        sd = sin(sd + sd)
        kk = 1
        ii = ii + 1

        ! Step 2: Apply radix-2 or radix-4 butterflies with fused twiddles.
        select case (factor(ii))
        case (2)
          !-- transform for factor of 2 (including rotation factor)
          kspan = kspan/2
          k1 = kspan + 2
          do
            do
              k2 = kk + kspan
              ck = array(k2)
              array(k2) = array(kk) - ck
              array(kk) = array(kk) + ck
              kk = k2 + kspan
              if (kk > nn) exit
            end do
            kk = kk - nn
            if (kk > jc) exit
          end do
          if (kk > kspan) return
          ! Twiddle-rotated radix-2 pass with trig recurrence renormalization.
          do
            c1 = 1.0_fftkind - cd
            s1 = sd
            do
              do
                do
                  k2 = kk + kspan
                  ck = array(kk) - array(k2)
                  array(kk) = array(kk) + array(k2)
                  array(k2) = ck*cmplx(c1, s1, kind=fftkind)
                  kk = k2 + kspan
                  if (kk >= nt) exit
                end do
                k2 = kk - nt
                c1 = -c1
                kk = k1 - k2
                if (kk <= k2) exit
              end do
              ak = c1 - (cd*c1 + sd*s1)
              s1 = sd*c1 - cd*s1 + s1
              c1 = 2.0_fftkind - (ak*ak + s1*s1)
              s1 = s1*c1
              c1 = c1*ak
              kk = kk + jc
              if (kk >= k2) exit
            end do
            k1 = k1 + 1 + 1
            kk = (k1 - kspan)/2 + jc
            if (kk > jc + jc) exit
          end do

        case (4)  !-- transform for factor of 4
          ispan = kspan
          kspan = kspan/4

          do
            c1 = 1.0_fftkind
            s1 = 0.0_fftkind
            do
              do
                k1 = kk + kspan
                k2 = k1 + kspan
                k3 = k2 + kspan
                ckp = array(kk) + array(k2)
                ckm = array(kk) - array(k2)
                cjp = array(k1) + array(k3)
                cjm = array(k1) - array(k3)
                array(kk) = ckp + cjp
                cjp = ckp - cjp
                if (inv) then
                  ckp = ckm + cmplx(-aimag(cjm), real(cjm), kind=fftkind)
                  ckm = ckm + cmplx(aimag(cjm), -real(cjm), kind=fftkind)
                else
                  ckp = ckm + cmplx(aimag(cjm), -real(cjm), kind=fftkind)
                  ckm = ckm + cmplx(-aimag(cjm), real(cjm), kind=fftkind)
                end if
                !-- avoid useless multiplies
                if (s1 == 0.0_fftkind) then
                  array(k1) = ckp
                  array(k2) = cjp
                  array(k3) = ckm
                else
                  array(k1) = ckp*cmplx(c1, s1, kind=fftkind)
                  array(k2) = cjp*cmplx(c2, s2, kind=fftkind)
                  array(k3) = ckm*cmplx(c3, s3, kind=fftkind)
                end if
                kk = k3 + kspan
                if (kk > nt) exit
              end do

              ! Advance twiddle recurrence and renormalize to suppress drift.
              c2 = c1 - (cd*c1 + sd*s1)
              s1 = sd*c1 - cd*s1 + s1
              c1 = 2.0_fftkind - (c2*c2 + s1*s1)
              s1 = s1*c1
              c1 = c1*c2
              !-- values of c2, c3, s2, s3 that will get used next time
              c2 = c1*c1 - s1*s1
              s2 = 2.0_fftkind*c1*s1
              c3 = c2*c1 - s2*s1
              s3 = c2*s1 + s2*c1
              kk = kk - nt + jc
              if (kk > kspan) exit
            end do
            kk = kk - kspan + 1
            if (kk > jc) exit
          end do
          if (kspan == jc) return

        case default
          !-- transform for odd factors
          k = factor(ii)
          ispan = kspan
          kspan = kspan/k

          ! Step 3: Odd-factor butterflies (radix-3, radix-5, general odd).
          select case (k)
          case (3)  !-- transform for factor of 3 (optional code)
            do
              do
                k1 = kk + kspan
                k2 = k1 + kspan
                ck = array(kk)
                cj = array(k1) + array(k2)
                array(kk) = ck + cj
                ck = ck - 0.5_fftkind*cj
                cj = (array(k1) - array(k2))*s60
                array(k1) = ck + cmplx(-aimag(cj), real(cj), kind=fftkind)
                array(k2) = ck + cmplx(aimag(cj), -real(cj), kind=fftkind)
                kk = k2 + kspan
                if (kk >= nn) exit
              end do
              kk = kk - nn
              if (kk > kspan) exit
            end do

          case (5)  !-- transform for factor of 5 (optional code)
            c2 = c72*c72 - s72*s72
            s2 = 2.0_fftkind*c72*s72
            do
              do
                k1 = kk + kspan
                k2 = k1 + kspan
                k3 = k2 + kspan
                k4 = k3 + kspan
                ckp = array(k1) + array(k4)
                ckm = array(k1) - array(k4)
                cjp = array(k2) + array(k3)
                cjm = array(k2) - array(k3)
                cc = array(kk)
                array(kk) = cc + ckp + cjp
                ck = ckp*c72 + cjp*c2 + cc
                cj = ckm*s72 + cjm*s2
                array(k1) = ck + cmplx(-aimag(cj), real(cj), kind=fftkind)
                array(k4) = ck + cmplx(aimag(cj), -real(cj), kind=fftkind)
                ck = ckp*c2 + cjp*c72 + cc
                cj = ckm*s2 - cjm*s72
                array(k2) = ck + cmplx(-aimag(cj), real(cj), kind=fftkind)
                array(k3) = ck + cmplx(aimag(cj), -real(cj), kind=fftkind)
                kk = k4 + kspan
                if (kk >= nn) exit
              end do
              kk = kk - nn
              if (kk > kspan) exit
            end do

          case default
            ! Precompute half-angle cosine/sine tables when odd factor changes.
            if (k /= jf) then
              jf = k
              s1 = pi2/k
              c1 = cos(s1)
              s1 = sin(s1)
              cosine(jf) = 1.0_fftkind
              sine(jf) = 0.0_fftkind
              j = 1
              do
                cosine(j) = cosine(k)*c1 + sine(k)*s1
                sine(j) = cosine(k)*s1 - sine(k)*c1
                k = k - 1
                cosine(k) = cosine(j)
                sine(k) = -sine(j)
                j = j + 1
                if (j >= k) exit
              end do
            end if
            ! Fold input pairs into symmetric/antisymmetric sums in ctmp.
            do
              do
                k1 = kk
                k2 = kk + ispan
                cc = array(kk)
                ck = cc
                j = 1
                k1 = k1 + kspan
                do
                  k2 = k2 - kspan
                  j = j + 1
                  ctmp(j) = array(k1) + array(k2)
                  ck = ck + ctmp(j)
                  j = j + 1
                  ctmp(j) = array(k1) - array(k2)
                  k1 = k1 + kspan
                  if (k1 >= k2) exit
                end do
                array(kk) = ck
                ! Evaluate length-jf DFT from folded pairs and trig tables.
                k1 = kk
                k2 = kk + ispan
                j = 1
                do
                  k1 = k1 + kspan
                  k2 = k2 - kspan
                  jj = j
                  ck = cc
                  cj = (0.0_fftkind, 0.0_fftkind)
                  k = 1
                  do
                    k = k + 1
                    ck = ck + ctmp(k)*cosine(jj)
                    k = k + 1
                    cj = cj + ctmp(k)*sine(jj)
                    jj = jj + j
                    if (jj > jf) jj = jj - jf
                    if (k >= jf) exit
                  end do
                  k = jf - j
                  array(k1) = ck + cmplx(-aimag(cj), real(cj), kind=fftkind)
                  array(k2) = ck + cmplx(aimag(cj), -real(cj), kind=fftkind)
                  j = j + 1
                  if (j >= k) exit
                end do
                kk = kk + ispan
                if (kk > nn) exit
              end do
              kk = kk - nn
              if (kk > kspan) exit
            end do

          end select
          ! Step 4: Multiply by twiddle rotation (skipped for factors 2 and 4).
          if (ii == nfactor) return
          kk = jc + 1
          do
            c2 = 1.0_fftkind - cd
            s1 = sd
            do
              c1 = c2
              s2 = s1
              kk = kk + kspan
              do
                do
                  array(kk) = cmplx(c2, s2, kind=fftkind)*array(kk)
                  kk = kk + ispan
                  if (kk > nt) exit
                end do
                ak = s1*s2
                s2 = s1*c2 + c1*s2
                c2 = c1*c2 - ak
                kk = kk - nt + kspan
                if (kk > ispan) exit
              end do
              ! Advance twiddle recurrence and renormalize to suppress drift.
              c2 = c1 - (cd*c1 + sd*s1)
              s1 = s1 + sd*c1 - cd*s1
              c1 = 2.0_fftkind - (c2*c2 + s1*s1)
              s1 = s1*c1
              c2 = c2*c1
              kk = kk - ispan + jc
              if (kk > kspan) exit
            end do
            kk = kk - kspan + jc + 1
            if (kk > jc + jc) exit
          end do

        end select
      end do
    end subroutine transform

    ! Purpose:
    !   Reorder the mixed-radix FFT output in host array(1:nt) from scrambled
    !   digit-reversed order back to natural index order in place.
    !
    ! Algorithm (Singleton 1968 two-stage permutation):
    !   Stage 1 swaps indices generated by the symmetric square factor pairs
    !   (kt pairs stored in factor), using dedicated single-variate or
    !   multivariate stride loops. Stage 2 follows permutation cycles of the
    !   square-free core (negating visited perm entries) using ctmp scratch.
    !
    ! Algorithm steps:
    !   Step 1: Build symmetric stride table perm and swap square-factor slots.
    !   Step 2: Compute mixed-radix mapping table for the square-free core.
    !   Step 3: Mark permutation cycles > 1 by negating visited perm entries.
    !   Step 4: Shift array blocks along each cycle through scratch buffer ctmp.
    !
    ! Residency and invariants:
    !   Serial internal helper mutating fftradix's array, perm, factor, and
    !   ctmp in place; assumes ctmp holds at least maxfactor elements.
    subroutine permute
      ! Step 1: Build square-factor stride table and swap symmetric slots.
      perm(1) = ns
      if (kt > 0) then
        k = kt + kt + 1
        if (nfactor < k) k = k - 1
        j = 1
        perm(k + 1) = jc
        do
          perm(j + 1) = perm(j)/factor(j)
          perm(k) = perm(k + 1)*factor(j)
          j = j + 1
          k = k - 1
          if (j >= k) exit
        end do
        k3 = perm(k + 1)
        kspan = perm(2)
        kk = jc + 1
        k2 = kspan + 1
        j = 1

        if (npass /= ntotal) then
          permute_multi: do
            do
              do
                k = kk + jc
                do
                  !-- swap array(kk) <> array(k2)
                  ck = array(kk)
                  array(kk) = array(k2)
                  array(k2) = ck
                  kk = kk + 1
                  k2 = k2 + 1
                  if (kk >= k) exit
                end do
                kk = kk + ns - jc
                k2 = k2 + ns - jc
                if (kk >= nt) exit
              end do
              kk = kk - nt + jc
              k2 = k2 - nt + kspan
              if (k2 >= ns) exit
            end do
            do
              do
                k2 = k2 - perm(j)
                j = j + 1
                k2 = perm(j + 1) + k2
                if (k2 <= perm(j)) exit
              end do
              j = 1
              do
                if (kk < k2) cycle permute_multi
                kk = kk + jc
                k2 = k2 + kspan
                if (k2 >= ns) exit
              end do
              if (kk >= ns) exit
            end do
            exit permute_multi
          end do permute_multi
        else
          permute_single: do
            do
              !-- swap array(kk) <> array(k2)
              ck = array(kk)
              array(kk) = array(k2)
              array(k2) = ck
              kk = kk + 1
              k2 = k2 + kspan
              if (k2 >= ns) exit
            end do
            do
              do
                k2 = k2 - perm(j)
                j = j + 1
                k2 = perm(j + 1) + k2
                if (k2 <= perm(j)) exit
              end do
              j = 1
              do
                if (kk < k2) cycle permute_single
                kk = kk + 1
                k2 = k2 + kspan
                if (k2 >= ns) exit
              end do
              if (kk >= ns) exit
            end do
            exit permute_single
          end do permute_single
        end if
        jc = k3
      end if

      if (ishft(kt, 1) + 1 >= nfactor) return

      ispan = perm(kt + 1)
      ! Step 2: Compute permutation map for the square-free core factors.
      j = nfactor - kt
      factor(j + 1) = 1
      do
        factor(j) = factor(j)*factor(j + 1)
        j = j - 1
        if (j == kt) exit
      end do
      kt = kt + 1
      nn = factor(kt) - 1
      j = 0
      jj = 0
      do
        k = kt + 1
        k2 = factor(kt)
        kk = factor(k)
        j = j + 1
        if (j > nn) exit  !-- exit infinite loop
        jj = jj + kk
        do while (jj >= k2)
          jj = jj - k2
          k2 = kk
          k = k + 1
          kk = factor(k)
          jj = jj + kk
        end do
        perm(j) = jj
      end do
      ! Step 3: Trace permutation cycles > 1 by negating visited perm entries.
      j = 0
      do
        do
          j = j + 1
          kk = perm(j)
          if (kk >= 0) exit
        end do
        if (kk /= j) then
          do
            k = kk
            kk = perm(k)
            perm(k) = -kk
            if (kk == j) exit
          end do
          k3 = kk
        else
          perm(j) = -j
          if (j == nn) exit  !-- exit infinite loop
        end if
      end do
      ! Step 4: Reorder array elements along each traced permutation cycle.
      do
        j = k3 + 1
        nt = nt - ispan
        ii = nt - 1 + 1
        if (nt < 0) exit  !-- exit infinite loop
        do
          do
            j = j - 1
            if (perm(j) >= 0) exit
          end do
          jj = jc
          do
            kspan = jj
            if (jj > maxfactor) kspan = maxfactor
            jj = jj - kspan
            k = perm(j)
            kk = jc*k + ii + jj
            k1 = kk + kspan
            k2 = 0
            do
              k2 = k2 + 1
              ctmp(k2) = array(k1)
              k1 = k1 - 1
              if (k1 == kk) exit
            end do
            ! Shift cycle slices through ctmp back into slot j.
            do
              k1 = kk + kspan
              k2 = k1 - jc*(k + perm(k))
              k = -perm(k)
              do
                array(k1) = array(k2)
                k1 = k1 - 1
                k2 = k2 - 1
                if (k1 == kk) exit
              end do
              kk = k2
              if (k == j) exit
            end do
            k1 = kk + kspan
            k2 = 0
            do
              k2 = k2 + 1
              array(k1) = ctmp(k2)
              k1 = k1 - 1
              if (k1 == kk) exit
            end do
            if (jj == 0) exit
          end do
          if (j == 1) exit
        end do
      end do

    end subroutine permute

  end subroutine fftradix

end module singleton
