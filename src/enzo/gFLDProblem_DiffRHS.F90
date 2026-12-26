#include "fortran.def"
#include "phys_const.def"
!=======================================================================
!
! Copyright 2006 Daniel R. Reynolds
! Copyright 2006 Laboratory for Computational Astrophysics
! Copyright 2006 Regents of the University of California
!
! This software is released under the terms of the "Enzo Public License"
! in the accompanying LICENSE file.
!
!=======================================================================
function gFLDProblem_DiffCoeff(Eg1, Eg2, T1, T2, k1, k2, dgi, LimType, &
                               EgUnits) result(Dlim)
!=======================================================================
!  PURPOSE: Computes the flux-limited diffusion coefficient at a face
!           with overflow-safe LP coth(x) and zero-opacity guards.
!=======================================================================
  implicit none
#include "fortran_types.def"
  R_PREC, intent(in) :: Eg1, Eg2, T1, T2, k1, k2, dgi, EgUnits
  integer(kind=4), intent(in) :: LimType
  R_PREC :: c, StBz, Rmin, tiny_v, AGradEg, Egf, sigT, Tf, omega, R, x
  R_PREC :: coth_x, Dlim

  ! Physical constants (speed of light, Stefan-Boltzmann) and zero guards.
  c = c_light
  StBz = 5.6704e-5_RKIND
  Rmin = 1.0e-20_RKIND
  tiny_v = 1.0e-30_RKIND

  ! Face-averaged radiation energy, total extinction [1/cm], and |grad Eg|.
  AGradEg = abs(Eg2 - Eg1)*dgi
  Egf = max((Eg1 + Eg2)*0.5_RKIND, tiny_v)
  sigT = max((k1 + k2)*0.5_RKIND, tiny_v)

  ! Coupling factor omega = B/E (unity for Larsen/Zeus limiters) and R.
  if ((LimType == 4) .or. (LimType == 2)) then
    omega = 1.0_RKIND
    R = max(AGradEg/Egf, Rmin)
  else
    Tf = (T1 + T2)*0.5_RKIND
    omega = max((4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits, tiny_v)
    R = max(AGradEg/Egf/omega, Rmin)
  end if

  ! Select flux limiter: 1=rational LP, 2=Larsen n=2, 3=none, 4=Zeus.
  if (LimType == 1) then
    Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
  else if (LimType == 2) then
    Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
  else if (LimType == 3) then
    Dlim = c/sigT/3.0_RKIND
  else if (LimType == 4) then
    Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
  else
    ! Standard Levermore-Pomraning with Taylor (x<1e-4) and exp (x>20) guards.
    x = R/sigT
    if (x < 1.0e-4_RKIND) then
      Dlim = c/omega*(1.0_RKIND/3.0_RKIND - x*x/45.0_RKIND)/sigT
    else
      if (x > 20.0_RKIND) then
        coth_x = 1.0_RKIND
      else
        coth_x = (1.0_RKIND + exp(-2.0_RKIND*x))/(1.0_RKIND - exp(-2.0_RKIND*x))
      end if
      Dlim = c/omega*(coth_x - 1.0_RKIND/x)/R
    end if
  end if
end function gFLDProblem_DiffCoeff
!=======================================================================

! Computes the 3D discrete flux-limited diffusion operator div(D(EgOld)*grad(EgCur))
! [1/s] using proper inverse cell widths a/(dx*LenUnits) and face coefficients from
! gFLDProblem_DiffCoeff. Applies Marshak exterior boundary transport correction on right
! domain faces (20 <= Model < 30). Inputs EgCur/EgOld are normalized by EgUnits
! [erg/cm^3], Temp is [K], kappaE is [1/cm]. Host-resident; active cells (1..Nx,Ny,Nz)
! require populated 1-cell ghost zones. ier returns 1 on success.
subroutine gFLDProblem_DiffRHS_3D(rhs, EgCur, EgOld, Temp, kappaE, &
                                  LimType, a, aUnits, LenUnits, EgUnits, dx, dy, dz, Nx, Ny, Nz, &
                                  NGxl, NGxr, NGyl, NGyr, NGzl, NGzr, xlface, xrface, ylface, &
                                  yrface, zlface, zrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August 10, 2007, by John Hayes; appended "_3D" to routine name.
!  modified3:  December 21, 2007, by John Hayes; corrected formula for Marshak BC
!
!  PURPOSE: Computes the spatially-diffusive component of the
!           nonlinear rhs for the Gray FLD problem,
!              -1/a^2*Div(D(Eg)*Grad(Eg))
!           where D(Eg) is a nonlinear flux-limiter depending on Eg.
!           We define the values
!              R_i = |Grad(Eg)_i|/sigT/omega/Eg,
!              omega = B/E
!              sigT = total extinction coefficient.
!           The '_i' subscript implies the gradient in the ith
!           direction; these quantities are all required at cell faces,
!           as that is the location of the divergence calculations.
!           With these components, we allow any of the following three
!           forms of the limiter,
!             [Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/R_i/omega*[coth(R_i)-1/R_i],
!             [rational approx. to above, Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/omega*(2+R_i)/(6+3*R_i+R_i**2),
!             [Larsen n=2 limiter],
!                 D_i(Eg) = c/sqrt((3*sigT)**2 + R**2)
!             [Zeus form of rational approx. to LP],
!                 D_i(Eg) = 2/pi*c/sigT/R_i*atan(R_i*pi/6),
!                 R_i = |Grad(Eg)_i|/sigT/Eg,
!           Each of the above three forms has relative merits:
!             - The original LP formulation has been well-tested in
!               the community; however it involves subtracting two
!               large numbers when R is close to 0, allowing for
!               possibly large roundoff errors.  Additionally, the
!               coth = sinh/cosh function may be costly to perform
!               repeatedly.
!             - The rational approximation alleviates the cost of
!               intrinsic functions and catastrophic floating-point
!               cancellation errors, but introduces a 7.2% error
!               away from the original limiter.
!             - The new approximation also alleviates any catastrophic
!               floating-point cancellation errors, and introduces
!               only a 4.8% error away from the original limiter;
!               however it still involves the use of possibly-expensive
!               intrinsic functions.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - energy mean absorption coefficient in cell
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     Nx,Ny,Nz   - active mesh size in each direction
!     NG*l/NG*r  - left/right ghost cells in each direction
!     *face      - flag denoting whether the {x,y,z}*{l,r} subdomain
!                  face lies on the overall domain exterior
!                     0->interior, 1->exterior
!
!     Note: the vector inputs are of size (Nx + NGxl + NGxr) in
!     the x-direction, others are similar.
!
!  OUTPUT ARGUMENTS:
!     rhs        - diffusive nonlinear rhs for the radiation
!                  energy equation (in internal Enzo units)
!     ier        - success/failure output flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: Nz, NGzl, NGzr, zlface, zrface
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, intent(in) :: dx, dy, dz
  R_PREC, intent(in), target, &
    dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
              1 - NGzl:Nz + NGzr) :: &
    EgCur, EgOld, Temp
  R_PREC, intent(in), dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
                                1 - NGzl:Nz + NGzr) :: &
    kappaE
  R_PREC, intent(out) :: rhs(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
                             1 - NGzl:Nz + NGzr)

  !--------------
  ! locals
  integer(kind=4) :: i, j, k
  R_PREC :: dxi, dyi, dzi, sigT
  R_PREC, external :: gFLDProblem_DiffCoeff
  R_PREC, dimension(3) :: GradEgL, GradEgR, DEgL, DEgR

  !=======================================================================

  ! initialize output to zero, flag to success
  rhs = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dxi = a/dx/LenUnits
  dyi = a/dy/LenUnits
  dzi = a/dz/LenUnits

  ! compute radiation energy gradient over domain
  do k = 1, Nz, 1
    do j = 1, Ny, 1
      do i = 1, Nx, 1

        DEgL(1) = gFLDProblem_DiffCoeff(EgOld(i - 1, j, k), EgOld(i, j, k), Temp(i - 1, j, k), &
                                        Temp(i, j, k), kappaE(i - 1, j, k), kappaE(i, j, k), dxi, &
                                        LimType, EgUnits)
        DEgR(1) = gFLDProblem_DiffCoeff(EgOld(i, j, k), EgOld(i + 1, j, k), Temp(i, j, k), &
                                        Temp(i + 1, j, k), kappaE(i, j, k), kappaE(i + 1, j, k), &
                                        dxi, LimType, EgUnits)

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
          sigT = max((kappaE(i, j, k) + kappaE(i + 1, j, k))*0.5_RKIND, 1.0e-30_RKIND)
          DEgR(1) = 2.0_RKIND*DEgR(1)/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dxi/sigT)
        end if

        DEgL(2) = gFLDProblem_DiffCoeff(EgOld(i, j - 1, k), EgOld(i, j, k), Temp(i, j - 1, k), &
                                        Temp(i, j, k), kappaE(i, j - 1, k), kappaE(i, j, k), dyi, &
                                        LimType, EgUnits)
        DEgR(2) = gFLDProblem_DiffCoeff(EgOld(i, j, k), EgOld(i, j + 1, k), Temp(i, j, k), &
                                        Temp(i, j + 1, k), kappaE(i, j, k), kappaE(i, j + 1, k), &
                                        dyi, LimType, EgUnits)

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (j == Ny) .and. (yrface == 1)) then
          sigT = max((kappaE(i, j, k) + kappaE(i, j + 1, k))*0.5_RKIND, 1.0e-30_RKIND)
          DEgR(2) = 2.0_RKIND*DEgR(2)/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dyi/sigT)
        end if

        DEgL(3) = gFLDProblem_DiffCoeff(EgOld(i, j, k - 1), EgOld(i, j, k), Temp(i, j, k - 1), &
                                        Temp(i, j, k), kappaE(i, j, k - 1), kappaE(i, j, k), dzi, &
                                        LimType, EgUnits)
        DEgR(3) = gFLDProblem_DiffCoeff(EgOld(i, j, k), EgOld(i, j, k + 1), Temp(i, j, k), &
                                        Temp(i, j, k + 1), kappaE(i, j, k), kappaE(i, j, k + 1), &
                                        dzi, LimType, EgUnits)

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (k == Nz) .and. (zrface == 1)) then
          sigT = max((kappaE(i, j, k) + kappaE(i, j, k + 1))*0.5_RKIND, 1.0e-30_RKIND)
          DEgR(3) = 2.0_RKIND*DEgR(3)/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dzi/sigT)
        end if

        !--------------
        ! compute gradients of current Eg
        GradEgL(1) = (EgCur(i, j, k) - EgCur(i - 1, j, k))*dxi
        GradEgR(1) = (EgCur(i + 1, j, k) - EgCur(i, j, k))*dxi
        GradEgL(2) = (EgCur(i, j, k) - EgCur(i, j - 1, k))*dyi
        GradEgR(2) = (EgCur(i, j + 1, k) - EgCur(i, j, k))*dyi
        GradEgL(3) = (EgCur(i, j, k) - EgCur(i, j, k - 1))*dzi
        GradEgR(3) = (EgCur(i, j, k + 1) - EgCur(i, j, k))*dzi

        ! put it all together
        rhs(i, j, k) = ((DEgR(1)*GradEgR(1) - DEgL(1)*GradEgL(1))*dxi &
                        + (DEgR(2)*GradEgR(2) - DEgL(2)*GradEgL(2))*dyi &
                        + (DEgR(3)*GradEgR(3) - DEgL(3)*GradEgL(3))*dzi)

      end do
    end do
  end do

end subroutine gFLDProblem_DiffRHS_3D
!=======================================================================

! Computes the 2D discrete flux-limited diffusion operator div(D(EgOld)*grad(EgCur))
! [1/s] using proper inverse cell widths a/(dx*LenUnits) and face coefficients from
! gFLDProblem_DiffCoeff. Applies Marshak exterior boundary transport correction on right
! domain faces (20 <= Model < 30). Inputs EgCur/EgOld are normalized by EgUnits
! [erg/cm^3], Temp is [K], kappaE is [1/cm]. Host-resident; active cells (1..Nx,Ny)
! require populated 1-cell ghost zones. ier returns 1 on success.
subroutine gFLDProblem_DiffRHS_2D(rhs, EgCur, EgOld, Temp, kappaE, &
                                LimType, a, aUnits, LenUnits, EgUnits, dx, dy, Nx, Ny, NGxl, NGxr, &
                                  NGyl, NGyr, xlface, xrface, ylface, yrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August, 2007, by John Hayes; 2D version cloned from original
!              routine
!  modified3:  December 21, 2007, by John Hayes; corrected formula for Marshak BC
!
!  PURPOSE: Computes the spatially-diffusive component of the
!           nonlinear rhs for the Gray FLD problem,
!              -1/a^2*Div(D(Eg)*Grad(Eg))
!           where D(Eg) is a nonlinear flux-limiter depending on Eg.
!           We define the values
!              R_i = |Grad(Eg)_i|/sigT/omega/Eg,
!              omega = B/E
!              sigT = total extinction coefficient.
!           The '_i' subscript implies the gradient in the ith
!           direction; these quantities are all required at cell faces,
!           as that is the location of the divergence calculations.
!           With these components, we allow any of the following three
!           forms of the limiter,
!             [Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/R_i/omega*[coth(R_i)-1/R_i],
!             [rational approx. to above, Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/omega*(2+R_i)/(6+3*R_i+R_i**2),
!             [Larsen n=2 limiter],
!                 D_i(Eg) = c/sqrt((3*sigT)**2 + R**2)
!             [Zeus form of rational approx. to LP],
!                 D_i(Eg) = 2/pi*c/sigT/R_i*atan(R_i*pi/6),
!                 R_i = |Grad(Eg)_i|/sigT/Eg,
!           Each of the above three forms has relative merits:
!             - The original LP formulation has been well-tested in
!               the community; however it involves subtracting two
!               large numbers when R is close to 0, allowing for
!               possibly large roundoff errors.  Additionally, the
!               coth = sinh/cosh function may be costly to perform
!               repeatedly.
!             - The rational approximation alleviates the cost of
!               intrinsic functions and catastrophic floating-point
!               cancellation errors, but introduces a 7.2% error
!               away from the original limiter.
!             - The new approximation also alleviates any catastrophic
!               floating-point cancellation errors, and introduces
!               only a 4.8% error away from the original limiter;
!               however it still involves the use of possibly-expensive
!               intrinsic functions.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - energy mean absorption coefficient in cell
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     Nx,Ny,Nz   - active mesh size in each direction
!     NG*l/NG*r  - left/right ghost cells in each direction
!     *face      - flag denoting whether the {x,y,z}*{l,r} subdomain
!                  face lies on the overall domain exterior
!                     0->interior, 1->exterior
!
!     Note: the vector inputs are of size (Nx + NGxl + NGxr) in
!     the x-direction, others are similar.
!
!  OUTPUT ARGUMENTS:
!     rhs        - diffusive nonlinear rhs for the radiation
!                  energy equation (in internal Enzo units)
!     ier        - success/failure output flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, intent(in) :: dx, dy
  R_PREC, intent(in), target, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr) :: &
    EgCur, EgOld, Temp
  R_PREC, intent(in), dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr) :: kappaE
  R_PREC, intent(out) :: rhs(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr)

  !--------------
  ! locals
  integer(kind=4) :: i, j
  R_PREC :: dxi, dyi, sigT
  R_PREC, external :: gFLDProblem_DiffCoeff
  R_PREC, dimension(2) :: GradEgL, GradEgR, DEgL, DEgR

  !=======================================================================

  ! initialize output to zero, flag to success
  rhs = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dxi = a/dx/LenUnits
  dyi = a/dy/LenUnits

  ! compute radiation energy gradient over domain
  do j = 1, Ny, 1
    do i = 1, Nx, 1

      DEgL(1) = gFLDProblem_DiffCoeff(EgOld(i - 1, j), EgOld(i, j), Temp(i - 1, j), Temp(i, j), &
                                      kappaE(i - 1, j), kappaE(i, j), dxi, LimType, EgUnits)
      DEgR(1) = gFLDProblem_DiffCoeff(EgOld(i, j), EgOld(i + 1, j), Temp(i, j), Temp(i + 1, j), &
                                      kappaE(i, j), kappaE(i + 1, j), dxi, LimType, EgUnits)

      ! correct diffusion coefficient for Marshak boundaries
      if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
        sigT = max((kappaE(i, j) + kappaE(i + 1, j))*0.5_RKIND, 1.0e-30_RKIND)
        DEgR(1) = 2.0_RKIND*DEgR(1)/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dxi/sigT)
      end if

      DEgL(2) = gFLDProblem_DiffCoeff(EgOld(i, j - 1), EgOld(i, j), Temp(i, j - 1), Temp(i, j), &
                                      kappaE(i, j - 1), kappaE(i, j), dyi, LimType, EgUnits)
      DEgR(2) = gFLDProblem_DiffCoeff(EgOld(i, j), EgOld(i, j + 1), Temp(i, j), Temp(i, j + 1), &
                                      kappaE(i, j), kappaE(i, j + 1), dyi, LimType, EgUnits)

      ! correct diffusion coefficient for Marshak boundaries
      if ((Model >= 20) .and. (Model < 30) .and. (j == Ny) .and. (yrface == 1)) then
        sigT = max((kappaE(i, j) + kappaE(i, j + 1))*0.5_RKIND, 1.0e-30_RKIND)
        DEgR(2) = 2.0_RKIND*DEgR(2)/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dyi/sigT)
      end if

      !--------------
      ! compute gradients of current Eg
      GradEgL(1) = (EgCur(i, j) - EgCur(i - 1, j))*dxi
      GradEgR(1) = (EgCur(i + 1, j) - EgCur(i, j))*dxi
      GradEgL(2) = (EgCur(i, j) - EgCur(i, j - 1))*dyi
      GradEgR(2) = (EgCur(i, j + 1) - EgCur(i, j))*dyi

      ! put it all together
      rhs(i, j) = ((DEgR(1)*GradEgR(1) - DEgL(1)*GradEgL(1))*dxi &
                   + (DEgR(2)*GradEgR(2) - DEgL(2)*GradEgL(2))*dyi)

    end do
  end do

end subroutine gFLDProblem_DiffRHS_2D
!=======================================================================

! Computes the 1D discrete flux-limited diffusion operator div(D(EgOld)*grad(EgCur))
! [1/s] using proper inverse cell width a/(dx*LenUnits) and face coefficients from
! gFLDProblem_DiffCoeff. Applies Marshak exterior boundary transport correction on the
! right domain face (20 <= Model < 30). Inputs EgCur/EgOld are normalized by EgUnits
! [erg/cm^3], Temp is [K], kappaE is [1/cm]. Host-resident; active cells (1..Nx)
! require populated 1-cell ghost zones. ier returns 1 on success.
subroutine gFLDProblem_DiffRHS_1D(rhs, EgCur, EgOld, Temp, kappaE, &
                                  LimType, a, aUnits, LenUnits, EgUnits, dx, Nx, NGxl, NGxr, &
                                  xlface, xrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August, 2007, by John Hayes; 1D version cloned from original
!              routine
!  modified3:  December 21, 2007, by John Hayes; corrected formula for Marshak BC
!
!  PURPOSE: Computes the spatially-diffusive component of the
!           nonlinear rhs for the Gray FLD problem,
!              -1/a^2*Div(D(Eg)*Grad(Eg))
!           where D(Eg) is a nonlinear flux-limiter depending on Eg.
!           We define the values
!              R_i = |Grad(Eg)_i|/sigT/omega/Eg,
!              omega = B/E
!              sigT = total extinction coefficient.
!           The '_i' subscript implies the gradient in the ith
!           direction; these quantities are all required at cell faces,
!           as that is the location of the divergence calculations.
!           With these components, we allow any of the following three
!           forms of the limiter,
!             [Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/R_i/omega*[coth(R_i)-1/R_i],
!             [rational approx. to above, Levermore-Pomraning, 1981],
!                 D_i(Eg) = c/sigT/omega*(2+R_i)/(6+3*R_i+R_i**2),
!             [Larsen n=2 limiter],
!                 D_i(Eg) = c/sqrt((3*sigT)**2 + R**2)
!             [Zeus form of rational approx. to LP],
!                 D_i(Eg) = 2/pi*c/sigT/R_i*atan(R_i*pi/6),
!                 R_i = |Grad(Eg)_i|/sigT/Eg,
!           Each of the above three forms has relative merits:
!             - The original LP formulation has been well-tested in
!               the community; however it involves subtracting two
!               large numbers when R is close to 0, allowing for
!               possibly large roundoff errors.  Additionally, the
!               coth = sinh/cosh function may be costly to perform
!               repeatedly.
!             - The rational approximation alleviates the cost of
!               intrinsic functions and catastrophic floating-point
!               cancellation errors, but introduces a 7.2% error
!               away from the original limiter.
!             - The new approximation also alleviates any catastrophic
!               floating-point cancellation errors, and introduces
!               only a 4.8% error away from the original limiter;
!               however it still involves the use of possibly-expensive
!               intrinsic functions.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - energy mean absorption coefficient in cell
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     Nx,Ny,Nz   - active mesh size in each direction
!     NG*l/NG*r  - left/right ghost cells in each direction
!     *face      - flag denoting whether the {x,y,z}*{l,r} subdomain
!                  face lies on the overall domain exterior
!                     0->interior, 1->exterior
!
!     Note: the vector inputs are of size (Nx + NGxl + NGxr) in
!     the x-direction, others are similar.
!
!  OUTPUT ARGUMENTS:
!     rhs        - diffusive nonlinear rhs for the radiation
!                  energy equation (in internal Enzo units)
!     ier        - success/failure output flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, intent(in) :: dx
  R_PREC, intent(in), target, dimension(1 - NGxl:Nx + NGxr) :: EgCur, EgOld, Temp
  R_PREC, intent(in), dimension(1 - NGxl:Nx + NGxr) :: kappaE
  R_PREC, intent(out) :: rhs(1 - NGxl:Nx + NGxr)

  !--------------
  ! locals
  integer(kind=4) :: i
  R_PREC :: dxi, sigT
  R_PREC, external :: gFLDProblem_DiffCoeff
  R_PREC :: GradEgL, GradEgR, DEgL, DEgR

  !=======================================================================

  ! initialize output to zero, flag to success
  rhs = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dxi = a/dx/LenUnits

  ! compute radiation energy gradient over domain
  do i = 1, Nx, 1

    DEgL = gFLDProblem_DiffCoeff(EgOld(i - 1), EgOld(i), Temp(i - 1), Temp(i), kappaE(i - 1), &
                                 kappaE(i), dxi, LimType, EgUnits)
    DEgR = gFLDProblem_DiffCoeff(EgOld(i), EgOld(i + 1), Temp(i), Temp(i + 1), kappaE(i), &
                                 kappaE(i + 1), dxi, LimType, EgUnits)

    ! correct diffusion coefficient for Marshak boundaries
    if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
      sigT = max((kappaE(i) + kappaE(i + 1))*0.5_RKIND, 1.0e-30_RKIND)
      DEgR = 2.0_RKIND*DEgR/(1.0_RKIND + 4.0_RKIND/3.0_RKIND*dxi/sigT)
    end if

    !--------------
    ! compute gradients of current Eg
    GradEgL = (EgCur(i) - EgCur(i - 1))*dxi
    GradEgR = (EgCur(i + 1) - EgCur(i))*dxi

    ! put it all together
    rhs(i) = (DEgR*GradEgR - DEgL*GradEgL)*dxi

  end do

end subroutine gFLDProblem_DiffRHS_1D
!=======================================================================
