#include "fortran.def"
#include "phys_const.def"
!=======================================================================
!
! Copyright 2009 Daniel R. Reynolds
!
! This software is released under the terms of the "Enzo Public License"
! in the accompanying LICENSE file.
!
!=======================================================================

function gFLD_limiter(E1, E2, k1, k2, nUn, lUn, dxi) result(Dlim)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       February 2013
!  modified:
!
!  PURPOSE: Computes the flux limiter at a given face
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: error_unit, real64
  implicit none
#include "fortran_types.def"
  R_PREC, intent(in) :: E1, E2, k1, k2, nUn, lUn, dxi
  real(kind=real64) :: Eavg, kap, R, Emin, Rmin, Dmax
  real(kind=real64) :: Dlim

  ! set limiter bounds
  Rmin = 1.0e-2_real64/lUn
  Rmin = min(Rmin, 1.0e-20_real64)  ! 1st is astro/cosmo, 2nd is lab frame
  Emin = 1.0e-30_real64
  Dmax = 1.0e-2_real64*c_light*lUn
  Dmax = max(Dmax, 1.0e20_real64)  ! 1st is astro/cosmo, 2nd is lab frame

  ! compute limiter
  Eavg = max((E1 + E2)*0.5e0_real64, Emin)
  if (k1 + k2 > 0.0_real64) then
    kap = 2.0e0_real64*k1*k2/(k1 + k2)*nUn  ! harmonic mean
  else
    kap = 0.0_real64
  end if
  R = max(dxi*abs(E1 - E2)/Eavg, Rmin)
  Dlim = min(c_light/sqrt(9.0e0_real64*kap*kap + R*R), Dmax)

end function gFLD_limiter
!=======================================================================

! Purpose: Rank-dispatch wrapper that forwards grey FLD linear system assembly to the 1D, 2D,
!   or 3D stencil builder for the theta-weighted correction equation.
! Inputs: E0/E [normalized by rUn0/rUn], Temp/Temp0 [K], kappa [scaled by nUn/nUn0], src
!   [erg cm^-3 s^-1], dt [s], dx/dy/dz [scaled by lUn/lUn0], BC* (0 periodic, 1 Dirichlet,
!   2 Neumann), index extents x*s:x*e, ghost widths NG*l/NG*r, and outer face flags.
! Outputs: matentries/rhsentries [real64], local sum-of-squares rhsnorm, ier (1 ok, 0 fail).
! Preconditions: Rank-local call with ghost zones populated; no MPI or OpenMP inside.
subroutine gFLDSplit_SetupSystem(matentries, rhsentries, rhsnorm, E0, &
                                 E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                 theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, rank, dx, dy, dz, &
                                 BCXl, BCXr, BCYl, BCYr, BCZl, BCZr, x0s, x0e, x1s, x1e, x2s, x2e, &
                                 Nx, Ny, Nz, NGxl, NGxr, NGyl, NGyr, NGzl, NGzr, xlface, xrface, &
                                 ylface, yrface, zlface, zrface, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       July 2009
!  modified:
!
!  PURPOSE: Computes the array of matrix stencil elements and vector of
!           rhs entries for the Grey FLD radiation problem,
!              d_t E - Div(D(E)*Grad(E)) = -adot/a*E - c*kappa*E + eta + src
!           where D(E) is a nonlinear flux-limiter depending on E0
!           (time lagged).  As the stencil has {7,5,3} non-zero elements
!           per matrix row (depending on whether the problem is 3D, 2D
!           or 1D), we set these entries over the computational domain.
!
!           We in fact solve a scaled version of the equation.  Since
!           the values of E are in fact in normalized units
!           (E_true = E*rUn), we must scale src by rUn to achieve the
!           correct equation.  Moreover, we do not solve the equation
!           directly, and instead solve for a correction to the current
!           state such that the corrected solution satisfies the above
!           equation.  This helps with enforcement of boundary conditions,
!           since they may be directly placed onto the current state,
!           and the correction need only refrain from interfering.
!
!  INPUTS:
!     E0         - Grey radiation energy density (prev time step)
!     E          - Grey radiation energy density (current guess)
!     Temp       - gas temperature for black-body radiation
!     Temp0      - gas temperature (prev time step)
!     kappa      - opacity array
!     src        - spatially-dependent radiation source
!     dt         - time step size
!     a,a0       - cosmological expansion factor (new and old time steps)
!     adot,adot0 - da/dt and da0/dt
!     ESpectrum  - flag denoting what type of radiation field we have:
!                  (-1=>monochromatic)
!     theta      - overall implicitness parameter
!     *Un,*Un0   - variable scaling constants (new and old time steps)
!     rank       - 1, 2 or 3; the dimensionality of the problem
!     dx,dy,dz   - mesh spacing in each direction
!     BC*        - boundary condition type in each direction, face
!                     0->periodic
!                     1->Dirichlet
!                     2->Neumann
!     x*{s,e}    - start/end indices of linear solver domain;
!                  typically 1:Nx for standard dims, but Dirichlet
!                  BCs may move these to 0:Nx, 1:Nx+1, etc.
!     Nx,Ny,Nz   - active mesh size in each direction
!     NG*l/NG*r  - left/right ghost cells in each direction
!     *{l,r}face - integer flag denoting whether direction/face
!                  is external to the domain (0->int, 1->ext)
!
!     Note: the vector inputs are of size (Nx + NGxl + NGxr) in
!     the x-direction, others are similar.
!
!  OUTPUT ARGUMENTS:
!     matentries - array of stencil values over the active domain.
!                  Since the stencil has 7 nonzero entries, and as
!                  this array should not include ghost cells, it
!                  has dimensions (7,x0s:x0e,x1s:x1e,x2s:x2e).
!     rhsentries - array of rhs values over the active domain.  As
!                  this array should not include ghost cells, it
!                  has dimensions (x0s:x0e,x1s:x1e,x2s:x2e)
!     rhsnorm    - 2-norm of rhs array
!     ier        - success/failure flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: error_unit, real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: rank, ESpectrum
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: BCZl, BCZr, x2s, x2e, Nz, NGzl, NGzr, zlface, zrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: dt, theta, dx, dy, dz
  R_PREC, intent(in) :: aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, intent(in) :: E0(*), E(*), Temp(*), Temp0(*), kappa(*), src(*)
  real(kind=real64), intent(out) :: matentries(*)
  real(kind=real64), intent(out) :: rhsentries(*)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !=======================================================================

  ! call the apprpriate routine based on rank
  if (rank == 3) then

    call gFLDSplit_SetupSystem3D(matentries, rhsentries, rhsnorm, E0, &
                                 E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                 theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, dy, dz, BCXl, &
                                 BCXr, BCYl, BCYr, BCZl, BCZr, x0s, x0e, x1s, x1e, x2s, x2e, Nx, &
                                 Ny, Nz, NGxl, NGxr, NGyl, NGyr, NGzl, NGzr, xlface, xrface, &
                                 ylface, yrface, zlface, zrface, ier)

  else if (rank == 2) then

    call gFLDSplit_SetupSystem2D(matentries, rhsentries, rhsnorm, E0, &
                                 E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                 theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, dy, BCXl, &
                                 BCXr, BCYl, BCYr, x0s, x0e, x1s, x1e, Nx, Ny, NGxl, NGxr, NGyl, &
                                 NGyr, xlface, xrface, ylface, yrface, ier)

  else if (rank == 1) then

    call gFLDSplit_SetupSystem1D(matentries, rhsentries, rhsnorm, E0, &
                                 E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                 theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, BCXl, BCXr, &
                                 x0s, x0e, Nx, NGxl, NGxr, xlface, xrface, ier)

  else
    write (error_unit, *) "gFLDSplit_SetupSystem error: illegal rank =", rank
  end if

end subroutine gFLDSplit_SetupSystem
!=======================================================================

! Purpose: Assemble the 7-point structured linear matrix and residual RHS for the 3D scaled
!   grey FLD Newton correction step on active indices (1:Nx, 1:Ny, 1:Nz).
!
! Governing Equations & Discretization:
!   Discretizes d_t E - Div(D(E) Grad(E)) = -(adot/a) E - c*kappa*E + eta + src with a
!   theta-weighted implicit scheme (dtfac = dt*theta, dtfac0 = dt*(1-theta)). Face diffusion
!   coefficients D come from gFLD_limiter using harmonic-mean opacity and Levermore-Pomraning
!   scaling; Planck emission is eta = 4*kappa*sigma_SB*T^4 (StBz = 5.6704e-5 CGS). Expansion
!   terms afac/afac0 vanish for monochromatic ESpectrum == -1. Variables use current/lagged
!   unit scales (lUn/nUn/rUn and lUn0/nUn0/rUn0); diffusive scaling cancels via chain rule.
!
! Algorithm Steps:
!   Step 1: Zero outputs and precompute theta-weighted time, inverse-length, and expansion
!           factors (dtfac, dxi/dyi/dzi, dxfac/dyfac/dzfac, afac, and *0 lagged values).
!   Step 2: Loop over active cells to compute face differences and flux-limited diffusion
!           coefficients D0_* and D_* across all six faces via gFLD_limiter.
!   Step 3: Compute cell opacity, blackbody source eta/eta0, 7-point stencil entries,
!           nonlinear residual RHS, and accumulate local squared norm rhsnorm.
!   Step 4: Modify stencil rows on owned outer boundaries (Dirichlet zeros off-diagonal;
!           Neumann folds off-diagonal into the diagonal and zeros the off-diagonal).
!
! MPI / OpenMP / Precision Invariants:
!   Rank-local loop requiring pre-filled ghost zones (1-NG*l:N*+NG*r); no MPI or OpenMP
!   inside. matentries/rhsentries are real64 to match HYPRE; rhsnorm stores the unreduced
!   local sum of squares (caller reduces across ranks and takes sqrt). aUn is unused here.
subroutine gFLDSplit_SetupSystem3D(matentries, rhsentries, rhsnorm, E0, &
                                   E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                   theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, dy, dz, BCXl, &
                                   BCXr, BCYl, BCYr, BCZl, BCZr, x0s, x0e, x1s, x1e, x2s, x2e, Nx, &
                                   Ny, Nz, NGxl, NGxr, NGyl, NGyr, NGzl, NGzr, xlface, xrface, &
                                   ylface, yrface, zlface, zrface, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       June 2009
!  modified:
!
!  PURPOSE: 3D version of the routine
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: ESpectrum
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: BCZl, BCZr, x2s, x2e, Nz, NGzl, NGzr, zlface, zrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: dt, theta, dx, dy, dz
  R_PREC, intent(in) :: aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, 1 - NGzl:Nz + NGzr), intent(in) &
    :: E0, E, kappa, src, Temp, Temp0
  real(kind=real64), intent(out) :: matentries(7, x0s:x0e, x1s:x1e, x2s:x2e)
  real(kind=real64), intent(out) :: rhsentries(x0s:x0e, x1s:x1e, x2s:x2e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i, j, k
  R_PREC :: dxi, dxi0, dyi, dyi0, dzi, dzi0
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eta, eta0, StBz, afac, afac0
  real(kind=real64) :: dxfac, dyfac, dzfac, dxfac0, dyfac0, dzfac0
  real(kind=real64) :: D_xl, D0_xl, D_xr, D0_xr, E0d_xl, E0d_xr, Ed_xl, Ed_xr
  real(kind=real64) :: D_yl, D0_yl, D_yr, D0_yr, E0d_yl, E0d_yr, Ed_yl, Ed_yr
  real(kind=real64) :: D_zl, D0_zl, D_zr, D0_zr, E0d_zl, E0d_zr, Ed_zl, Ed_zr
  real(kind=real64), external :: gFLD_limiter

!=======================================================================

  ! Step 1: initialize outputs to zero, flag to success
  matentries = 0.0_RKIND
  rhsentries = 0.0_RKIND
  rhsnorm = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0_RKIND - theta)  ! time step conversion factor
  if (ESpectrum == -1) then
    afac = 0.0_RKIND
    afac0 = 0.0_RKIND
  else
    afac = adot/a  ! expansion factor (new time)
    afac0 = adot0/a0  ! expansion factor (old time)
  end if
  dxi = 1.0_RKIND/dx/lUn
  dyi = 1.0_RKIND/dy/lUn
  dzi = 1.0_RKIND/dz/lUn
  dxi0 = 1.0_RKIND/dx/lUn0
  dyi0 = 1.0_RKIND/dy/lUn0
  dzi0 = 1.0_RKIND/dz/lUn0
  dxfac = dtfac*dxi*dxi
  dyfac = dtfac*dyi*dyi
  dzfac = dtfac*dzi*dzi
  dxfac0 = dtfac0*dxi0*dxi0
  dyfac0 = dtfac0*dyi0*dyi0
  dzfac0 = dtfac0*dzi0*dzi0
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]

  ! Step 2: iterate over active cells to compute face limiters and assemble system
  do k = 1, Nz, 1
    do j = 1, Ny, 1
      do i = 1, Nx, 1

        !--------------
        ! z-directional limiter, lower face
        !    compute gradients of E0, Ediff
        E0d_zl = E0(i, j, k) - E0(i, j, k - 1)
        Ed_zl = E(i, j, k) - E(i, j, k - 1)
        D0_zl = gFLD_limiter(E0(i, j, k), E0(i, j, k - 1), kappa(i, j, k), &
                             kappa(i, j, k - 1), nUn0, lUn0, dzi0)
        D_zl = gFLD_limiter(E(i, j, k), E(i, j, k - 1), kappa(i, j, k), &
                            kappa(i, j, k - 1), nUn, lUn, dzi)

        !--------------
        ! y-directional limiter, lower face
        !    compute gradients of E0, Ediff
        E0d_yl = E0(i, j, k) - E0(i, j - 1, k)
        Ed_yl = E(i, j, k) - E(i, j - 1, k)
        D0_yl = gFLD_limiter(E0(i, j, k), E0(i, j - 1, k), kappa(i, j, k), &
                             kappa(i, j - 1, k), nUn0, lUn0, dyi0)
        D_yl = gFLD_limiter(E(i, j, k), E(i, j - 1, k), kappa(i, j, k), &
                            kappa(i, j - 1, k), nUn, lUn, dyi)

        !--------------
        ! x-directional limiter, lower face
        !    compute gradients of E0, Ediff
        E0d_xl = E0(i, j, k) - E0(i - 1, j, k)
        Ed_xl = E(i, j, k) - E(i - 1, j, k)
        D0_xl = gFLD_limiter(E0(i, j, k), E0(i - 1, j, k), kappa(i, j, k), &
                             kappa(i - 1, j, k), nUn0, lUn0, dxi0)
        D_xl = gFLD_limiter(E(i, j, k), E(i - 1, j, k), kappa(i, j, k), &
                            kappa(i - 1, j, k), nUn, lUn, dxi)

        !--------------
        ! x-directional limiter, upper face
        !    compute gradients of E0, Ediff
        E0d_xr = E0(i + 1, j, k) - E0(i, j, k)
        Ed_xr = E(i + 1, j, k) - E(i, j, k)
        D0_xr = gFLD_limiter(E0(i, j, k), E0(i + 1, j, k), kappa(i, j, k), &
                             kappa(i + 1, j, k), nUn0, lUn0, dxi0)
        D_xr = gFLD_limiter(E(i, j, k), E(i + 1, j, k), kappa(i, j, k), &
                            kappa(i + 1, j, k), nUn, lUn, dxi)

        !--------------
        ! y-directional limiter, upper face
        !    compute gradients of E0, Ediff
        E0d_yr = E0(i, j + 1, k) - E0(i, j, k)
        Ed_yr = E(i, j + 1, k) - E(i, j, k)
        D0_yr = gFLD_limiter(E0(i, j, k), E0(i, j + 1, k), kappa(i, j, k), &
                             kappa(i, j + 1, k), nUn0, lUn0, dyi0)
        D_yr = gFLD_limiter(E(i, j, k), E(i, j + 1, k), kappa(i, j, k), &
                            kappa(i, j + 1, k), nUn, lUn, dyi)

        !--------------
        ! z-directional limiter, upper face
        !    compute gradients of E0, Ediff
        E0d_zr = E0(i, j, k + 1) - E0(i, j, k)
        Ed_zr = E(i, j, k + 1) - E(i, j, k)
        D0_zr = gFLD_limiter(E0(i, j, k), E0(i, j, k + 1), kappa(i, j, k), &
                             kappa(i, j, k + 1), nUn0, lUn0, dzi0)
        D_zr = gFLD_limiter(E(i, j, k), E(i, j, k + 1), kappa(i, j, k), &
                            kappa(i, j, k + 1), nUn, lUn, dzi)

        ! Step 3: opacity, blackbody emission, 7-point stencil, residual RHS, and norm
        kap = kappa(i, j, k)*nUn
        kap0 = kappa(i, j, k)*nUn0

        ! black-body radiation in this cell (if applicable; otherwise Temp=0)
        eta = 4.0_RKIND*kap*StBz*Temp(i, j, k)**4
        eta0 = 4.0_RKIND*kap0*StBz*Temp0(i, j, k)**4

        ! set the matrix entries.  Note: the diffusive component
        ! need not be rescaled, since scaling and chain rule cancel
        matentries(1, i, j, k) = -dzfac*D_zl  ! z-left
        matentries(2, i, j, k) = -dyfac*D_yl  ! y-left
        matentries(3, i, j, k) = -dxfac*D_xl  ! x-left
        matentries(4, i, j, k) = 1.0_RKIND + dtfac*(afac + c_light*kap) &  ! self
                                 + dxfac*(D_xl + D_xr) + dyfac*(D_yl + D_yr) + dzfac*(D_zl + D_zr)
        matentries(5, i, j, k) = -dxfac*D_xr  ! x-right
        matentries(6, i, j, k) = -dyfac*D_yr  ! y-right
        matentries(7, i, j, k) = -dzfac*D_zr  ! z-right

        ! set the rhs entries
        rhsentries(i, j, k) = dtfac/rUn*(eta + src(i, j, k)) &
                              + dtfac0/rUn0*(eta0 + src(i, j, k)) &
                              - (1.0_RKIND + dtfac*(afac + c_light*kap))*E(i, j, k) &
                              + dxfac*(D_xr*Ed_xr - D_xl*Ed_xl) &
                              + dyfac*(D_yr*Ed_yr - D_yl*Ed_yl) &
                              + dzfac*(D_zr*Ed_zr - D_zl*Ed_zl) &
                              + (1.0_RKIND - dtfac0*(afac0 + c_light*kap0)) &
                              *E0(i, j, k) &
                              + dxfac0*(D0_xr*E0d_xr - D0_xl*E0d_xl) &
                              + dyfac0*(D0_yr*E0d_yr - D0_yl*E0d_yl) &
                              + dzfac0*(D0_zr*E0d_zr - D0_zl*E0d_zl)
        rhsnorm = rhsnorm + rhsentries(i, j, k)**2

      end do
    end do
  end do

  ! Step 4: update matrix/rhs based on boundary conditions/location
  !    z-left face
  if (zlface == 1) then
    ! Dirichlet
    if (BCZl == 1) then
      k = x2s
      do j = 1, Ny
        do i = 1, Nx
          matentries(1, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCZl == 2) then
      k = x2s
      do j = 1, Ny
        do i = 1, Nx
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(1, i, j, k)
          matentries(1, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

  !    y-left face
  if (ylface == 1) then
    ! Dirichlet
    if (BCYl == 1) then
      j = x1s
      do k = 1, Nz
        do i = 1, Nx
          matentries(2, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCYl == 2) then
      j = x1s
      do k = 1, Nz
        do i = 1, Nx
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(2, i, j, k)
          matentries(2, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

  !    x-left face
  if (xlface == 1) then
    ! Dirichlet
    if (BCXl == 1) then
      i = x0s
      do k = 1, Nz
        do j = 1, Ny
          matentries(3, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      do k = 1, Nz
        do j = 1, Ny
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(3, i, j, k)
          matentries(3, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

  !    x-right face
  if (xrface == 1) then
    ! Dirichlet
    if (BCXr == 1) then
      i = x0e
      do k = 1, Nz
        do j = 1, Ny
          matentries(5, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      do k = 1, Nz
        do j = 1, Ny
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(5, i, j, k)
          matentries(5, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

  !    y-right face
  if (yrface == 1) then
    ! Dirichlet
    if (BCYr == 1) then
      j = x1e
      do k = 1, Nz
        do i = 1, Nx
          matentries(6, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCYr == 2) then
      j = x1e
      do k = 1, Nz
        do i = 1, Nx
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(6, i, j, k)
          matentries(6, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

  !    z-right face
  if (zrface == 1) then
    ! Dirichlet
    if (BCZr == 1) then
      k = x2e
      do j = 1, Ny
        do i = 1, Nx
          matentries(7, i, j, k) = 0.0_RKIND
        end do
      end do
      ! Neumann
    else if (BCZr == 2) then
      k = x2e
      do j = 1, Ny
        do i = 1, Nx
          matentries(4, i, j, k) = matentries(4, i, j, k) + matentries(7, i, j, k)
          matentries(7, i, j, k) = 0.0_RKIND
        end do
      end do
    end if
  end if

end subroutine gFLDSplit_SetupSystem3D
!=======================================================================

! Purpose: Assemble the 5-point structured linear matrix and residual RHS for the 2D scaled
!   grey FLD Newton correction step on active indices (1:Nx, 1:Ny).
!
! Governing Equations & Discretization:
!   Discretizes the 2D theta-weighted equation d_t E - Div(D(E) Grad(E)) = -(adot/a) E
!   - c*kappa*E + eta + src with dtfac = dt*theta and dtfac0 = dt*(1-theta). Face diffusion
!   coefficients D are evaluated by gFLD_limiter using harmonic-mean opacity; Planck emission
!   is eta = 4*kappa*sigma_SB*T^4 (StBz = 5.6704e-5 CGS). Expansion terms vanish when
!   ESpectrum == -1. Current/lagged scales (lUn/nUn/rUn, *0) map normalized fields to CGS.
!
! Algorithm Steps:
!   Step 1: Zero outputs and precompute theta-weighted time, inverse-length, and expansion
!           coefficients (dtfac, dxi/dyi, dxfac/dyfac, afac, and *0 lagged values).
!   Step 2: Loop over active cells to compute face differences and flux-limited diffusion
!           coefficients D0_* and D_* on all four faces via gFLD_limiter.
!   Step 3: Compute cell opacity, blackbody emission eta/eta0, 5-point stencil entries,
!           nonlinear residual RHS, and accumulate local squared norm rhsnorm.
!   Step 4: Modify stencil rows on owned outer boundaries (Dirichlet zeros off-diagonal;
!           Neumann folds off-diagonal into the diagonal and zeros the off-diagonal).
!
! MPI / OpenMP / Precision Invariants:
!   Rank-local loop requiring pre-filled ghost zones (1-NG*l:N*+NG*r); no MPI or OpenMP
!   inside. matentries/rhsentries are real64 to match HYPRE; rhsnorm stores the unreduced
!   local sum of squares (caller reduces across ranks and takes sqrt). aUn is unused here.
subroutine gFLDSplit_SetupSystem2D(matentries, rhsentries, rhsnorm, E0, &
                                   E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                  theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, dy, BCXl, BCXr, &
                                   BCYl, BCYr, x0s, x0e, x1s, x1e, Nx, Ny, NGxl, NGxr, NGyl, NGyr, &
                                   xlface, xrface, ylface, yrface, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       July 2009
!  modified:
!
!  PURPOSE: 2D version of the routine
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: ESpectrum
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: dt, theta, dx, dy
  R_PREC, intent(in) :: aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr), intent(in) &
    :: E0, E, src, kappa, Temp, Temp0
  real(kind=real64), intent(out) :: matentries(5, x0s:x0e, x1s:x1e)
  real(kind=real64), intent(out) :: rhsentries(x0s:x0e, x1s:x1e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i, j
  R_PREC :: dxi, dxi0, dyi, dyi0
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eta, eta0, StBz, afac, afac0
  real(kind=real64) :: dxfac, dyfac, dxfac0, dyfac0
  real(kind=real64) :: D_xl, D0_xl, D_xr, D0_xr, E0d_xl, E0d_xr, Ed_xl, Ed_xr
  real(kind=real64) :: D_yl, D0_yl, D_yr, D0_yr, E0d_yl, E0d_yr, Ed_yl, Ed_yr
  real(kind=real64), external :: gFLD_limiter

!=======================================================================

  ! Step 1: initialize outputs to zero, flag to success
  matentries = 0.0_RKIND
  rhsentries = 0.0_RKIND
  rhsnorm = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0_RKIND - theta)  ! time step conversion factor
  if (ESpectrum == -1) then
    afac = 0.0_RKIND
    afac0 = 0.0_RKIND
  else
    afac = adot/a  ! expansion factor (new time)
    afac0 = adot0/a0  ! expansion factor (old time)
  end if
  dxi = 1.0_RKIND/dx/lUn
  dyi = 1.0_RKIND/dy/lUn
  dxi0 = 1.0_RKIND/dx/lUn0
  dyi0 = 1.0_RKIND/dy/lUn0
  dxfac = dtfac*dxi*dxi
  dyfac = dtfac*dyi*dyi
  dxfac0 = dtfac0*dxi0*dxi0
  dyfac0 = dtfac0*dyi0*dyi0
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]

  ! Step 2: iterate over active cells to compute face limiters and assemble system
  do j = 1, Ny, 1
    do i = 1, Nx, 1

      !--------------
      ! y-directional limiter, lower face
      !    compute gradients of E0, Ediff
      E0d_yl = E0(i, j) - E0(i, j - 1)
      Ed_yl = E(i, j) - E(i, j - 1)
      D0_yl = gFLD_limiter(E0(i, j), E0(i, j - 1), kappa(i, j), &
                           kappa(i, j - 1), nUn0, lUn0, dyi0)
      D_yl = gFLD_limiter(E(i, j), E(i, j - 1), kappa(i, j), &
                          kappa(i, j - 1), nUn, lUn, dyi)

      !--------------
      ! x-directional limiter, lower face
      !    compute gradients of E0, Ediff
      E0d_xl = E0(i, j) - E0(i - 1, j)
      Ed_xl = E(i, j) - E(i - 1, j)
      D0_xl = gFLD_limiter(E0(i, j), E0(i - 1, j), kappa(i, j), &
                           kappa(i - 1, j), nUn0, lUn0, dxi0)
      D_xl = gFLD_limiter(E(i, j), E(i - 1, j), kappa(i, j), &
                          kappa(i - 1, j), nUn, lUn, dxi)

      !--------------
      ! x-directional limiter, upper face
      !    compute gradients of E0, Ediff
      E0d_xr = E0(i + 1, j) - E0(i, j)
      Ed_xr = E(i + 1, j) - E(i, j)
      D0_xr = gFLD_limiter(E0(i, j), E0(i + 1, j), kappa(i, j), &
                           kappa(i + 1, j), nUn0, lUn0, dxi0)
      D_xr = gFLD_limiter(E(i, j), E(i + 1, j), kappa(i, j), &
                          kappa(i + 1, j), nUn, lUn, dxi)

      !--------------
      ! y-directional limiter, upper face
      !    compute gradients of E0, Ediff
      E0d_yr = E0(i, j + 1) - E0(i, j)
      Ed_yr = E(i, j + 1) - E(i, j)
      D0_yr = gFLD_limiter(E0(i, j), E0(i, j + 1), kappa(i, j), &
                           kappa(i, j + 1), nUn0, lUn0, dyi0)
      D_yr = gFLD_limiter(E(i, j), E(i, j + 1), kappa(i, j), &
                          kappa(i, j + 1), nUn, lUn, dyi)

      ! Step 3: opacity, blackbody emission, 5-point stencil, residual RHS, and norm
      kap = kappa(i, j)*nUn
      kap0 = kappa(i, j)*nUn0

      ! black-body radiation in this cell (if applicable)
      eta = 4.0_RKIND*kap*StBz*Temp(i, j)**4
      eta0 = 4.0_RKIND*kap0*StBz*Temp0(i, j)**4

      ! set the matrix entries.  Note: the diffusive component
      ! need not be rescaled, since scaling and chain rule cancel
      matentries(1, i, j) = -dyfac*D_yl  ! y-left
      matentries(2, i, j) = -dxfac*D_xl  ! x-left
      matentries(3, i, j) = 1.0_RKIND + dtfac*(afac + c_light*kap) &
                            + dxfac*(D_xl + D_xr) + dyfac*(D_yl + D_yr)  ! self
      matentries(4, i, j) = -dxfac*D_xr  ! x-right
      matentries(5, i, j) = -dyfac*D_yr  ! y-right

      ! set the rhs entries
      rhsentries(i, j) = dtfac/rUn*(eta + src(i, j)) &
                         + dtfac0/rUn0*(eta0 + src(i, j)) &
                         - (1.0_RKIND + dtfac*(afac + c_light*kap))*E(i, j) &
                         + dxfac*(D_xr*Ed_xr - D_xl*Ed_xl) &
                         + dyfac*(D_yr*Ed_yr - D_yl*Ed_yl) &
                         + (1.0_RKIND - dtfac0*(afac0 + c_light*kap0))*E0(i, j) &
                         + dxfac0*(D0_xr*E0d_xr - D0_xl*E0d_xl) &
                         + dyfac0*(D0_yr*E0d_yr - D0_yl*E0d_yl)
      rhsnorm = rhsnorm + rhsentries(i, j)**2

    end do
  end do

  ! Step 4: update matrix/rhs based on boundary conditions/location
  !    y-left face
  if (ylface == 1) then
    ! Dirichlet
    if (BCYl == 1) then
      j = x1s
      do i = 1, Nx
        matentries(1, i, j) = 0.0_RKIND
      end do
      ! Neumann
    else if (BCYl == 2) then
      j = x1s
      do i = 1, Nx
        matentries(3, i, j) = matentries(3, i, j) + matentries(1, i, j)
        matentries(1, i, j) = 0.0_RKIND
      end do
    end if
  end if

  !    x-left face
  if (xlface == 1) then
    ! Dirichlet
    if (BCXl == 1) then
      i = x0s
      do j = 1, Ny
        matentries(2, i, j) = 0.0_RKIND
      end do
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      do j = 1, Ny
        matentries(3, i, j) = matentries(3, i, j) + matentries(2, i, j)
        matentries(2, i, j) = 0.0_RKIND
      end do
    end if
  end if

  !    x-right face
  if (xrface == 1) then
    ! Dirichlet
    if (BCXr == 1) then
      i = x0e
      do j = 1, Ny
        matentries(4, i, j) = 0.0_RKIND
      end do
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      do j = 1, Ny
        matentries(3, i, j) = matentries(3, i, j) + matentries(4, i, j)
        matentries(4, i, j) = 0.0_RKIND
      end do
    end if
  end if

  !    y-right face
  if (yrface == 1) then
    ! Dirichlet
    if (BCYr == 1) then
      j = x1e
      do i = 1, Nx
        matentries(5, i, j) = 0.0_RKIND
      end do
      ! Neumann
    else if (BCYr == 2) then
      j = x1e
      do i = 1, Nx
        matentries(3, i, j) = matentries(3, i, j) + matentries(5, i, j)
        matentries(5, i, j) = 0.0_RKIND
      end do
    end if
  end if

end subroutine gFLDSplit_SetupSystem2D
!=======================================================================

! Purpose: Assemble the 3-point structured linear matrix and residual RHS for the 1D scaled
!   grey FLD Newton correction step on active indices (1:Nx).
! Inputs/Outputs: E0/E [normalized by rUn0/rUn], Temp/Temp0 [K], kappa [scaled by nUn/nUn0],
!   src [erg cm^-3 s^-1], dx [scaled by lUn/lUn0], dt [s]; outputs real64 matentries (x-left,
!   self, x-right), rhsentries, unreduced local sum-of-squares rhsnorm, and ier = 1.
! Preconditions: Rank-local call with ghost zones populated; applies outer Dirichlet/Neumann
!   BC stencil edits on x0s/x0e. Expansion terms vanish for ESpectrum == -1; aUn is unused.
subroutine gFLDSplit_SetupSystem1D(matentries, rhsentries, rhsnorm, E0, &
                                   E, Temp, Temp0, kappa, src, dt, a, a0, adot, adot0, ESpectrum, &
                                 theta, aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0, dx, BCXl, BCXr, x0s, &
                                   x0e, Nx, NGxl, NGxr, xlface, xrface, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       June 2009
!  modified:
!
!  PURPOSE: 1D version of the routine
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: ESpectrum
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: dt, theta, dx
  R_PREC, intent(in) :: aUn, lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr), intent(in) :: E0, E, src, kappa, Temp, Temp0
  real(kind=real64), intent(out) :: matentries(3, x0s:x0e)
  real(kind=real64), intent(out) :: rhsentries(x0s:x0e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i
  R_PREC :: dxi, dxi0
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eta, eta0, StBz, afac, afac0
  real(kind=real64) :: dxfac, dxfac0
  real(kind=real64) :: D_xl, D0_xl, D_xr, D0_xr, E0d_xl, E0d_xr, Ed_xl, Ed_xr
  real(kind=real64), external :: gFLD_limiter

!=======================================================================

  ! initialize outputs to zero, flag to success
  matentries = 0.0_RKIND
  rhsentries = 0.0_RKIND
  rhsnorm = 0.0_RKIND
  ier = 1

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0_RKIND - theta)  ! time step conversion factor
  if (ESpectrum == -1) then
    afac = 0.0_RKIND
    afac0 = 0.0_RKIND
  else
    afac = adot/a  ! expansion factor (new time)
    afac0 = adot0/a0  ! expansion factor (old time)
  end if
  dxi = 1.0_RKIND/dx/lUn
  dxi0 = 1.0_RKIND/dx/lUn0
  dxfac = dtfac*dxi*dxi
  dxfac0 = dtfac0*dxi0*dxi0
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]

  ! iterate over the active domain
  do i = 1, Nx, 1

    !--------------
    ! x-directional limiter, lower face
    !    compute gradients of E0, Ediff
    E0d_xl = E0(i) - E0(i - 1)
    Ed_xl = E(i) - E(i - 1)
    D0_xl = gFLD_limiter(E0(i), E0(i - 1), kappa(i), kappa(i - 1), nUn0, lUn0, dxi0)
    D_xl = gFLD_limiter(E(i), E(i - 1), kappa(i), kappa(i - 1), nUn, lUn, dxi)

    !--------------
    ! x-directional limiter, upper face
    !    compute gradients of E0, Ediff
    E0d_xr = E0(i + 1) - E0(i)
    Ed_xr = E(i + 1) - E(i)
    D0_xr = gFLD_limiter(E0(i), E0(i + 1), kappa(i), kappa(i + 1), nUn0, lUn0, dxi0)
    D_xr = gFLD_limiter(E(i), E(i + 1), kappa(i), kappa(i + 1), nUn, lUn, dxi)

    ! opacity values in this cell
    kap = kappa(i)*nUn
    kap0 = kappa(i)*nUn0

    ! black-body radiation in this cell (if applicable)
    eta = 4.0_RKIND*kap*StBz*Temp(i)**4
    eta0 = 4.0_RKIND*kap0*StBz*Temp0(i)**4

    ! set the matrix entries.  Note: the diffusive component
    ! need not be rescaled, since scaling and chain rule cancel
    matentries(1, i) = -dxfac*D_xl  ! x-left
    matentries(2, i) = 1.0_RKIND + dtfac*(afac + c_light*kap) &  ! self
                       + dxfac*(D_xl + D_xr)
    matentries(3, i) = -dxfac*D_xr  ! x-right

    ! set the rhs entries
    rhsentries(i) = dtfac/rUn*(eta + src(i)) &
                    + dtfac0/rUn0*(eta0 + src(i)) &
                    - (1.0_RKIND + dtfac*(afac + c_light*kap))*E(i) &
                    + dxfac*(D_xr*Ed_xr - D_xl*Ed_xl) &
                    + (1.0_RKIND - dtfac0*(afac0 + c_light*kap0))*E0(i) &
                    + dxfac0*(D0_xr*E0d_xr - D0_xl*E0d_xl)
    rhsnorm = rhsnorm + rhsentries(i)**2

  end do

  ! update matrix/rhs based on boundary conditions/location
  !    x-left face
  if (xlface == 1) then
    ! Dirichlet
    if (BCXl == 1) then
      i = x0s
      matentries(1, i) = 0.0_RKIND
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      matentries(2, i) = matentries(2, i) + matentries(1, i)
      matentries(1, i) = 0.0_RKIND
    end if
  end if

  !    x-right face
  if (xrface == 1) then
    ! Dirichlet
    if (BCXr == 1) then
      i = x0e
      matentries(3, i) = 0.0_RKIND
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      matentries(2, i) = matentries(2, i) + matentries(3, i)
      matentries(3, i) = 0.0_RKIND
    end if
  end if

end subroutine gFLDSplit_SetupSystem1D
!=======================================================================
