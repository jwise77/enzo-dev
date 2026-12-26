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
subroutine gFLDProblem_MatrixEntries_3D(matentries, EgCur, EgOld, Temp, &
                                 kappaE, adjvec, LimType, dt, a, theta, aUnits, LenUnits, EgUnits, &
                                 dx, dy, dz, x0s, x0e, x1s, x1e, x2s, x2e, Nx, Ny, Nz, NGxl, NGxr, &
                                        NGyl, NGyr, NGzl, NGzr, xrface, yrface, zrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August 10, 2007 by John Hayes; appended "_3D" to routine name.
!  modified3:  December 21, 2007 by John Hayes; corrected Marshak BC.
!
!  PURPOSE: Computes the array of matrix stencil elements for the
!           Gray FLD problem,
!              -dt/a*Div(D(Eg)*Grad(Eg))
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
!
!           As the stencil has 7 non-zero elements per matrix row, we
!           set these entries over the computational domain, with the
!           proper adjustments due to the choice of limiter.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - Energy mean absorption coefficient in cell
!     adjvec     - Schur complement adjustment vector (for diagonal)
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off the limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     dt         - time step size
!     theta      - overall implicitness parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     x*{s,e}    - start/end indices of linear solver domain;
!                  typically 1:Nx for standard dims, but Dirichlet
!                  BCs may move these to 0:Nx, 1:Nx+1, etc.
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
!     matentries - array of stencil values over the active domain.
!                  Since the stencil has 7 nonzero entries, and as
!                  this array should not include ghost cells, it
!                  has dimensions (7,Nx,Ny,Nz).
!     ier        - success/failure flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

!--------------
! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xrface, x0s, x0e
  integer(kind=4), intent(in) :: Ny, NGyl, NGyr, yrface, x1s, x1e
  integer(kind=4), intent(in) :: Nz, NGzl, NGzr, zrface, x2s, x2e
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: dx, dy, dz, dt, theta
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, target, intent(in), &
    dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
              1 - NGzl:Nz + NGzr) &
    :: EgCur, EgOld
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
                    1 - NGzl:Nz + NGzr), intent(in) &
    :: Temp, kappaE
  real(kind=real64), intent(out) :: matentries(7, x0s:x0e, x1s:x1e, x2s:x2e)
  R_PREC, intent(inout), dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, &
                                   1 - NGzl:Nz + NGzr) :: adjvec

!--------------
! locals
  integer(kind=4) :: i, j, k
  R_PREC :: c, pi, StBz, dxi, dyi, dzi, dtfac
  R_PREC :: Egf, omega, R, sigT, AGradEg, Tf
  R_PREC :: Dlim
  R_PREC :: Rmin, acoef

!=======================================================================

!!$  write(*,*) 'Entering gFLDProblem::MatrixEntries_3D routine'

  ! initialize output flag, and set matentries to have all zero values
  ier = 1
  matentries = 0.0e0_real64

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dxi = a/dx/LenUnits
  dyi = a/dy/LenUnits
  dzi = a/dz/LenUnits
  c = c_light  ! speed of light [cm/s]
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]
  pi = pi_val
  Rmin = 1.0e-20_RKIND

  ! iterate over the active domain
  do k = 1, Nz, 1
    do j = 1, Ny, 1
      do i = 1, Nx, 1

        ! initialize matrix entries
        matentries(:, i, j, k) = 0.0_RKIND
        matentries(4, i, j, k) = adjvec(i, j, k)

        !--------------
        ! x-directional limiter, lower face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i, j, k) - EgOld(i - 1, j, k))*dxi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i - 1, j, k))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i - 1, j, k))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i - 1, j, k))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on x-left Eg
        matentries(3, i, j, k) = matentries(3, i, j, k) - dtfac*Dlim*dxi*dxi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dxi*dxi

        !--------------
        ! x-directional limiter, upper face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i + 1, j, k) - EgOld(i, j, k))*dxi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i + 1, j, k))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i + 1, j, k))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i + 1, j, k))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
          acoef = 4.0_RKIND/3.0_RKIND*dxi/max(kappaE(i, j, k), 1.0e-30_RKIND)
          Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on x-right Eg
        matentries(5, i, j, k) = matentries(5, i, j, k) - dtfac*Dlim*dxi*dxi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dxi*dxi

        !--------------
        ! y-directional limiter, lower face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i, j, k) - EgOld(i, j - 1, k))*dyi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i, j - 1, k))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i, j - 1, k))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i, j - 1, k))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on y-left Eg
        matentries(2, i, j, k) = matentries(2, i, j, k) - dtfac*Dlim*dyi*dyi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dyi*dyi

        !--------------
        ! y-directional limiter, upper face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i, j + 1, k) - EgOld(i, j, k))*dyi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i, j + 1, k))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i, j + 1, k))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i, j + 1, k))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (j == Ny) .and. (yrface == 1)) then
          acoef = 4.0_RKIND/3.0_RKIND*dyi/max(kappaE(i, j, k), 1.0e-30_RKIND)
          Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on y-right Eg
        matentries(6, i, j, k) = matentries(6, i, j, k) - dtfac*Dlim*dyi*dyi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dyi*dyi

        !--------------
        ! z-directional limiter, lower face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i, j, k) - EgOld(i, j, k - 1))*dzi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i, j, k - 1))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i, j, k - 1))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i, j, k - 1))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on z-left Eg
        matentries(1, i, j, k) = matentries(1, i, j, k) - dtfac*Dlim*dzi*dzi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dzi*dzi

        !--------------
        ! z-directional limiter, upper face
        !    radiation energy gradient on face
        AGradEg = abs(EgOld(i, j, k + 1) - EgOld(i, j, k))*dzi

        !    face-centered radiation energy value
        Egf = (EgOld(i, j, k) + EgOld(i, j, k + 1))/2.0_RKIND
        Egf = max(Egf, 1.0e-30_RKIND)

        !    total extinction coeff on face
        sigT = (kappaE(i, j, k) + kappaE(i, j, k + 1))/2.0_RKIND
        sigT = max(sigT, 1.0e-30_RKIND)

        !    compute R for limiter based on LimType
        if ((LimType == 4) .or. (LimType == 2)) then
          R = AGradEg/Egf
          R = max(R, Rmin)
        else  ! all others
          !    scaling coefficient ('effective albedo' -- LP)
          Tf = (Temp(i, j, k) + Temp(i, j, k + 1))/2.0_RKIND
          omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
          omega = max(omega, 1.0e-30_RKIND)

          !    face-centered R value
          R = AGradEg/Egf/omega
          R = max(R, Rmin)  ! force away from 0 to avoid NaN
        end if

        !    compute limiter
        if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
          Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else if (LimType == 2) then  ! Larsen n=2 lim.
          Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
        else if (LimType == 3) then  ! no limiter
          Dlim = c/sigT/3.0_RKIND
        else if (LimType == 4) then  ! Zeus limiter
          Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
        else  ! standard Levermore-Pomraning (LP, 1981)
          if (R/sigT < 1.0e-4_RKIND) then
            Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
          else if (R/sigT > 20.0_RKIND) then
            Dlim = c/omega*(1.0_RKIND - sigT/R)/R
          else
            Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
          end if
        end if

        ! correct diffusion coefficient for Marshak boundaries
        if ((Model >= 20) .and. (Model < 30) .and. (k == Nz) .and. (zrface == 1)) then
          acoef = 4.0_RKIND/3.0_RKIND*dzi/max(kappaE(i, j, k), 1.0e-30_RKIND)
          Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
        end if

        !    set the relevant matrix entries. Note: the diffusive component
        !    need not be rescaled, since scaling and chain rule cancel
        !       dep. on z-right Eg
        matentries(7, i, j, k) = matentries(7, i, j, k) - dtfac*Dlim*dzi*dzi
        !       dep. on self Eg
        matentries(4, i, j, k) = matentries(4, i, j, k) + dtfac*Dlim*dzi*dzi

      end do
    end do
  end do

end subroutine gFLDProblem_MatrixEntries_3D
!=======================================================================

! Purpose & pipeline role:
!   Assembles the 2D 5-point Schur-complement diffusion matrix stencil for the gray
!   FLD linear Newton solve (gFLDProblem::lsolve), filling matentries(5, x0s:x0e,
!   x1s:x1e) [real64] over active cells 1:Nx, 1:Ny before SetNewtonBCs_2D runs.
!
! Governing equations & discretization:
!   Discretizes -dt*theta*Div(D(Eg)*Grad(Eg)) + diag(adjvec) using cell-face fluxes
!   with inverse proper spacings dxi = a/(dx*LenUnits), dyi = a/(dy*LenUnits), and
!   face-centered kappaE and EgOld (lagged at t^n; EgCur is kept for signature
!   parity). LimType selects LP (0), rational LP (1), Larsen n=2 (2), un-limited
!   1/3 (3), or Zeus (4); Models 20..29 apply the right-face Marshak correction.
!   Local StBz = 5.6704e-5 is hardcoded rather than taken from phys_const.def.
!
! Algorithm steps:
!   Step 1: Set ier = 1, zero matentries, and compute dtfac, dxi, dyi, and constants.
!   Step 2: Loop active cells (i, j), seed diagonal with adjvec, and evaluate each
!           lower/upper x and y face limiter Dlim (plus Marshak correction at i==Nx,
!           j==Ny when exterior).
!   Step 3: Accumulate off-diagonal (-dtfac*Dlim*d^2) and diagonal (+dtfac*Dlim*d^2)
!           contributions into stencil slots 1..5 (yL, xL, center, xR, yR).
!
! Residency & invariants:
!   Serial host kernel; no MPI/OpenMP. Inputs carry NG* ghost layers for neighbor
!   face averages; adjvec is intent(inout) but read-only. Returns ier = 1 always.
subroutine gFLDProblem_MatrixEntries_2D(matentries, EgCur, EgOld, Temp, &
                                 kappaE, adjvec, LimType, dt, a, theta, aUnits, LenUnits, EgUnits, &
                               dx, dy, x0s, x0e, x1s, x1e, Nx, Ny, NGxl, NGxr, NGyl, NGyr, xrface, &
                                        yrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August 10, 2007, by John Hayes; cloned 2D version from
!              original routine.
!  modified3:  December 21, 2007 by John Hayes; corrected Marshak BC.
!
!  PURPOSE: Computes the array of matrix stencil elements for the
!           Gray FLD problem,
!              -dt/a*Div(D(Eg)*Grad(Eg))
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
!
!           As the stencil has 5 non-zero elements per matrix row, we
!           set these entries over the computational domain, with the
!           proper adjustments due to the choice of limiter.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - Energy mean absorption coefficient in cell
!     adjvec     - Schur complement adjustment vector (for diagonal)
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off the limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     dt         - time step size
!     theta      - overall implicitness parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     x*{s,e}    - start/end indices of linear solver domain;
!                  typically 1:Nx for standard dims, but Dirichlet
!                  BCs may move these to 0:Nx, 1:Nx+1, etc.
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
!     matentries - array of stencil values over the active domain.
!                  Since the stencil has 7 nonzero entries, and as
!                  this array should not include ghost cells, it
!                  has dimensions (7,Nx,Ny,Nz).
!     ier        - success/failure flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

!--------------
! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xrface, x0s, x0e
  integer(kind=4), intent(in) :: Ny, NGyl, NGyr, yrface, x1s, x1e
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: dx, dy, dt, theta
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, target, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr), intent(in) &
    :: EgCur, EgOld
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr), intent(in) &
    :: Temp, kappaE
  real(kind=real64), intent(out) :: matentries(5, x0s:x0e, x1s:x1e)
  R_PREC, intent(inout), dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr) :: adjvec

!--------------
! locals
  integer(kind=4) :: i, j
  R_PREC :: c, pi, StBz, dxi, dyi, dtfac
  R_PREC :: Egf, omega, R, sigT, AGradEg, Tf
  R_PREC :: Dlim
  R_PREC :: Rmin, acoef

!=======================================================================

!!$  write(*,*) 'Entering gFLDProblem::MatrixEntries_2D routine'

  ! Step 1: initialize output flag, zero stencil, and compute metric/time shortcuts
  ier = 1
  matentries = 0.0e0_real64

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dxi = a/dx/LenUnits
  dyi = a/dy/LenUnits
  c = c_light  ! speed of light [cm/s]
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]
  pi = pi_val
  Rmin = 1.0e-20_RKIND

  ! Step 2: loop active 2D cells, seed diagonal, and evaluate face flux limiters
  do j = 1, Ny, 1
    do i = 1, Nx, 1

      ! initialize matrix entries
      matentries(:, i, j) = 0.0_RKIND
      matentries(3, i, j) = adjvec(i, j)

      !--------------
      ! x-directional limiter, lower face
      !    radiation energy gradient on face
      AGradEg = abs(EgOld(i, j) - EgOld(i - 1, j))*dxi

      !    face-centered radiation energy value
      Egf = (EgOld(i, j) + EgOld(i - 1, j))/2.0_RKIND
      Egf = max(Egf, 1.0e-30_RKIND)

      !    total extinction coeff on face
      sigT = (kappaE(i, j) + kappaE(i - 1, j))/2.0_RKIND
      sigT = max(sigT, 1.0e-30_RKIND)

      !    compute R for limiter based on LimType
      if ((LimType == 4) .or. (LimType == 2)) then
        R = AGradEg/Egf
        R = max(R, Rmin)
      else  ! all others
        !    scaling coefficient ('effective albedo' -- LP)
        Tf = (Temp(i, j) + Temp(i - 1, j))/2.0_RKIND
        omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
        omega = max(omega, 1.0e-30_RKIND)

        !    face-centered R value
        R = AGradEg/Egf/omega
        R = max(R, Rmin)  ! force away from 0 to avoid NaN
      end if

      !    compute limiter
      if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
        Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else if (LimType == 2) then  ! Larsen n=2 lim.
        Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
      else if (LimType == 3) then  ! no limiter
        Dlim = c/sigT/3.0_RKIND
      else if (LimType == 4) then  ! Zeus limiter
        Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else  ! standard Levermore-Pomraning (LP, 1981)
        if (R/sigT < 1.0e-4_RKIND) then
          Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
        else if (R/sigT > 20.0_RKIND) then
          Dlim = c/omega*(1.0_RKIND - sigT/R)/R
        else
          Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
        end if
      end if

      ! Step 3: accumulate x-left face weight (scaling and chain rule cancel)
      !       dep. on x-left Eg
      matentries(2, i, j) = matentries(2, i, j) - dtfac*Dlim*dxi*dxi
      !       dep. on self Eg
      matentries(3, i, j) = matentries(3, i, j) + dtfac*Dlim*dxi*dxi

      !--------------
      ! x-directional limiter, upper face
      !    radiation energy gradient on face
      AGradEg = abs(EgOld(i + 1, j) - EgOld(i, j))*dxi

      !    face-centered radiation energy value
      Egf = (EgOld(i, j) + EgOld(i + 1, j))/2.0_RKIND
      Egf = max(Egf, 1.0e-30_RKIND)

      !    total extinction coeff on face
      sigT = (kappaE(i, j) + kappaE(i + 1, j))/2.0_RKIND
      sigT = max(sigT, 1.0e-30_RKIND)

      !    compute R for limiter based on LimType
      if ((LimType == 4) .or. (LimType == 2)) then
        R = AGradEg/Egf
        R = max(R, Rmin)
      else  ! all others
        !    scaling coefficient ('effective albedo' -- LP)
        Tf = (Temp(i, j) + Temp(i + 1, j))/2.0_RKIND
        omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
        omega = max(omega, 1.0e-30_RKIND)

        !    face-centered R value
        R = AGradEg/Egf/omega
        R = max(R, Rmin)  ! force away from 0 to avoid NaN
      end if

      !    compute limiter
      if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
        Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else if (LimType == 2) then  ! Larsen n=2 lim.
        Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
      else if (LimType == 3) then  ! no limiter
        Dlim = c/sigT/3.0_RKIND
      else if (LimType == 4) then  ! Zeus limiter
        Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else  ! standard Levermore-Pomraning (LP, 1981)
        if (R/sigT < 1.0e-4_RKIND) then
          Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
        else if (R/sigT > 20.0_RKIND) then
          Dlim = c/omega*(1.0_RKIND - sigT/R)/R
        else
          Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
        end if
      end if

      ! correct diffusion coefficient for Marshak boundaries
      if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
        acoef = 4.0_RKIND/3.0_RKIND*dxi/max(kappaE(i, j), 1.0e-30_RKIND)
        Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
      end if

      !    set the relevant matrix entries. Note: the diffusive component
      !    need not be rescaled, since scaling and chain rule cancel
      !       dep. on x-right Eg
      matentries(4, i, j) = matentries(4, i, j) - dtfac*Dlim*dxi*dxi
      !       dep. on self Eg
      matentries(3, i, j) = matentries(3, i, j) + dtfac*Dlim*dxi*dxi

      !--------------
      ! y-directional limiter, lower face
      !    radiation energy gradient on face
      AGradEg = abs(EgOld(i, j) - EgOld(i, j - 1))*dyi

      !    face-centered radiation energy value
      Egf = (EgOld(i, j) + EgOld(i, j - 1))/2.0_RKIND
      Egf = max(Egf, 1.0e-30_RKIND)

      !    total extinction coeff on face
      sigT = (kappaE(i, j) + kappaE(i, j - 1))/2.0_RKIND
      sigT = max(sigT, 1.0e-30_RKIND)

      !    compute R for limiter based on LimType
      if ((LimType == 4) .or. (LimType == 2)) then
        R = AGradEg/Egf
        R = max(R, Rmin)
      else  ! all others
        !    scaling coefficient ('effective albedo' -- LP)
        Tf = (Temp(i, j) + Temp(i, j - 1))/2.0_RKIND
        omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
        omega = max(omega, 1.0e-30_RKIND)

        !    face-centered R value
        R = AGradEg/Egf/omega
        R = max(R, Rmin)  ! force away from 0 to avoid NaN
      end if

      !    compute limiter
      if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
        Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else if (LimType == 2) then  ! Larsen n=2 lim.
        Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
      else if (LimType == 3) then  ! no limiter
        Dlim = c/sigT/3.0_RKIND
      else if (LimType == 4) then  ! Zeus limiter
        Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else  ! standard Levermore-Pomraning lim. (LP, 1981)
        if (R/sigT < 1.0e-4_RKIND) then
          Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
        else if (R/sigT > 20.0_RKIND) then
          Dlim = c/omega*(1.0_RKIND - sigT/R)/R
        else
          Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
        end if
      end if

      !    set the relevant matrix entries. Note: the diffusive component
      !    need not be rescaled, since scaling and chain rule cancel
      !       dep. on y-left Eg
      matentries(1, i, j) = matentries(1, i, j) - dtfac*Dlim*dyi*dyi
      !       dep. on self Eg
      matentries(3, i, j) = matentries(3, i, j) + dtfac*Dlim*dyi*dyi

      !--------------
      ! y-directional limiter, upper face
      !    radiation energy gradient on face
      AGradEg = abs(EgOld(i, j + 1) - EgOld(i, j))*dyi

      !    face-centered radiation energy value
      Egf = (EgOld(i, j) + EgOld(i, j + 1))/2.0_RKIND
      Egf = max(Egf, 1.0e-30_RKIND)

      !    total extinction coeff on face
      sigT = (kappaE(i, j) + kappaE(i, j + 1))/2.0_RKIND
      sigT = max(sigT, 1.0e-30_RKIND)

      !    compute R for limiter based on LimType
      if ((LimType == 4) .or. (LimType == 2)) then
        R = AGradEg/Egf
        R = max(R, Rmin)
      else  ! all others
        !    scaling coefficient ('effective albedo' -- LP)
        Tf = (Temp(i, j) + Temp(i, j + 1))/2.0_RKIND
        omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
        omega = max(omega, 1.0e-30_RKIND)

        !    face-centered R value
        R = AGradEg/Egf/omega
        R = max(R, Rmin)  ! force away from 0 to avoid NaN
      end if

      !    compute limiter
      if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
        Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else if (LimType == 2) then  ! Larsen n=2 lim.
        Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
      else if (LimType == 3) then  ! no limiter
        Dlim = c/sigT/3.0_RKIND
      else if (LimType == 4) then  ! Zeus limiter
        Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
      else  ! standard Levermore-Pomraning (LP, 1981)
        if (R/sigT < 1.0e-4_RKIND) then
          Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
        else if (R/sigT > 20.0_RKIND) then
          Dlim = c/omega*(1.0_RKIND - sigT/R)/R
        else
          Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
        end if
      end if

      ! correct diffusion coefficient for Marshak boundaries
      if ((Model >= 20) .and. (Model < 30) .and. (j == Ny) .and. (yrface == 1)) then
        acoef = 4.0_RKIND/3.0_RKIND*dyi/max(kappaE(i, j), 1.0e-30_RKIND)
        Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
      end if

      !    set the relevant matrix entries. Note: the diffusive component
      !    need not be rescaled, since scaling and chain rule cancel
      !       dep. on y-right Eg
      matentries(5, i, j) = matentries(5, i, j) - dtfac*Dlim*dyi*dyi
      !       dep. on self Eg
      matentries(3, i, j) = matentries(3, i, j) + dtfac*Dlim*dyi*dyi

    end do
  end do

end subroutine gFLDProblem_MatrixEntries_2D
!=======================================================================

! Purpose & pipeline role:
!   Assembles the 1D 3-point Schur-complement diffusion matrix stencil for the gray
!   FLD linear Newton solve (gFLDProblem::lsolve), filling matentries(3, x0s:x0e)
!   [real64] over active cells 1:Nx before SetNewtonBCs_1D applies boundary rows.
!
! Governing equations & discretization:
!   Discretizes -dt*theta*d/dx(D(Eg)*dEg/dx) + diag(adjvec) using inverse proper
!   spacing dxi = a/(dx*LenUnits) and face-centered kappaE and EgOld (lagged at
!   t^n; EgCur is accepted for signature parity). LimType selects LP (0), rational
!   LP (1), Larsen n=2 (2), un-limited 1/3 (3), or Zeus (4); Models 20..29 apply
!   the right-face Marshak transport correction when i==Nx and xrface==1.
!   Local StBz = 5.6704e-5 is hardcoded rather than taken from phys_const.def.
!
! Algorithm steps:
!   Step 1: Set ier = 1, zero matentries, and compute dtfac, dxi, and constants.
!   Step 2: Loop active cells i = 1..Nx, seed diagonal with adjvec, and evaluate
!           lower/upper x-face flux limiters Dlim (plus Marshak correction at Nx).
!   Step 3: Accumulate off-diagonal (-dtfac*Dlim*dxi^2) and diagonal
!           (+dtfac*Dlim*dxi^2) weights into stencil slots 1..3 (xL, center, xR).
!
! Residency & invariants:
!   Serial host kernel; no MPI/OpenMP. Inputs carry NGxl/NGxr ghosts for face
!   averages; adjvec is intent(inout) but read-only. Returns ier = 1 always.
subroutine gFLDProblem_MatrixEntries_1D(matentries, EgCur, EgOld, Temp, &
                                 kappaE, adjvec, LimType, dt, a, theta, aUnits, LenUnits, EgUnits, &
                                        dx, x0s, x0e, Nx, NGxl, NGxr, xrface, Model, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       September, 2006
!  modified1:  July 20, 2007, by John Hayes; applying transport correction
!              to diffusion coefficients on external boundaries.
!  modified2:  August 10, 2007, by John Hayes; cloned 1D version from
!              original routine.
!  modified3:  December 21, 2007 by John Hayes; corrected Marshak BC.
!
!  PURPOSE: Computes the array of matrix stencil elements for the
!           Gray FLD problem,
!              -dt/a*Div(D(Eg)*Grad(Eg))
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
!
!           As the stencil has 5 non-zero elements per matrix row, we
!           set these entries over the computational domain, with the
!           proper adjustments due to the choice of limiter.
!
!  INPUTS:
!     EgCur      - Gray radiation energy density
!     EgOld      - Gray radiation energy density (old time step)
!     Temp       - fluid temperature
!     kappaE     - Energy mean absorption coefficient in cell
!     adjvec     - Schur complement adjustment vector (for diagonal)
!     LimType    - integer(kind=4) flag denoting type of flux limiter:
!                       0 -> standard Levermore-Pomraning lim. (LP, 1981)
!                       1 -> rational approx. to LP lim. (LP, 1981)
!                       2 -> Larsen n=2 limiter
!                       3 -> turns off the limiter (constant of 1/3)
!                       4 -> Zeus limiter
!     a          - cosmological expansion parameter
!     dt         - time step size
!     theta      - overall implicitness parameter
!     *Units     - variable scaling constants
!     dx,dy,dz   - mesh spacing in each direction
!     x*{s,e}    - start/end indices of linear solver domain;
!                  typically 1:Nx for standard dims, but Dirichlet
!                  BCs may move these to 0:Nx, 1:Nx+1, etc.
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
!     matentries - array of stencil values over the active domain.
!                  Since the stencil has 7 nonzero entries, and as
!                  this array should not include ghost cells, it
!                  has dimensions (7,Nx,Ny,Nz).
!     ier        - success/failure flag (0->failure, 1->success)
!
!  EXTERNALS:
!
!  LOCALS:
!
!=======================================================================
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

!--------------
! argument declarations
  integer(kind=4), intent(in) :: LimType
  integer(kind=4), intent(in) :: Nx, NGxl, NGxr, xrface, x0s, x0e
  integer(kind=4), intent(in) :: Model
  integer(kind=4), intent(out) :: ier
  P_PREC, intent(in) :: a
  R_PREC, intent(in) :: dx, dt, theta
  R_PREC, intent(in) :: aUnits, LenUnits, EgUnits
  R_PREC, intent(in), target, dimension(1 - NGxl:Nx + NGxr) :: EgCur, EgOld
  R_PREC, intent(in), dimension(1 - NGxl:Nx + NGxr) :: Temp, kappaE
  real(kind=real64), intent(out) :: matentries(3, x0s:x0e)
  R_PREC, intent(inout), dimension(1 - NGxl:Nx + NGxr) :: adjvec

!--------------
! locals
  integer(kind=4) :: i
  R_PREC :: c, pi, StBz, dxi, dtfac
  R_PREC :: Egf, omega, R, sigT, AGradEg, Tf
  R_PREC :: Dlim
  R_PREC :: Rmin, acoef

!=======================================================================

!!$  write(*,*) 'Entering gFLDProblem::MatrixEntries_1D routine'

  ! Step 1: initialize output flag, zero stencil, and compute metric/time shortcuts
  ier = 1
  matentries = 0.0e0_real64

  ! set shortcut values
  dtfac = dt*theta  ! time step conversion factor
  dxi = a/dx/LenUnits
  c = c_light  ! speed of light [cm/s]
  StBz = 5.6704e-5_RKIND  ! Stefan-Boltzmann constant [ergs/(s cm^2 K^4)]
  pi = pi_val
  Rmin = 1.0e-20_RKIND

  ! Step 2: loop active 1D cells, seed diagonal, and evaluate x-face flux limiters
  do i = 1, Nx, 1

    ! initialize matrix entries
    matentries(:, i) = 0.0_RKIND
    matentries(2, i) = adjvec(i)

    !--------------
    ! x-directional limiter, lower face
    !    radiation energy gradient on face
    AGradEg = abs(EgOld(i) - EgOld(i - 1))*dxi

    !    face-centered radiation energy value
    Egf = (EgOld(i) + EgOld(i - 1))/2.0_RKIND
    Egf = max(Egf, 1.0e-30_RKIND)

    !    total extinction coeff on face
    sigT = (kappaE(i) + kappaE(i - 1))/2.0_RKIND
    sigT = max(sigT, 1.0e-30_RKIND)

    !    compute R for limiter based on LimType
    if ((LimType == 4) .or. (LimType == 2)) then
      R = AGradEg/Egf
      R = max(R, Rmin)
    else  ! all others
      !    scaling coefficient ('effective albedo' -- LP)
      Tf = (Temp(i) + Temp(i - 1))/2.0_RKIND
      omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
      omega = max(omega, 1.0e-30_RKIND)

      !    face-centered R value
      R = AGradEg/Egf/omega
      R = max(R, Rmin)  ! force away from 0 to avoid NaN
    end if

    !    compute limiter
    if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
      Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
    else if (LimType == 2) then  ! Larsen n=2 lim.
      Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
    else if (LimType == 3) then  ! no limiter
      Dlim = c/sigT/3.0_RKIND
    else if (LimType == 4) then  ! Zeus limiter
      Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
    else  ! standard Levermore-Pomraning (LP, 1981)
      if (R/sigT < 1.0e-4_RKIND) then
        Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
      else if (R/sigT > 20.0_RKIND) then
        Dlim = c/omega*(1.0_RKIND - sigT/R)/R
      else
        Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
      end if
    end if

    ! Step 3: accumulate x-left face weight (scaling and chain rule cancel)
    !       dep. on x-left Eg
    matentries(1, i) = matentries(1, i) - dtfac*Dlim*dxi*dxi
    !       dep. on self Eg
    matentries(2, i) = matentries(2, i) + dtfac*Dlim*dxi*dxi

    !--------------
    ! x-directional limiter, upper face
    !    radiation energy gradient on face
    AGradEg = abs(EgOld(i + 1) - EgOld(i))*dxi

    !    face-centered radiation energy value
    Egf = (EgOld(i) + EgOld(i + 1))/2.0_RKIND
    Egf = max(Egf, 1.0e-30_RKIND)

    !    total extinction coeff on face
    sigT = (kappaE(i) + kappaE(i + 1))/2.0_RKIND
    sigT = max(sigT, 1.0e-30_RKIND)

    !    compute R for limiter based on LimType
    if ((LimType == 4) .or. (LimType == 2)) then
      R = AGradEg/Egf
      R = max(R, Rmin)
    else  ! all others
      !    scaling coefficient ('effective albedo' -- LP)
      Tf = (Temp(i) + Temp(i + 1))/2.0_RKIND
      omega = (4.0_RKIND*StBz/c*Tf**4)/Egf/EgUnits
      omega = max(omega, 1.0e-30_RKIND)

      !    face-centered R value
      R = AGradEg/Egf/omega
      R = max(R, Rmin)  ! force away from 0 to avoid NaN
    end if

    !    compute limiter
    if (LimType == 1) then  ! rational approx. to LP lim. (LP, 1981)
      Dlim = c/omega*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
    else if (LimType == 2) then  ! Larsen n=2 lim.
      Dlim = c/sqrt((3.0_RKIND*sigT)**2 + R**2)
    else if (LimType == 3) then  ! no limiter
      Dlim = c/sigT/3.0_RKIND
    else if (LimType == 4) then  ! Zeus limiter
      Dlim = c*(2.0_RKIND*sigT + R)/(6.0_RKIND*sigT*sigT + 3.0_RKIND*sigT*R + R*R)
    else  ! standard Levermore-Pomraning (LP, 1981)
      if (R/sigT < 1.0e-4_RKIND) then
        Dlim = c/omega*(1.0_RKIND/3.0_RKIND - (R/sigT)**2/45.0_RKIND)/sigT
      else if (R/sigT > 20.0_RKIND) then
        Dlim = c/omega*(1.0_RKIND - sigT/R)/R
      else
        Dlim = c/omega*(1.0_RKIND/tanh(R/sigT) - sigT/R)/R
      end if
    end if

    ! correct diffusion coefficient for Marshak boundaries
    if ((Model >= 20) .and. (Model < 30) .and. (i == Nx) .and. (xrface == 1)) then
      acoef = 4.0_RKIND/3.0_RKIND*dxi/max(kappaE(i), 1.0e-30_RKIND)
      Dlim = 2.0_RKIND*Dlim/(1.0_RKIND + acoef)
    end if

    !    set the relevant matrix entries. Note: the diffusive component
    !    need not be rescaled, since scaling and chain rule cancel
    !       dep. on x-right Eg
    matentries(3, i) = matentries(3, i) - dtfac*Dlim*dxi*dxi
    !       dep. on self Eg
    matentries(2, i) = matentries(2, i) + dtfac*Dlim*dxi*dxi

  end do

end subroutine gFLDProblem_MatrixEntries_1D
!=======================================================================
