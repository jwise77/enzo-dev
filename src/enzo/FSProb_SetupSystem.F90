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
subroutine FSProb_SetupSystem(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                              kappa_arr, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, lUn0, &
                              rUn, rUn0, nUn, nUn0, rank, dx, dy, dz, BCXl, BCXr, BCYl, BCYr, &
                              BCZl, BCZr, x0s, x0e, x1s, x1e, x2s, x2e, Nx, Ny, Nz, NGxl, NGxr, &
                              NGyl, NGyr, NGzl, NGzr, xlface, xrface, ylface, yrface, zlface, &
                              zrface, ier)
!=======================================================================
!  written by: Daniel R. Reynolds
!  date:       January 2010
!  modified:
!
!  PURPOSE: Computes the array of matrix stencil elements and vector of
!           rhs entries for the free-streaming radiation problem,
!              dot(E) - Div(c*E*sign(grad(E))) + adot/a*E + kappa*E = eta
!           where we have the [small] parameter
!              kappa = absorption coefficient (can be array-valued).
!           As the stencil has {7,5,3} non-zero elements per matrix row
!           (depending on whether the problem is 3D, 2D or 1D), we
!           set these entries over the computational domain.
!
!           We in fact solve a scaled version of the equation.  Since
!           the values of E are in fact in normalized units
!           (E_true = E*rUn), we must scale eta by rUn to achieve the
!           correct equation.  Moreover, we do not solve the equation
!           directly, and instead solve for a correction to the current
!           state such that the corrected solution satisfies the above
!           equations.  This helps with enforcement of boundary conditions,
!           since they may be directly placed into the current state, and
!           the corrections need only refrain from interfering.
!
!  INPUTS:
!     E,E0       - Free-streaming radiation energy density (new & old time steps)
!     kappa_h2on - 0 -> use constant opacity
!                  1 -> use spatially dependent opacity
!     kappa_c    - opacity (constant)
!     kappa_arr  - opacity (spatially dependent)
!     eta        - spatially-dependent emissivity source
!     dt         - time step size
!     a,a0       - cosmological expansion factor (new and old time steps)
!     adot,adot0 - da/dt and da0/dt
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
!     *{l,r}face - integer(kind=4) flag denoting whether direction/face
!                  is external to the domain (0->int, 1->ext)
!
!     Note: the vector inputs are of size (Nx + NGxl + NGxr) in
!     the x-direction, others are similar.
!
!  OUTPUT ARGUMENTS:
!     mat - array of stencil values over the active domain.
!                  Since the stencil has 7 nonzero entries, and as
!                  this array should not include ghost cells, it
!                  has dimensions (7,x0s:x0e,x1s:x1e,x2s:x2e).
!     rhs - array of rhs values over the active domain.  As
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
  integer(kind=4), intent(in) :: rank, kappa_h2on
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: BCZl, BCZr, x2s, x2e, Nz, NGzl, NGzr, zlface, zrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: kappa_c, dt, theta, dx, dy, dz
  R_PREC, intent(in) :: lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, intent(in) :: E(*), E0(*), eta(*), kappa_arr(*)
  real(kind=real64), intent(out) :: mat(*)
  real(kind=real64), intent(out) :: rhs(*)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !=======================================================================

  ! call the apprpriate routine based on rank
  if (rank == 3) then

    call FSProb_SetupSystem3D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                              kappa_arr, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, &
                              lUn0, rUn, rUn0, nUn, nUn0, dx, dy, dz, BCXl, BCXr, BCYl, BCYr, &
                              BCZl, BCZr, x0s, x0e, x1s, x1e, x2s, x2e, Nx, Ny, Nz, NGxl, NGxr, &
                              NGyl, NGyr, NGzl, NGzr, xlface, xrface, ylface, yrface, zlface, &
                              zrface, ier)

  else if (rank == 2) then

    call FSProb_SetupSystem2D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                              kappa_arr, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, &
                              lUn0, rUn, rUn0, nUn, nUn0, dx, dy, BCXl, BCXr, BCYl, BCYr, x0s, &
                              x0e, x1s, x1e, Nx, Ny, NGxl, NGxr, NGyl, NGyr, xlface, xrface, &
                              ylface, yrface, ier)

  else if (rank == 1) then

    call FSProb_SetupSystem1D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                              kappa_arr, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, &
                              lUn0, rUn, rUn0, nUn, nUn0, dx, BCXl, BCXr, x0s, x0e, Nx, NGxl, &
                              NGxr, xlface, xrface, ier)

  else
    write (error_unit, *) "FSProb_SetupSystem error: illegal rank =", rank
  end if

end subroutine FSProb_SetupSystem
!=======================================================================
!
!  3D free-streaming radiation linear system assembly (written by Daniel R. Reynolds, Jan 2010).
!
!  Purpose & pipeline role:
!    Assembles the 7-point structured linear system mat * dE = rhs for the correction dE to the
!    current free-streaming radiation iterate E, and returns the local squared residual norm
!    rhsnorm for the implicit solver driver FSProb::SetupSystem.
!
!  Governing physics & discretization:
!    Discretizes the theta-method free-streaming radiation equation
!      dE/dt - Div(c*E*sign(grad(E))) + (adot/a + kappa)*E = eta
!    in scaled comoving code units (E_phys = E*rUn, physical inverse cell widths dxi = a/(dx*lUn),
!    dyi = a/(dy*lUn), dzi = a/(dz*lUn), old-time dxi0/dyi0/dzi0, and kap0 = kap*(nUn0/nUn)).
!    The propagation unit vector Edir is formed from central differences of E0 normalized by
!    max(|E0|, 1e-30), floored per axis at eps*Emax (eps = 1e-12) so multigrid smoothers retain
!    coupling in all directions, and normalized. First-order upwind advection along Edir is
!    stabilized with artificial diffusion mu = 1e-2 / (dxi + dyi + dzi), scaled by the
!    speed of light.
!    Stencil weights mat(1..7, i, j, k) follow (-z, -y, -x, center, +x, +y, +z) order.
!
!  Algorithm steps:
!    Step 1: Zero mat/rhs, set ier = 1, and precompute theta, expansion, and metric factors.
!    Step 2: Sweep active cells (1:Nx, 1:Ny, 1:Nz) to fill the 7-point stencil and rhs.
!    Step 3: Apply Dirichlet (identity row, zero rhs) and Neumann (face fold) BCs on faces.
!    Step 4: Compute local unreduced sum-of-squares rhsnorm = sum(rhs*rhs).
!
!  MPI / OpenMP / GPU residency & invariants:
!    Runs serially on the host CPU over the rank-local subdomain with pre-filled ghost zones;
!    performs no MPI calls (caller reduces rhsnorm and takes sqrt). Sets ier = 1 on completion.
subroutine FSProb_SetupSystem3D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                               kappa, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, lUn0, rUn, &
                                rUn0, nUn, nUn0, dx, dy, dz, BCXl, BCXr, BCYl, BCYr, BCZl, BCZr, &
                                x0s, x0e, x1s, x1e, x2s, x2e, Nx, Ny, Nz, NGxl, NGxr, NGyl, NGyr, &
                                NGzl, NGzr, xlface, xrface, ylface, yrface, zlface, zrface, ier)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: kappa_h2on
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  integer(kind=4), intent(in) :: BCZl, BCZr, x2s, x2e, Nz, NGzl, NGzr, zlface, zrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: kappa_c, dt, theta, dx, dy, dz
  R_PREC, intent(in) :: lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr, 1 - NGzl:Nz + NGzr), intent(in) &
    :: E, E0, eta, kappa
  real(kind=real64), intent(out) :: mat(7, x0s:x0e, x1s:x1e, x2s:x2e)
  real(kind=real64), intent(out) :: rhs(x0s:x0e, x1s:x1e, x2s:x2e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i, j, k
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eps, mu
  real(kind=real64) :: c, dxi, dxi0, dyi, dyi0, dzi, dzi0
  real(kind=real64) :: afac, afac0, Emax, delta_nU
  real(kind=real64) :: Edir(3)
  real(kind=real64) :: E0d_x, Ed_x, E0d_y, Ed_y, E0d_z, Ed_z

!=======================================================================

  ! Step 1: Zero mat/rhs, set ier = 1, and precompute theta, expansion, and metric factors.
  mat = 0.0e0_real64
  rhs = 0.0e0_real64
  ier = 1

  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0e0_real64 - theta)  ! time step conversion factor
  afac = adot/a  ! expansion factor (new time)
  afac0 = adot0/a0  ! expansion factor (old time)
  c = c_light  ! speed of light [cm/s]
  dxi = a/dx/lUn
  dyi = a/dy/lUn
  dzi = a/dz/lUn
  dxi0 = a0/dx/lUn0
  dyi0 = a0/dy/lUn0
  dzi0 = a0/dz/lUn0
  eps = 1.0e-12_real64
  mu = 1.0e-2_real64/(dxi + dyi + dzi)  ! artificial viscosity (multiplied by c)
  delta_nU = nUn0/nUn

  ! Step 2: Sweep active cells (1:Nx, 1:Ny, 1:Nz) to fill the 7-point stencil and rhs.
  do k = 1, Nz, 1
    do j = 1, Ny, 1
      do i = 1, Nx, 1

        ! compute direction of radiation propagation,
        ! correcting for case of zero gradients (need a
        ! a nonzero in each direction for MG solver)
        Edir = [(E0(i + 1, j, k) - E0(i - 1, j, k))*0.5e0_real64, &
                (E0(i, j + 1, k) - E0(i, j - 1, k))*0.5e0_real64, &
                (E0(i, j, k + 1) - E0(i, j, k - 1))*0.5e0_real64]/max(abs(E0(i, j, k)), &
                                                                      1.0e-30_real64)
        Emax = max(maxval(abs(Edir)), eps*1.0e-3_real64)
        Edir(1) = sign(max(abs(Edir(1)), eps*Emax), Edir(1))
        Edir(2) = sign(max(abs(Edir(2)), eps*Emax), Edir(2))
        Edir(3) = sign(max(abs(Edir(3)), eps*Emax), Edir(3))
        Edir = Edir/sqrt(Edir(1)**2 + Edir(2)**2 + Edir(3)**2)

        ! compute the cell-centered opacity
        if (kappa_h2on == 1) then
          kap = kappa(i, j, k)
        else
          kap = kappa_c
        end if
        kap0 = kap*delta_nU

        ! initialize matrix/rhs at this point
        mat(1, i, j, k) = -dtfac*c*mu*dzi*dzi
        mat(2, i, j, k) = -dtfac*c*mu*dyi*dyi
        mat(3, i, j, k) = -dtfac*c*mu*dxi*dxi
        mat(4, i, j, k) = 1.0e0_real64 + dtfac*(afac + kap + c*mu*2.0e0_real64* &
                                                (dxi*dxi + dyi*dyi + dzi*dzi))
        mat(5, i, j, k) = -dtfac*c*mu*dxi*dxi
        mat(6, i, j, k) = -dtfac*c*mu*dyi*dyi
        mat(7, i, j, k) = -dtfac*c*mu*dzi*dzi
        rhs(i, j, k) = (dtfac/rUn + dtfac0/rUn0)*eta(i, j, k) &
                       + (1.0e0_real64 - dtfac0*(afac0 + kap0))*E0(i, j, k) &
                       - (1.0e0_real64 + dtfac*(afac + kap))*E(i, j, k)

        !--------------
        ! z-directional differencing
        !    compute direction of radiation propagation
        !    and gradients of old E and guess
        if (Edir(3) < 0.0e0_real64) then  ! left
          E0d_z = Edir(3)*(E0(i, j, k) - E0(i, j, k - 1))*dzi0
          Ed_z = Edir(3)*(E(i, j, k) - E(i, j, k - 1))*dzi
          mat(1, i, j, k) = mat(1, i, j, k) + Edir(3)*dtfac*c*dzi
          mat(4, i, j, k) = mat(4, i, j, k) - Edir(3)*dtfac*c*dzi
        else  ! right
          E0d_z = Edir(3)*(E0(i, j, k + 1) - E0(i, j, k))*dzi0
          Ed_z = Edir(3)*(E(i, j, k + 1) - E(i, j, k))*dzi
          mat(7, i, j, k) = mat(7, i, j, k) - Edir(3)*dtfac*c*dzi
          mat(4, i, j, k) = mat(4, i, j, k) + Edir(3)*dtfac*c*dzi
        end if
        E0d_z = E0d_z + mu*(E0(i, j, k + 1) - 2.0e0_real64*E0(i, j, k) + E0(i, j, k - 1))*dzi0*dzi0
        Ed_z = Ed_z + mu*(E(i, j, k + 1) - 2.0e0_real64*E(i, j, k) + E(i, j, k - 1))*dzi*dzi
        rhs(i, j, k) = rhs(i, j, k) + c*dtfac0*E0d_z + c*dtfac*Ed_z

        !--------------
        ! y-directional differencing
        !    compute direction of radiation propagation
        !    and gradients of old E and guess
        if (Edir(2) < 0.0e0_real64) then  ! left
          E0d_y = Edir(2)*(E0(i, j, k) - E0(i, j - 1, k))*dyi0
          Ed_y = Edir(2)*(E(i, j, k) - E(i, j - 1, k))*dyi
          mat(2, i, j, k) = mat(2, i, j, k) + Edir(2)*dtfac*c*dyi
          mat(4, i, j, k) = mat(4, i, j, k) - Edir(2)*dtfac*c*dyi
        else  ! right
          E0d_y = Edir(2)*(E0(i, j + 1, k) - E0(i, j, k))*dyi0
          Ed_y = Edir(2)*(E(i, j + 1, k) - E(i, j, k))*dyi
          mat(6, i, j, k) = mat(6, i, j, k) - Edir(2)*dtfac*c*dyi
          mat(4, i, j, k) = mat(4, i, j, k) + Edir(2)*dtfac*c*dyi
        end if
        E0d_y = E0d_y + mu*(E0(i, j + 1, k) - 2.0e0_real64*E0(i, j, k) + E0(i, j - 1, k))*dyi0*dyi0
        Ed_y = Ed_y + mu*(E(i, j + 1, k) - 2.0e0_real64*E(i, j, k) + E(i, j - 1, k))*dyi*dyi
        rhs(i, j, k) = rhs(i, j, k) + c*dtfac0*E0d_y + c*dtfac*Ed_y

        !--------------
        ! x-directional differencing
        !    compute direction of radiation propagation
        !    and gradients of old E and guess
        if (Edir(1) < 0.0e0_real64) then  ! left
          E0d_x = Edir(1)*(E0(i, j, k) - E0(i - 1, j, k))*dxi0
          Ed_x = Edir(1)*(E(i, j, k) - E(i - 1, j, k))*dxi
          mat(3, i, j, k) = mat(3, i, j, k) + Edir(1)*dtfac*c*dxi
          mat(4, i, j, k) = mat(4, i, j, k) - Edir(1)*dtfac*c*dxi
        else  ! right
          E0d_x = Edir(1)*(E0(i + 1, j, k) - E0(i, j, k))*dxi0
          Ed_x = Edir(1)*(E(i + 1, j, k) - E(i, j, k))*dxi
          mat(5, i, j, k) = mat(5, i, j, k) - Edir(1)*dtfac*c*dxi
          mat(4, i, j, k) = mat(4, i, j, k) + Edir(1)*dtfac*c*dxi
        end if
        E0d_x = E0d_x + mu*(E0(i + 1, j, k) - 2.0e0_real64*E0(i, j, k) + E0(i - 1, j, k))*dxi0*dxi0
        Ed_x = Ed_x + mu*(E(i + 1, j, k) - 2.0e0_real64*E(i, j, k) + E(i - 1, j, k))*dxi*dxi
        rhs(i, j, k) = rhs(i, j, k) + c*dtfac0*E0d_x + c*dtfac*Ed_x

      end do
    end do
  end do

  ! Step 3: Apply Dirichlet (identity row, zero rhs) and Neumann (face fold) BCs on faces.
  !    z-left face
  if (zlface == 1) then
    ! Dirichlet
    if (BCZl == 1) then
      k = x2s
      do j = 1, Ny
        do i = 1, Nx
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCZl == 2) then
      k = x2s
      do j = 1, Ny
        do i = 1, Nx
          mat(4, i, j, k) = mat(4, i, j, k) + mat(1, i, j, k)
          mat(1, i, j, k) = 0.0e0_real64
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
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCYl == 2) then
      j = x1s
      do k = 1, Nz
        do i = 1, Nx
          mat(4, i, j, k) = mat(4, i, j, k) + mat(2, i, j, k)
          mat(2, i, j, k) = 0.0e0_real64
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
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      do k = 1, Nz
        do j = 1, Ny
          mat(4, i, j, k) = mat(4, i, j, k) + mat(3, i, j, k)
          mat(3, i, j, k) = 0.0e0_real64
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
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      do k = 1, Nz
        do j = 1, Ny
          mat(4, i, j, k) = mat(4, i, j, k) + mat(5, i, j, k)
          mat(5, i, j, k) = 0.0e0_real64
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
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCYr == 2) then
      j = x1e
      do k = 1, Nz
        do i = 1, Nx
          mat(4, i, j, k) = mat(4, i, j, k) + mat(6, i, j, k)
          mat(6, i, j, k) = 0.0e0_real64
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
          mat(:, i, j, k) = 0.0e0_real64
          mat(4, i, j, k) = 1.0e0_real64
          rhs(i, j, k) = 0.0e0_real64
        end do
      end do
      ! Neumann
    else if (BCZr == 2) then
      k = x2e
      do j = 1, Ny
        do i = 1, Nx
          mat(4, i, j, k) = mat(4, i, j, k) + mat(7, i, j, k)
          mat(7, i, j, k) = 0.0e0_real64
        end do
      end do
    end if
  end if

  ! Step 4: Compute local unreduced sum-of-squares rhsnorm = sum(rhs*rhs).
  rhsnorm = sum(rhs*rhs)

end subroutine FSProb_SetupSystem3D
!=======================================================================
!
!  2D free-streaming radiation linear system assembly (written by Daniel R. Reynolds, Jan 2010).
!
!  Purpose & pipeline role:
!    Assembles the 5-point structured linear system mat * dE = rhs for the correction dE to the
!    current free-streaming radiation iterate E, and returns the local squared residual norm
!    rhsnorm for the implicit solver driver FSProb::SetupSystem.
!
!  Governing physics & discretization:
!    Discretizes the 2D theta-method free-streaming radiation equation in scaled comoving code
!    units (E_phys = E*rUn, physical inverse cell widths dxi = a/(dx*lUn), dyi = a/(dy*lUn),
!    old-time dxi0/dyi0, and kap0 = kap*(nUn0/nUn)). The propagation unit vector Edir uses
!    dxi/dyi-scaled central differences of E0 normalized by max(|E0|, 1e-30), floored per axis
!    at eps*Emax (eps = 1e-12) for multigrid coupling, and normalized. Upwind advection along
!    Edir is stabilized with artificial diffusion mu = 1e-2 / (dxi + dyi), scaled by the
!    speed of light.
!    Stencil weights mat(1..5, i, j) follow (-y, -x, center, +x, +y) order.
!
!  Algorithm steps:
!    Step 1: Zero mat/rhs, set ier = 1, and precompute theta, expansion, and metric factors.
!    Step 2: Sweep active cells (1:Nx, 1:Ny) to fill the 5-point stencil and rhs.
!    Step 3: Apply Dirichlet (identity row, zero rhs) and Neumann (face fold) BCs on faces.
!    Step 4: Compute local unreduced sum-of-squares rhsnorm = sum(rhs*rhs).
!
!  MPI / OpenMP / GPU residency & invariants:
!    Runs serially on the host CPU over the rank-local 2D subdomain with pre-filled ghost zones;
!    performs no MPI calls (caller reduces rhsnorm and takes sqrt). Sets ier = 1 on completion.
subroutine FSProb_SetupSystem2D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                               kappa, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, lUn0, rUn, &
                                rUn0, nUn, nUn0, dx, dy, BCXl, BCXr, BCYl, BCYr, x0s, x0e, x1s, &
                           x1e, Nx, Ny, NGxl, NGxr, NGyl, NGyr, xlface, xrface, ylface, yrface, ier)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: kappa_h2on
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  integer(kind=4), intent(in) :: BCYl, BCYr, x1s, x1e, Ny, NGyl, NGyr, ylface, yrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: kappa_c, dt, theta, dx, dy
  R_PREC, intent(in) :: lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr, 1 - NGyl:Ny + NGyr), intent(in) :: E, E0, eta, kappa
  real(kind=real64), intent(out) :: mat(5, x0s:x0e, x1s:x1e)
  real(kind=real64), intent(out) :: rhs(x0s:x0e, x1s:x1e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i, j
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eps, mu
  real(kind=real64) :: c, dxi, dxi0, dyi, dyi0
  real(kind=real64) :: afac, afac0, Emax, delta_nU
  real(kind=real64) :: Edir(2)
  real(kind=real64) :: E0d_x, Ed_x, E0d_y, Ed_y

!=======================================================================

  ! Step 1: Zero mat/rhs, set ier = 1, and precompute theta, expansion, and metric factors.
  mat = 0.0e0_real64
  rhs = 0.0e0_real64
  ier = 1

  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0e0_real64 - theta)  ! time step conversion factor
  afac = adot/a  ! expansion factor (new time)
  afac0 = adot0/a0  ! expansion factor (old time)
  c = c_light  ! speed of light [cm/s]
  dxi = a/dx/lUn
  dyi = a/dy/lUn
  dxi0 = a0/dx/lUn0
  dyi0 = a0/dy/lUn0
  eps = 1.0e-12_real64
  mu = 1.0e-2_real64/(dxi + dyi)  ! artificial viscosity (multiplied by c)
  delta_nU = nUn0/nUn

  ! Step 2: Sweep active cells (1:Nx, 1:Ny) to fill the 5-point stencil and rhs.
  do j = 1, Ny, 1
    do i = 1, Nx, 1

      ! compute direction of radiation propagation,
      ! correcting for case of zero gradients (need at least
      ! a bit of diffusion in each direction for MG solver)
      Edir = [(E0(i + 1, j) - E0(i - 1, j))*0.5e0_real64*dxi, &
              (E0(i, j + 1) - E0(i, j - 1))*0.5e0_real64*dyi]/max(abs(E0(i, j)), &
                                                                  1.0e-30_real64)
      Emax = max(maxval(abs(Edir)), eps*1.0e-3_real64)
      Edir(1) = sign(max(abs(Edir(1)), eps*Emax), Edir(1))
      Edir(2) = sign(max(abs(Edir(2)), eps*Emax), Edir(2))
      Edir = Edir/sqrt(Edir(1)**2 + Edir(2)**2)

      ! compute the cell-centered opacity
      if (kappa_h2on == 1) then
        kap = kappa(i, j)
      else
        kap = kappa_c
      end if
      kap0 = kap*delta_nU

      ! initialize matrix/rhs at this point
      mat(1, i, j) = -dtfac*c*mu*dyi*dyi
      mat(2, i, j) = -dtfac*c*mu*dxi*dxi
      mat(3, i, j) = 1.0e0_real64 + dtfac*(afac + kap &
                                           + c*mu*2.0e0_real64*(dxi*dxi + dyi*dyi))
      mat(4, i, j) = -dtfac*c*mu*dxi*dxi
      mat(5, i, j) = -dtfac*c*mu*dyi*dyi
      rhs(i, j) = (dtfac/rUn + dtfac0/rUn0)*eta(i, j) &
                  + (1.0e0_real64 - dtfac0*(afac0 + kap0))*E0(i, j) &
                  - (1.0e0_real64 + dtfac*(afac + kap))*E(i, j)

      !--------------
      ! y-directional differencing
      !    compute direction of radiation propagation
      !    and gradients of old E and guess
      if (Edir(2) < 0.0e0_real64) then  ! left
        E0d_y = Edir(2)*(E0(i, j) - E0(i, j - 1))*dyi0
        Ed_y = Edir(2)*(E(i, j) - E(i, j - 1))*dyi
        mat(1, i, j) = mat(1, i, j) + Edir(2)*dtfac*c*dyi
        mat(3, i, j) = mat(3, i, j) - Edir(2)*dtfac*c*dyi
      else  ! right
        E0d_y = Edir(2)*(E0(i, j + 1) - E0(i, j))*dyi0
        Ed_y = Edir(2)*(E(i, j + 1) - E(i, j))*dyi
        mat(5, i, j) = mat(5, i, j) - Edir(2)*dtfac*c*dyi
        mat(3, i, j) = mat(3, i, j) + Edir(2)*dtfac*c*dyi
      end if
      E0d_y = E0d_y + mu*(E0(i, j + 1) - 2.0e0_real64*E0(i, j) + E0(i, j - 1))*dyi0*dyi0
      Ed_y = Ed_y + mu*(E(i, j + 1) - 2.0e0_real64*E(i, j) + E(i, j - 1))*dyi*dyi
      rhs(i, j) = rhs(i, j) + c*dtfac0*E0d_y + c*dtfac*Ed_y

      !--------------
      ! x-directional differencing
      !    compute direction of radiation propagation
      !    and gradients of old E and guess
      if (Edir(1) < 0.0e0_real64) then  ! left
        E0d_x = Edir(1)*(E0(i, j) - E0(i - 1, j))*dxi0
        Ed_x = Edir(1)*(E(i, j) - E(i - 1, j))*dxi
        mat(2, i, j) = mat(2, i, j) + Edir(1)*dtfac*c*dxi
        mat(3, i, j) = mat(3, i, j) - Edir(1)*dtfac*c*dxi
      else  ! right
        E0d_x = Edir(1)*(E0(i + 1, j) - E0(i, j))*dxi0
        Ed_x = Edir(1)*(E(i + 1, j) - E(i, j))*dxi
        mat(4, i, j) = mat(4, i, j) - Edir(1)*dtfac*c*dxi
        mat(3, i, j) = mat(3, i, j) + Edir(1)*dtfac*c*dxi
      end if
      E0d_x = E0d_x + mu*(E0(i + 1, j) - 2.0e0_real64*E0(i, j) + E0(i - 1, j))*dxi0*dxi0
      Ed_x = Ed_x + mu*(E(i + 1, j) - 2.0e0_real64*E(i, j) + E(i - 1, j))*dxi*dxi
      rhs(i, j) = rhs(i, j) + c*dtfac0*E0d_x + c*dtfac*Ed_x

    end do
  end do

  ! Step 3: Apply Dirichlet (identity row, zero rhs) and Neumann (face fold) BCs on faces.
  !    y-left face
  if (ylface == 1) then
    ! Dirichlet
    if (BCYl == 1) then
      j = x1s
      do i = 1, Nx
        mat(:, i, j) = 0.0e0_real64
        mat(3, i, j) = 1.0e0_real64
        rhs(i, j) = 0.0e0_real64
      end do
      ! Neumann
    else if (BCYl == 2) then
      j = x1s
      do i = 1, Nx
        mat(3, i, j) = mat(3, i, j) + mat(1, i, j)
        mat(1, i, j) = 0.0e0_real64
      end do
    end if
  end if

  !    x-left face
  if (xlface == 1) then
    ! Dirichlet
    if (BCXl == 1) then
      i = x0s
      do j = 1, Ny
        mat(:, i, j) = 0.0e0_real64
        mat(3, i, j) = 1.0e0_real64
        rhs(i, j) = 0.0e0_real64
      end do
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      do j = 1, Ny
        mat(3, i, j) = mat(3, i, j) + mat(2, i, j)
        mat(2, i, j) = 0.0e0_real64
      end do
    end if
  end if

  !    x-right face
  if (xrface == 1) then
    ! Dirichlet
    if (BCXr == 1) then
      i = x0e
      do j = 1, Ny
        mat(:, i, j) = 0.0e0_real64
        mat(3, i, j) = 1.0e0_real64
        rhs(i, j) = 0.0e0_real64
      end do
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      do j = 1, Ny
        mat(3, i, j) = mat(3, i, j) + mat(4, i, j)
        mat(4, i, j) = 0.0e0_real64
      end do
    end if
  end if

  !    y-right face
  if (yrface == 1) then
    ! Dirichlet
    if (BCYr == 1) then
      j = x1e
      do i = 1, Nx
        mat(:, i, j) = 0.0e0_real64
        mat(3, i, j) = 1.0e0_real64
        rhs(i, j) = 0.0e0_real64
      end do
      ! Neumann
    else if (BCYr == 2) then
      j = x1e
      do i = 1, Nx
        mat(3, i, j) = mat(3, i, j) + mat(5, i, j)
        mat(5, i, j) = 0.0e0_real64
      end do
    end if
  end if

  ! Step 4: Compute local unreduced sum-of-squares rhsnorm = sum(rhs*rhs).
  rhsnorm = sum(rhs*rhs)

end subroutine FSProb_SetupSystem2D
!=======================================================================
!
!  1D free-streaming radiation linear system assembly (written by Daniel R. Reynolds, Jan 2010).
!  Assembles the 3-point tridiagonal system mat(3, x0s:x0e) * dE = rhs(x0s:x0e) (stencil order
!  -x, center, +x) and local squared RHS norm rhsnorm = sum(rhs*rhs) for the theta-method
!  free-streaming radiation correction solve in scaled code units (rUn, lUn, nUn, dxi = a/(dx*lUn),
!  artificial diffusion mu = 1e-2/dxi, Edir = +/-1 from central E0 gradient). Applies Dirichlet
!  (BCX* == 1) and Neumann (BCX* == 2) BCs when x*face == 1; runs serially on host CPU.
subroutine FSProb_SetupSystem1D(mat, rhs, rhsnorm, E, E0, kappa_h2on, &
                               kappa, kappa_c, eta, dt, a, a0, adot, adot0, theta, lUn, lUn0, rUn, &
                                rUn0, nUn, nUn0, dx, BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, &
                                xrface, ier)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  !--------------
  ! argument declarations
  integer(kind=4), intent(in) :: kappa_h2on
  integer(kind=4), intent(in) :: BCXl, BCXr, x0s, x0e, Nx, NGxl, NGxr, xlface, xrface
  P_PREC, intent(in) :: a, a0, adot, adot0
  R_PREC, intent(in) :: kappa_c, dt, theta, dx
  R_PREC, intent(in) :: lUn, lUn0, rUn, rUn0, nUn, nUn0
  R_PREC, dimension(1 - NGxl:Nx + NGxr), intent(in) :: E, E0, eta, kappa
  real(kind=real64), intent(out) :: mat(3, x0s:x0e)
  real(kind=real64), intent(out) :: rhs(x0s:x0e)
  R_PREC, intent(out) :: rhsnorm
  integer(kind=4), intent(out) :: ier

  !--------------
  ! locals
  integer(kind=4) :: i
  real(kind=real64) :: dtfac, dtfac0, kap, kap0, eps, mu
  real(kind=real64) :: c, dxi, dxi0
  real(kind=real64) :: afac, afac0, Edir, delta_nU, ONE
  real(kind=real64) :: E0d_x, Ed_x

!=======================================================================

  ! Zero system arrays and precompute theta, expansion, and metric factors.
  mat = 0.0e0_real64
  rhs = 0.0e0_real64
  ier = 1

  dtfac = dt*theta  ! time step conversion factor
  dtfac0 = dt*(1.0e0_real64 - theta)  ! time step conversion factor
  afac = adot/a  ! expansion factor (new time)
  afac0 = adot0/a0  ! expansion factor (old time)
  c = c_light  ! speed of light [cm/s]
  dxi = a/dx/lUn
  dxi0 = a0/dx/lUn0
  eps = 1.0e-12_real64
  mu = 1.0e-2_real64/dxi  ! artificial viscosity (multiplied by c)
  delta_nU = nUn0/nUn
  ONE = 1.0e0_real64

  ! iterate over the active domain
  do i = 1, Nx, 1

    ! compute direction of radiation propagation,
    ! correcting for case of zero gradients (need at least
    ! a bit of diffusion in each direction for MG solver)
    Edir = (E0(i + 1) - E0(i - 1))*0.5e0_real64*dxi/max(abs(E0(i)), 1.0e-30_real64)
    Edir = sign(ONE, Edir)

    ! compute the cell-centered opacity
    if (kappa_h2on == 1) then
      kap = kappa(i)
    else
      kap = kappa_c
    end if
    kap0 = kap*delta_nU

    ! initialize matrix/rhs at this point
    mat(1, i) = -dtfac*c*mu*dxi*dxi
    mat(2, i) = 1.0e0_real64 + dtfac*(afac + kap &
                                      + c*mu*2.0e0_real64*dxi*dxi)
    mat(3, i) = -dtfac*c*mu*dxi*dxi
    rhs(i) = (dtfac/rUn + dtfac0/rUn0)*eta(i) &
             + (1.0e0_real64 - dtfac0*(afac0 + kap0))*E0(i) &
             - (1.0e0_real64 + dtfac*(afac + kap))*E(i)

    !--------------
    ! x-directional differencing
    !    compute direction of radiation propagation
    !    and gradients of old E and guess
    if (Edir < 0.0e0_real64) then  ! left
      E0d_x = Edir*(E0(i) - E0(i - 1))*dxi0
      Ed_x = Edir*(E(i) - E(i - 1))*dxi
      mat(1, i) = mat(1, i) + Edir*dtfac*c*dxi
      mat(2, i) = mat(2, i) - Edir*dtfac*c*dxi
    else  ! right
      E0d_x = Edir*(E0(i + 1) - E0(i))*dxi0
      Ed_x = Edir*(E(i + 1) - E(i))*dxi
      mat(3, i) = mat(3, i) - Edir*dtfac*c*dxi
      mat(2, i) = mat(2, i) + Edir*dtfac*c*dxi
    end if
    E0d_x = E0d_x + mu*(E0(i + 1) - 2.0e0_real64*E0(i) + E0(i - 1))*dxi0*dxi0
    Ed_x = Ed_x + mu*(E(i + 1) - 2.0e0_real64*E(i) + E(i - 1))*dxi*dxi
    rhs(i) = rhs(i) + c*dtfac0*E0d_x + c*dtfac*Ed_x

  end do

  ! update matrix/rhs based on boundary conditions/location
  !    x-left face
  if (xlface == 1) then
    ! Dirichlet
    if (BCXl == 1) then
      i = x0s
      mat(:, i) = 0.0e0_real64
      mat(2, i) = 1.0e0_real64
      rhs(i) = 0.0e0_real64
      ! Neumann
    else if (BCXl == 2) then
      i = x0s
      mat(2, i) = mat(2, i) + mat(1, i)
      mat(1, i) = 0.0e0_real64
    end if
  end if

  !    x-right face
  if (xrface == 1) then
    ! Dirichlet
    if (BCXr == 1) then
      i = x0e
      mat(:, i) = 0.0e0_real64
      mat(2, i) = 1.0e0_real64
      rhs(i) = 0.0e0_real64
      ! Neumann
    else if (BCXr == 2) then
      i = x0e
      mat(2, i) = mat(2, i) + mat(3, i)
      mat(3, i) = 0.0e0_real64
    end if
  end if

  rhsnorm = sum(rhs*rhs)

end subroutine FSProb_SetupSystem1D
!=======================================================================
