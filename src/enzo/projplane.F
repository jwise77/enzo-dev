#include "fortran.def"
c=======================================================================
c////////////////////////  SUBROUTINE PROJPLANE  \\\\\\\\\\\\\\\\\\\\\\\
c
c  PURPOSE:
c     Projects a 3D baryon field (and optional second weighting field)
c     onto a 2D output plane along coordinate axis `projdim`, called
c     by `Grid::ProjectToPlane` and `Grid::ProjectToPlane2`.
c
c  DISCRETIZATION & INTEGRAND MODES:
c     Supports nearest-cell sampling (`ismooth = 0`) and 2D bilinear
c     interpolation in the plane transverse to `projdim` (`ismooth = 1`,
c     evaluating cell-center weights `dx, dy, dz` relative to
c     `gfarleft`). When `iflag = 1`, cells with `flaggrid /= 0` (refined
c     subgrid zones) are masked to zero to avoid double-counting. Slice
c     weights scale by `fracleft` / `fracright` at the first/last
c     projected slice (`npstart`, `npend`) and combine fields via:
c       ifield = 1: sample1 * weight1
c       ifield = 2: sqrt(sample1) * sample2**2 * weight1
c       ifield = 3: sample1**1.5 * sample2**2 * weight1
c       ifield = 4: sample1 * sample2 * weight1
c
c  INPUTS:
c     grid1, grid2 - 3D source fields of dimensions (gdim1, gdim2, gdim3)
c     flaggrid     - 3D real mask (non-zero skips cell when iflag = 1)
c     iflag        - 1 to mask via flaggrid, 0 otherwise
c     ismooth      - 1 for transverse bilinear interpolation, 0 for NGP
c     gcellsize    - grid cell width (code length units)
c     pdim1, pdim2 - declared dimensions of 2D output `plane`
c     pcellsize    - plane pixel width (code length units)
c     projdim      - projection axis (0 = x, 1 = y, 2 = z)
c     ifield       - integrand mode selector (1..4)
c     weight       - per-slice line-of-sight weight (e.g., dl)
c     gleft, gright, gfarleft - active grid bounds and grid origin
c     pleft, pright           - 3D bounding box of target plane
c     npstart, npend          - 0-based start/end slice indices along axis
c     fracleft, fracright     - partial-cell fractions in [0, 1] at ends
c
c  OUTPUTS:
c     plane        - 2D accumulated projection plane (updated in place)
c
c  ALGORITHM STEPS:
c     Step 1: Compute 2D overlap bounds istart(1:3)..iend(1:3) on plane.
c     Step 2: Iterate over slices npstart+1..npend+1 with end weights.
c     Step 3: Accumulate bilinear (ismooth=1) or NGP (ismooth=0) samples.
c
c  RESIDENCY & INVARIANTS:
c     Serial slice-local Fortran kernel with no MPI or OpenMP calls.
c     Accumulates additively into `plane` across overlapping AMR grids.
c-----------------------------------------------------------------------
c
      subroutine projplane(grid1, grid2, flaggrid, iflag, ismooth,
     &                     gdim1, gdim2, gdim3, gcellsize,
     &                     plane, pdim1, pdim2, pcellsize,
     &                     projdim, ifield, weight,
     &                     gleft, gfarleft, gright, pleft, pright,
     &                     npstart, npend, fracleft, fracright)
c
        implicit NONE
#include "fortran_types.def"
c
c-----------------------------------------------------------------------
c
c  argument declarations
c
        integer(kind=4) gdim1, gdim2, gdim3, ifield, iflag, ismooth,
     &          pdim1, pdim2, projdim, npstart, npend
        R_PREC    weight, fracleft, fracright
        R_PREC    grid1(gdim1,gdim2,gdim3), grid2(gdim1,gdim2,gdim3),
     &          flaggrid(gdim1,gdim2,gdim3), plane(pdim1,pdim2)
        P_PREC gleft(3), gfarleft(3), gright(3), pleft(3), pright(3),
     &          pcellsize, gcellsize
c
c  locals
c
        integer(kind=4) i, i0, j, j0, k0, n, istart(3), iend(3)
        R_PREC    sample1, sample2, dx, dy, dz, weight1
        R_PREC  xpos, ypos, zpos
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
c     Step 1: Compute start/end plane indices for grid-plane overlap.
c
        do n = 1, 3
          istart(n) = nint((max(gleft(n), pleft(n))   - pleft(n))/
     &                pcellsize,4)
          iend(n)   = nint((min(gright(n), pright(n)) - pleft(n))/
     &                pcellsize,4)
c         write(6,*) 'projplane: i,istart,iend =',n,istart(n),iend(n)
c         write(6,*) 'projplane: gleft, gright =',gleft(n),gright(n)
c         write(6,*) 'projplane: pleft, pright =',pleft(n),pright(n)
        enddo
c
c     Step 2: Loop over projected slices and scale end-slice weights.
c
        do n = npstart+1, npend+1
c
          weight1 = weight
          if (n .eq. npstart+1) weight1 = weight * fracleft
          if (n .eq. npend  +1) weight1 = weight * fracright
c
c     Step 3: Accumulate bilinear (ismooth=1) or NGP (ismooth=0) samples.
c
          if (ismooth .eq. 1) then
c
c=======================================================================
c      linear interpolation
c
c ----------------------------------------------------------------------
c        project in i-direction
c
            if (projdim .eq. 0) then
c
c           Loop over the projected region of the plane
c
              do j = istart(3)+1, iend(3)
                do i = istart(2)+1, iend(2)
c
c                 Compute position in grid space
c
                  ypos = pleft(2) + (REAL(i,RKIND)-0.5_RKIND)*pcellsize
                  zpos = pleft(3) + (REAL(j,RKIND)-0.5_RKIND)*pcellsize
c
c                 Compute indexes in grid (for base cell)
c
                  j0 = int((ypos-gfarleft(2))/gcellsize+0.5_RKIND,4)
                  k0 = int((zpos-gfarleft(3))/gcellsize+0.5_RKIND,4)
c
c                 Compute weights for interpolation
c
                  dy = REAL(j0,RKIND) - (ypos - gfarleft(2))/gcellsize
     &                 + 0.5_RKIND
                  dz = REAL(k0,RKIND) - (zpos - gfarleft(3))/gcellsize
     &                 + 0.5_RKIND
c
c                 Do 2D linear interpolation into grid field
c
                  sample1 = grid1(n,j0  ,k0  )*     dy *     dz  +
     &                 grid1(n,j0  ,k0+1)*     dy *(1._RKIND-dz) +
     &                 grid1(n,j0+1,k0  )*(1._RKIND-dy)*     dz  +
     &                 grid1(n,j0+1,k0+1)*(1._RKIND-dy)*(1._RKIND-dz)
c
                  if (iflag .eq. 1) then
                    if (flaggrid(n,
     &                   int((ypos-gfarleft(2))/gcellsize,4)+1,
     &                   int((zpos-gfarleft(3))/gcellsize,4)+1)
     &                  .ne. 0.0) sample1 = 0._RKIND
                  endif
c
                  if (ifield .eq. 1) then
                    plane(i,j) = plane(i,j) + sample1 * weight1
                  else
c
                    sample2 = grid2(n,j0  ,k0  )*     dy *     dz  +
     &                   grid2(n,j0  ,k0+1)*     dy *(1._RKIND-dz) +
     &                   grid2(n,j0+1,k0  )*(1._RKIND-dy)*     dz  +
     &                   grid2(n,j0+1,k0+1)*(1._RKIND-dy)*(1._RKIND-dz)
c
                    if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                   sqrt(sample1)*sample2**2 * weight1
                    if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                   sample1**1.5_RKIND*sample2**2 *weight1
                    if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                   sample1*sample2 * weight1
c
                  endif
c
                enddo
              enddo
c
            endif
c
c ----------------------------------------------------------------------
c   project in j-direction
c
            if (projdim .eq. 1) then
c
              do j = istart(3)+1, iend(3)
                do i = istart(1)+1, iend(1)
c
                  xpos = pleft(1) + (REAL(i,RKIND)-0.5_RKIND)*pcellsize
                  zpos = pleft(3) + (REAL(j,RKIND)-0.5_RKIND)*pcellsize
c
                  i0 = int((xpos-gfarleft(1))/gcellsize+0.5_RKIND,4)
                  k0 = int((zpos-gfarleft(3))/gcellsize+0.5_RKIND,4)
c
                  dx = REAL(i0,RKIND) - (xpos - gfarleft(1))/gcellsize
     &                 + 0.5_RKIND
                  dz = REAL(k0,RKIND) - (zpos - gfarleft(3))/gcellsize
     &                 + 0.5_RKIND
c
                  sample1 = grid1(i0  ,n,k0  )*     dx *     dz  +
     &                 grid1(i0  ,n,k0+1)*     dx *(1._RKIND-dz) +
     &                 grid1(i0+1,n,k0  )*(1._RKIND-dx)*     dz  +
     &                 grid1(i0+1,n,k0+1)*(1._RKIND-dx)*(1._RKIND-dz)
c
c                 Mask refined subcells and accumulate selected integrand
c
                  if (iflag .eq. 1) then
                    if (flaggrid(
     &                   int((xpos-gfarleft(1))/gcellsize,4)+1,n,
     &                   int((zpos-gfarleft(3))/gcellsize,4)+1)
     &                  .ne. 0._RKIND) sample1 = 0._RKIND
                  endif
c
                  if (ifield .eq. 1) then
                    plane(i,j) = plane(i,j) + sample1 * weight1
                  else
c
                    sample2 = grid2(i0  ,n,k0  )*     dx *     dz  +
     &                   grid2(i0  ,n,k0+1)*     dx *(1._RKIND-dz) +
     &                   grid2(i0+1,n,k0  )*(1._RKIND-dx)*     dz  +
     &                   grid2(i0+1,n,k0+1)*(1._RKIND-dx)*(1._RKIND-dz)
c
                    if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                   sqrt(sample1)*sample2**2 * weight1
                    if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                   sample1**1.5_RKIND*sample2**2 *weight1
                    if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                   sample1*sample2 * weight1
c
                  endif
c
                enddo
              enddo
c
            endif
c
c ----------------------------------------------------------------------
c   project in k-direction
c
            if (projdim .eq. 2) then
c
              do j = istart(2)+1, iend(2)
                do i = istart(1)+1, iend(1)
c
                  xpos = pleft(1) + (REAL(i,RKIND)-0.5)*pcellsize
                  ypos = pleft(2) + (REAL(j,RKIND)-0.5)*pcellsize
c
                  i0 = int((xpos-gfarleft(1))/gcellsize+0.5_RKIND,4)
                  j0 = int((ypos-gfarleft(2))/gcellsize+0.5_RKIND,4)
c
                  dx = REAL(i0,RKIND) - (xpos - gfarleft(1))/gcellsize
     &                 + 0.5_RKIND
                  dy = REAL(j0,RKIND) - (ypos - gfarleft(2))/gcellsize
     &                 + 0.5_RKIND
c
c                 Bilinearly sample grid1 and mask refined subcells
c
                  sample1 = grid1(i0  ,j0  ,n)*     dx *     dy  +
     &                 grid1(i0  ,j0+1,n)*     dx *(1._RKIND-dy) +
     &                 grid1(i0+1,j0  ,n)*(1._RKIND-dx)*     dy  +
     &                 grid1(i0+1,j0+1,n)*(1._RKIND-dx)*(1._RKIND-dy)
c
                  if (iflag .eq. 1) then
                    if (flaggrid(
     &                   int((xpos-gfarleft(1))/gcellsize,4)+1,
     &                   int((ypos-gfarleft(2))/gcellsize,4)+1,n)
     &                  .ne. 0._RKIND) sample1 = 0._RKIND
                  endif
c
c                 Accumulate single- or two-field integrand onto plane
c
                  if (ifield .eq. 1) then
                    plane(i,j) = plane(i,j) + sample1 * weight1
                  else
c
                    sample2 = grid2(i0  ,j0  ,n)*     dx *     dy  +
     &                   grid2(i0  ,j0+1,n)*     dx *(1._RKIND-dy) +
     &                   grid2(i0+1,j0  ,n)*(1._RKIND-dx)*     dy  +
     &                   grid2(i0+1,j0+1,n)*(1._RKIND-dx)*(1._RKIND-dy)
c
                    if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                   sqrt(sample1)*sample2**2 * weight1
                    if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                   sample1**1.5_RKIND*sample2**2 *weight1
                    if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                   sample1*sample2 * weight1
c
                  endif
c
                enddo
              enddo
c
            endif
c
          else
c
c=======================================================================
c       Zero-level interpolation
c
c ----------------------------------------------------------------------
c        project in i-direction
c
            if (projdim .eq. 0) then
c
c           Loop over the projected region of the plane
c
              do j = istart(3)+1, iend(3)
                do i = istart(2)+1, iend(2)
c
                  j0 = int((pleft(2) + (REAL(i,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(2))/gcellsize,4) + 1
                  k0 = int((pleft(3) + (REAL(j,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(3))/gcellsize,4) + 1
c
                  sample1 = grid1(n,j0,k0)
c
                  if (iflag .eq. 1) then
                    if (flaggrid(n,j0,k0) .ne. 0.0) sample1 = 0._RKIND
                  endif
c
                  if (ifield .eq. 1) plane(i,j) = plane(i,j) +
     &                 sample1 * weight1
                  if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                 sqrt(sample1) * grid2(n,j0,k0)**2 * weight1
                  if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                 sample1**1.5_RKIND *grid2(n,j0,k0)**2 * weight1
                  if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                 sample1 * grid2(n,j0,k0) * weight1
c
                enddo
              enddo
c
            endif
c
c ----------------------------------------------------------------------
c        project in j-direction
c
            if (projdim .eq. 1) then
c
c           Loop over the projected region of the plane
c
              do j = istart(3)+1, iend(3)
                do i = istart(1)+1, iend(1)
c
                  i0 = int((pleft(1) + (REAL(i,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(1))/gcellsize,4) + 1
                  k0 = int((pleft(3) + (REAL(j,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(3))/gcellsize,4) + 1
c
                  sample1 = grid1(i0,n,k0)
c
                  if (iflag .eq. 1) then
                    if (flaggrid(i0,n,k0) .ne. 0._RKIND)
     &                   sample1 = 0._RKIND
                  endif
c
                  if (ifield .eq. 1) plane(i,j) = plane(i,j) +
     &                 sample1 * weight1
                  if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                 sqrt(sample1)  *grid2(i0,n,k0)**2 * weight1
                  if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                 sample1**1.5_RKIND *grid2(i0,n,k0)**2 * weight1
                  if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                 sample1 * grid2(i0,n,k0) * weight1
c
                enddo
              enddo
c
            endif
c
c ----------------------------------------------------------------------
c        project in k-direction
c
            if (projdim .eq. 2) then
c
c           Loop over the projected region of the plane
c
              do j = istart(2)+1, iend(2)
                do i = istart(1)+1, iend(1)
c
                  i0 = int((pleft(1) + (REAL(i,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(1))/gcellsize,4) + 1
                  j0 = int((pleft(2) + (REAL(j,RKIND)-0.5_RKIND)
     &                 * pcellsize - gfarleft(2))/gcellsize,4) + 1
c
                  sample1 = grid1(i0,j0,n)
c
                  if (iflag .eq. 1) then
                    if (flaggrid(i0,j0,n) .ne. 0._RKIND)
     &                   sample1 = 0._RKIND
                  endif
c
                  if (ifield .eq. 1) plane(i,j) = plane(i,j) +
     &                 sample1 * weight1
                  if (ifield .eq. 2) plane(i,j) = plane(i,j) +
     &                 sqrt(sample1)  *grid2(i0,j0,n)**2 * weight1
                  if (ifield .eq. 3) plane(i,j) = plane(i,j) +
     &                 sample1**1.5_RKIND *grid2(i0,j0,n)**2 * weight1
                  if (ifield .eq. 4) plane(i,j) = plane(i,j) +
     &                 sample1 * grid2(i0,j0,n) * weight1
c
                enddo
              enddo
c
            endif
c
c
          endif
c
c     Next plane in projection
c
        enddo
c
        return
      end
