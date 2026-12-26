/***********************************************************************
/
/  EZTERNAL BOUNDARY CLASS (Set magnetic field on grids boundary)
/
/  written by: David Collins
/  date:       2005
/  modified1:
/
/  PURPOSE: Similar to ExternalBoundary_SetExternalBoundary.
/           Setting boundary values for the magnetic field in a cell-by-cell basis 
/           is not possible, due to our update strategy.  
/           Therefore, to minimize computation in the loop, individual loops are used
/           for each type of BC.  This is different from the other boundary value routine
/           in enzo, ExternalBoundary_SetExternalBoundary.C
/          
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

inline int indgen(int i, int j, int k, int nx, int ny, int nz) {
  return i + (nx) * (j + (ny) * (k));
}

// Purpose & pipeline role:
//   Populates ghost layers of one face-centered constrained-transport (CT) magnetic field
//   component (Bfield1, Bfield2, or Bfield3) on the six outer domain faces for a single
//   grid patch. Kept separate from SetExternalBoundary because face-centered staggering
//   requires component-specific index bounds and per-face BC loops.
//
// Staggering & BC conventions:
//   Add[field] = 1 extends the active and total counts by one along the component's normal
//   axis (nx = GridDims[0] - 2*nb + Add[0], nxt = nx + 2*nb). inflow zeroes boundary faces
//   (ignoring unused table index Ai); outflow copies the nearest interior layer; reflecting
//   mirrors interior layers with sign = +1 (unchanged). Each periodic case breaks before
//   its legacy copy loop so sibling exchange handles wrap-around. FieldRank, StartIndex,
//   and EndIndex are unused parameters.
//
// Algorithm steps:
//   Step 1: Map FieldType to (field, Add[3]) and compute padded face-centered extents.
//   Step 2: Apply left and right x-face BCs on outer domain edges.
//   Step 3: Apply left and right y-face BCs when BoundaryDimension[1] > 1.
//   Step 4: Apply left and right z-face BCs when BoundaryDimension[2] > 1.
//
// Residency & preconditions:
//   Host-only per-grid update operating in place on caller array A of size nxt*nyt*nzt;
//   no MPI calls, OpenMP regions, or device transfers.
int ExternalBoundary::SetMagneticBoundary(int FieldRank, int GridDims[], int GridOffset[],
                                          int StartIndex[], int EndIndex[], Real *A,
                                          int FieldType) {
  //Al
  //Ai means Active Index
  //Bi means Boundary Index
  //Add[] controls the extension of the grid size along a vector field.
  //      For instance, for calls to the By face centered field, Add = {0,1,0}
  //      which corrects indexing along the y faces, but not x or z.
  int nb = NumberOfGhostZones;
  int nx = GridDims[0] - 2 * nb, ny = GridDims[1] - 2 * nb, nz = GridDims[2] - 2 * nb;
  int i, j, k, sign = 1, Bi, Ai, field;
  int nxt = nx + 2 * nb, nyt = ny + 2 * nb, nzt = nz + 2 * nb;
  int is, js, ks, ie, je, ke;
  bool verbose = 0;

  // Step 1: Extend active/padded dimensions along the component's staggered normal axis
  // (e.g., By sets Add = {0, 1, 0}); reflecting faces zeroing/sign depend on axis layout.

  int Add[3] = {0, 0, 0};
  if (FieldType == Bfield1) {
    Add[0] = 1;
    field = 0;
  } else if (FieldType == Bfield2) {
    Add[1] = 1;
    field = 1;
  } else if (FieldType == Bfield3) {
    Add[2] = 1;
    field = 2;
  } else {
    enzo::print(stderr, "Non magnetic field passed to SetMagneticBoundary.\n");
    return FAIL;
  }

  nx += Add[0];
  ny += Add[1];
  nz += Add[2];
  nxt += Add[0];
  nyt += Add[1];
  nzt += Add[2];
  is = 0;
  js = 0;
  ks = 0;
  ie = nxt;
  je = nyt;
  ke = nzt;

  // Step 2a: Left x-face outer boundary (GridOffset[0] == 0).

  if (GridOffset[0] == 0)
    switch (MagneticBoundaryType[field][0][0]) {
      case inflow:
        if (verbose)
          enzo::print(stderr, "inflow?\n");
        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb + Add[0]; i++) {
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              Ai = (j + GridOffset[1]) + (k + GridOffset[2]) * MagneticBoundaryDims[field][1];
              A[Bi] = 0.0;
            }
        break;

      case outflow:
        if (verbose)
          enzo::print(stderr, "Outflow?\n");
        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb; i++) {
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              Ai = indgen(nb, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      case reflecting:

        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb; i++) {
              Ai = indgen(2 * nb - i - 1 + Add[0], j, k, nxt, nyt, nzt);
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }

        break;

      // Periodic wrap along x is handled by sibling exchange; break bypasses legacy copy.
      case periodic:
        if (verbose)
          enzo::print(stderr, "Periodic?\n");
        break;
        if (GridOffset[0] + GridDims[0] == BoundaryDimension[0]) {
          for (k = ks; k < ke; k++)
            for (j = js; j < je; j++)
              for (i = 0; i < nb + Add[0]; i++) {
                Ai = indgen(nx + i - Add[0], j, k, nxt, nyt, nzt);
                Bi = indgen(i, j, k, nxt, nyt, nzt);
                A[Bi] = A[Ai];
              }
        }
        break;

      default:
      case BoundaryUndefined:
        break;
    }

  // Step 2b: Right x-face outer boundary (upper domain edge along x).

  if (BoundaryDimension[0] > 1 && GridOffset[0] + GridDims[0] == BoundaryDimension[0])
    switch (MagneticBoundaryType[field][0][1]) {
      case inflow:
        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb + Add[0]; i++) {
              Bi = indgen(nb + nx + i - Add[0], j, k, nxt, nyt, nzt);
              Ai = j + GridOffset[1] + (k + GridOffset[2]) * MagneticBoundaryDims[field][1];
              A[Bi] = 0.0;
            }
        break;

      case outflow:
        if (verbose)
          enzo::print(stderr, "Right Outflow X\n");
        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb; i++) {
              Ai = indgen(nb + nx - 1, j, k, nxt, nyt, nzt);
              Bi = indgen(nb + nx + i, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      case reflecting:

        for (k = ks; k < ke; k++)
          for (j = js; j < je; j++)
            for (i = 0; i < nb; i++) {
              Ai = indgen(nx + nb - i - 1 - Add[0], j, k, nxt, nyt, nzt);
              Bi = indgen(nx + nb + i, j, k, nxt, nyt, nzt);
              A[Bi] = sign * A[Ai];
            }

        break;

      // Upper-x periodic copy is bypassed; sibling exchange fills wrapped ghost faces.
      case periodic:
        break;
        if (GridOffset[0] == 0) {
          for (k = ks; k < ke; k++)
            for (j = js; j < je; j++)
              for (i = 0; i < nb; i++) {
                Ai = indgen(i + nb + Add[0], j, k, nxt, nyt, nzt);
                Bi = indgen(nx + nb + i, j, k, nxt, nyt, nzt);
                A[Bi] = A[Ai];
              }
        }

        break;

      default:
      case BoundaryUndefined:
        if (verbose)
          enzo::print(stderr, "Undefined Boundary\n");
        break;
    }

  // Step 3a: Left y-face outer boundary (non-degenerate y axis, GridOffset[1] == 0).

  if (BoundaryDimension[1] > 1 && GridOffset[1] == 0)
    switch (MagneticBoundaryType[field][1][0]) {
      case inflow:
        for (k = ks; k < ke; k++)
          for (j = 0; j < nb + Add[1]; j++)
            for (i = is; i < ie; i++) {
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              Ai = i + GridOffset[0] + (k + GridOffset[2]) * MagneticBoundaryDims[field][0];
              A[Bi] = 0.0;
            }
        break;

      case outflow:
        for (k = ks; k < ke; k++)
          for (j = 0; j < nb; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, nb, k, nxt, nyt, nzt);
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      case reflecting:

        for (k = ks; k < ke; k++)
          for (j = 0; j < nb; j++)
            for (i = is; i < ie; i++) {
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              Ai = indgen(i, 2 * nb - j - 1 + Add[1], k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      // Lower-y periodic wrap relies on sibling exchange; break skips legacy copy block.
      case periodic:
        break;
        if (GridOffset[1] + GridDims[1] == BoundaryDimension[1]) {
          for (k = ks; k < ke; k++)
            for (j = 0; j < nb + Add[1]; j++)
              for (i = is; i < ie; i++) {
                Ai = indgen(i, ny + j - Add[1], k, nxt, nyt, nzt);
                Bi = indgen(i, j, k, nxt, nyt, nzt);

                A[Bi] = A[Ai];
              }
        }
        break;

      default:
      case BoundaryUndefined:
        break;
    }

  // Step 3b: Right y-face outer boundary (upper domain edge along y).

  if (BoundaryDimension[1] > 1 && GridOffset[1] + GridDims[1] == BoundaryDimension[1])
    switch (MagneticBoundaryType[field][1][1]) {
      case inflow:
        for (k = ks; k < ke; k++)
          for (j = 0; j < nb + Add[1]; j++)
            for (i = is; i < ie; i++) {
              Ai = i + GridOffset[0] + (k + GridOffset[2]) * MagneticBoundaryDims[field][0];
              Bi = indgen(i, nb + ny + j - Add[1], k, nxt, nyt, nzt);
              A[Bi] = 0.0;
            }
        break;

      case outflow:
        for (k = ks; k < ke; k++)
          for (j = 0; j < nb; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, nb + ny - 1, k, nxt, nyt, nzt);
              Bi = indgen(i, nb + ny + j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      case reflecting:

        for (k = ks; k < ke; k++)
          for (j = 0; j < nb; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, nb + ny - 1 - j - Add[1], k, nxt, nyt, nzt);
              Bi = indgen(i, nb + ny + j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }
        break;

      // Upper-y periodic copy is skipped; sibling exchange populates periodic ghost zones.
      case periodic:
        break;
        if (GridOffset[1] == 0) {
          for (k = ks; k < ke; k++)
            for (j = 0; j < nb; j++)
              for (i = is; i < ie; i++) {
                Ai = indgen(i, j + nb + Add[1], k, nxt, nyt, nzt);
                Bi = indgen(i, ny + nb + j, k, nxt, nyt, nzt);
                A[Bi] = A[Ai];
              }
        }
        break;

      default:
      case BoundaryUndefined:
        if (verbose)
          enzo::print(stderr, "Undefined Boundary\n");

        break;
    }

  // Step 4a: Left z-face outer boundary (non-degenerate z axis, GridOffset[2] == 0).

  if (BoundaryDimension[2] > 1 && GridOffset[2] == 0)
    switch (MagneticBoundaryType[field][2][0]) {
      case inflow:
        for (k = 0; k < nb + Add[2]; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = i + GridOffset[0] + (j + GridOffset[1]) * MagneticBoundaryDims[field][0];
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              A[Bi] = 0.0;
            }
        break;

      case outflow:
        for (k = 0; k < nb; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, j, nb, nxt, nyt, nzt);
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }

        break;

      case reflecting:

        for (k = 0; k < nb; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, j, 2 * nb - k - 1 + Add[2], nxt, nyt, nzt);
              Bi = indgen(i, j, k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }

        break;
      // Lower-z periodic wrap relies on sibling exchange; break skips legacy copy block.
      case periodic:
        break;
        if (GridOffset[2] + GridDims[2] == BoundaryDimension[2]) {
          for (k = 0; k < nb + Add[2]; k++)
            for (j = js; j < je; j++)
              for (i = is; i < ie; i++) {
                Ai = indgen(i, j, nz + k - Add[2], nxt, nyt, nzt);
                Bi = indgen(i, j, k, nxt, nyt, nzt);
                A[Bi] = A[Ai];
              }
        }
        break;

      default:

      case BoundaryUndefined:
        if (verbose)
          enzo::print(stderr, "Undefined Boundary\n");
        break;
    }
  // Step 4b: Right z-face outer boundary (upper domain edge along z).

  if (BoundaryDimension[2] > 1 && GridOffset[2] + GridDims[2] == BoundaryDimension[2])
    switch (MagneticBoundaryType[field][2][1]) {
      case inflow:
        for (k = 0; k < nb + Add[2]; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = i + GridOffset[0] + (j + GridOffset[1]) * MagneticBoundaryDims[field][0];
              Bi = indgen(i, j, nb + nz + k - Add[2], nxt, nyt, nzt);
              A[Bi] = 0.0;
            }
        break;
      case outflow:
        for (k = 0; k < nb; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, j, nb + nz - 1, nxt, nyt, nzt);
              Bi = indgen(i, j, nb + nz + k, nxt, nyt, nzt);
              A[Bi] = A[Ai];
            }

        break;

      case reflecting:

        for (k = 0; k < nb; k++)
          for (j = js; j < je; j++)
            for (i = is; i < ie; i++) {
              Ai = indgen(i, j, nb + nz - k - 1 - Add[2], nxt, nyt, nzt);
              Bi = indgen(i, j, nb + nz + k, nxt, nyt, nzt);
              A[Bi] = sign * A[Ai];
            }

        break;
      // Upper-z periodic copy is skipped; sibling exchange populates periodic ghost zones.
      case periodic:
        break;
        if (GridOffset[2] == 0) {
          for (k = 0; k < nb; k++)
            for (j = js; j < je; j++)
              for (i = is; i < ie; i++) {
                Ai = indgen(i, j, k + nb + Add[2], nxt, nyt, nzt);
                Bi = indgen(i, j, nz + nb + k, nxt, nyt, nzt);
                A[Bi] = A[Ai];
              }
        }
        break;

      default:
      case BoundaryUndefined:
        break;
    }

  return SUCCESS;
}
