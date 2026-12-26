/***********************************************************************
/
/  GRID CLASS (SOLVE POISSON EQUATION IN CARTESIAN COORDINATE USING
/              CONJUGATE GRADIENT METHOD WITH JACOBI PRECONDITIONER)
/
/  written by: Peng Wang & Fen Zhao
/  date:       November, 2008
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoDirectionalAxis.h"
#include "EnzoScratchPool.h"

// Applies the standard step=1 centered Laplacian (code length units) over
// [MatrixStartIndex, MatrixEndIndex] via apply_strided_laplacian. Host-only.
template <typename T>
int grid::multA(T *input, T *output, int *MatrixStartIndex, int *MatrixEndIndex) {
  const FLOAT cell_width[3] = {
      CellWidth[0][0],
      (GridRank > 1) ? CellWidth[1][0] : FLOAT(1.0),
      (GridRank > 2) ? CellWidth[2][0] : FLOAT(1.0),
  };
  enzo::axis::apply_strided_laplacian(input, output, GridDimension, GridRank, cell_width,
                                      MatrixStartIndex, MatrixEndIndex, /*step=*/1);
  return SUCCESS;
}

// Applies the wide step=2 (4*dx) centered Laplacian (code length units)
// for PoissonSolverCGA difftype == 2 via apply_strided_laplacian. Host-only.
template <typename T>
int grid::multA2(T *input, T *output, int *MatrixStartIndex, int *MatrixEndIndex) {
  const FLOAT cell_width[3] = {
      CellWidth[0][0],
      (GridRank > 1) ? CellWidth[1][0] : FLOAT(1.0),
      (GridRank > 2) ? CellWidth[2][0] : FLOAT(1.0),
  };
  enzo::axis::apply_strided_laplacian(input, output, GridDimension, GridRank, cell_width,
                                      MatrixStartIndex, MatrixEndIndex, /*step=*/2);
  return SUCCESS;
}

template <typename T>
T grid::dot(T *a, T *b, int size) {
  T output = 0.0;

  for (int igrid = 0; igrid < size; igrid++)
    output += a[igrid] * b[igrid];

  return output;
}

// Zeroes x outside [MatrixStartIndex, MatrixEndIndex] (ghost zones) to
// impose homogeneous Dirichlet boundaries for stencil matvecs. Host-only.
template <typename T>
int grid::setDirichletBC(T *x, int *MatrixStartIndex, int *MatrixEndIndex) {
  int ijk[3] = {0, 0, 0};

  for (ijk[2] = 0; ijk[2] < GridDimension[2]; ijk[2] = ijk[2] + 1)
    for (ijk[1] = 0; ijk[1] < GridDimension[1]; ijk[1] = ijk[1] + 1)
      for (ijk[0] = 0; ijk[0] < GridDimension[0]; ijk[0] = ijk[0] + 1)
        for (int i = 0; i < 3; i++)
          if (ijk[i] < MatrixStartIndex[i] || ijk[i] > MatrixEndIndex[i])
            x[ijk[0] + (ijk[1] + ijk[2] * GridDimension[1]) * GridDimension[0]] = 0.0;

  return SUCCESS;
}

// Zeroes the two outermost active shells along every active axis
// (GridRank) to enforce the legacy Neumann boundary mask for CG operators.
// Parameter type is currently unused (commented legacy branch). Host-only.
template <typename T>
int grid::setNeumannBC(T *x, int *MatrixStartIndex, int *MatrixEndIndex, int type) {
  int ijk[3] = {0, 0, 0};
  int index;

  //  if (type==0){

  //   for (ijk[2] = MatrixStartIndex[2]; ijk[2] <= MatrixEndIndex[2]; ijk[2]=ijk[2]+1) {
  //     for (ijk[1] = MatrixStartIndex[1]; ijk[1] <= MatrixEndIndex[1]; ijk[1]=ijk[1]+1) {
  //       for (ijk[0] = MatrixStartIndex[0]; ijk[0] <= MatrixEndIndex[0]; ijk[0]=ijk[0]+1) {

  // 	index =   ijk[0] + (ijk[1] + ijk[2] * GridDimension[1]) * GridDimension[0];

  // 	if (ijk[0] == MatrixStartIndex[0]) {
  // 	  x[index-diff[0]] = x[index+diff[0]];
  // 	  x[index-2*diff[0]] = x[index];
  // 	} else if (ijk[0] == MatrixEndIndex[0]) {
  // 	  x[index+diff[0]] = x[index-diff[0]];
  // 	  x[index+2*diff[0]] = x[index];
  // 	}

  // 	if (ijk[1] == MatrixStartIndex[1]) {
  // 	  x[index-diff[1]] = x[index+diff[1]];
  // 	  x[index-2*diff[1]] = x[index];
  // 	} else if (ijk[1] == MatrixEndIndex[1]) {
  // 	  x[index+diff[1]] = x[index-diff[1]];
  // 	  x[index+2*diff[1]] = x[index];
  // 	}

  // 	if (GridRank > 2){
  // 	  if (ijk[2] == MatrixStartIndex[2]) {
  // 	    x[index-diff[2]] = x[index+diff[2]];
  // 	    x[index-2*diff[2]] = x[index];
  // 	  } else if (ijk[2] == MatrixEndIndex[2]) {
  // 	    x[index+diff[2]] = x[index-diff[2]];
  // 	    x[index+2*diff[2]] = x[index];
  // 	  }
  // 	}
  //       }}}

  //   T val=0.0;
  //   for (ijk[2] = MatrixStartIndex[2]; ijk[2] <= MatrixEndIndex[2]; ijk[2]=ijk[2]+1) {
  //     for (ijk[1] = MatrixStartIndex[1]; ijk[1] <= MatrixEndIndex[1]; ijk[1]=ijk[1]+1) {
  //       for (ijk[0] = MatrixStartIndex[0]; ijk[0] <= MatrixEndIndex[0]; ijk[0]=ijk[0]+1) {

  // 	index =   ijk[0] + (ijk[1] + ijk[2] * GridDimension[1]) * GridDimension[0];

  // 	if (ijk[0] == MatrixStartIndex[0]) {
  // 	  val=x[index+diff[0]];
  // 	  x[index]=val;
  // 	  x[index-diff[0]] = val;
  // 	  x[index-2*diff[0]] = val;
  // 	} else if (ijk[0] == MatrixEndIndex[0]) {
  // 	  val=x[index-diff[0]];
  // 	  x[index]=val;
  // 	  x[index+diff[0]] = val;
  // 	  x[index+2*diff[0]] = val;
  // 	}

  // 	if (ijk[1] == MatrixStartIndex[1]) {
  // 	  val=x[index+diff[1]];
  // 	  x[index]=val;
  // 	  x[index-diff[1]] = val;
  // 	  x[index-2*diff[1]] = val;
  // 	} else if (ijk[1] == MatrixEndIndex[1]) {
  // 	  val=x[index-diff[1]];
  // 	  x[index]=val;
  // 	  x[index+diff[1]] = val;
  // 	  x[index+2*diff[1]] = val;
  // 	}

  // 	if (GridRank > 2){
  // 	if (ijk[2] == MatrixStartIndex[2]) {
  // 	  val=x[index+diff[2]];
  // 	  x[index]=val;
  // 	  x[index-diff[2]] = val;
  // 	  x[index-2*diff[2]] = val;
  // 	} else if (ijk[2] == MatrixEndIndex[2]) {
  // 	  val=x[index-diff[2]];
  // 	  x[index]=val;
  // 	  x[index+diff[2]] = val;
  // 	  x[index+2*diff[2]] = val;
  // 	}

  // 	}
  //       }}}
  //  }
  //  else{

  for (ijk[2] = MatrixStartIndex[2]; ijk[2] <= MatrixEndIndex[2]; ijk[2] = ijk[2] + 1)
    for (ijk[1] = MatrixStartIndex[1]; ijk[1] <= MatrixEndIndex[1]; ijk[1] = ijk[1] + 1)
      for (ijk[0] = MatrixStartIndex[0]; ijk[0] <= MatrixEndIndex[0]; ijk[0] = ijk[0] + 1) {
        index = ijk[0] + (ijk[1] + ijk[2] * GridDimension[1]) * GridDimension[0];
        if (ijk[0] == MatrixStartIndex[0] || ijk[0] - 1 == MatrixStartIndex[0] ||
            ijk[0] == MatrixEndIndex[0] || ijk[0] + 1 == MatrixEndIndex[0] ||
            ijk[1] == MatrixStartIndex[1] || ijk[1] - 1 == MatrixStartIndex[1] ||
            ijk[1] == MatrixEndIndex[1] || ijk[1] + 1 == MatrixEndIndex[1])
          x[index] = 0.0;

        if (GridRank > 2)
          if (ijk[2] == MatrixStartIndex[2] || ijk[2] - 1 == MatrixStartIndex[2] ||
              ijk[2] == MatrixEndIndex[2] || ijk[2] + 1 == MatrixEndIndex[2])
            x[index] = 0.0;
      }  //}

  return SUCCESS;
}

// Purpose: Solves A * Phi_p = divB_p on the active grid for MHD divergence
// cleaning and writes the updated potential back to BaryonField[Phi_pNum].
//
// Discretization: Unpreconditioned Conjugate Gradient (despite the file
// banner) in double precision. difftype == 1 uses the 2*dx Laplacian
// (multA); difftype == 2 uses the 4*dx wide Laplacian (multA2). Supports
// Dirichlet (zero ghost zones) and Neumann (zero two outermost active
// shells) PoissonBoundaryType masks.
//
// Algorithm Steps:
//   Step 1: Allocate pooled CG workspaces and copy active Phi_p into x.
//   Step 2: Apply boundary masks, evaluate r_old = divB_p - Ax, and check
//           initial L2 residual against PoissonApproximationThreshold.
//   Step 3: Iterate CG updates (aliasing Ap to Ax) up to size steps until
//           ||r_new||_2 < PoissonApproximationThreshold.
//   Step 4: Reapply boundary mask and copy x back to BaryonField[Phi_pNum].
//
// Residency & Invariants: Host-only (RequireOnHost kBaryons read-write on
// the owning rank; no-op elsewhere). All temporary arrays come from
// enzo::ScratchScope.
int grid::PoissonSolverCGA(int difftype, double *divB_p) {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  int igrid;
  double threshold = PoissonApproximationThreshold;

  // Step 1: Allocate pooled double CG workspaces and copy active Phi_p
  // into x so ghost zones remain zero for the matrix-vector products.
  enzo::ScratchScope scratch;
  const std::size_t grid_n = static_cast<std::size_t>(size);
  double *x = scratch.alloc_zeroed<double>(grid_n);
  double *Ax = scratch.alloc_zeroed<double>(grid_n);
  double *r_old = scratch.alloc_zeroed<double>(grid_n);
  double *r_new = scratch.alloc_zeroed<double>(grid_n);
  double *p = scratch.alloc_zeroed<double>(grid_n);

  // Solve on the complete grid; boundary handling changes at cleanup.
  int MatrixStartIndex[3] = {GridStartIndex[0], GridStartIndex[1], GridStartIndex[2]};
  int MatrixEndIndex[3] = {GridEndIndex[0], GridEndIndex[1], GridEndIndex[2]};

  int Phi_pNum = FindField(Phi_pField, FieldType, NumberOfBaryonFields);

  for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++) {
    for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++) {
      for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
        igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        x[igrid] = BaryonField[Phi_pNum][igrid];
      }
    }
  }

  // Step 2: Apply boundary masks, form r_old = divB_p - Ax, and initialize
  // the search direction p = r_old.
  if (PoissonBoundaryType == Dirichlet)
    setDirichletBC(x, MatrixStartIndex, MatrixEndIndex);

  if (difftype == 1)
    multA(x, Ax, MatrixStartIndex, MatrixEndIndex);
  else if (difftype == 2)
    multA2(x, Ax, MatrixStartIndex, MatrixEndIndex);

  if (PoissonBoundaryType == Neumann) {
    setNeumannBC(Ax, MatrixStartIndex, MatrixEndIndex, 1);
    setNeumannBC(divB_p, MatrixStartIndex, MatrixEndIndex, 1);
  }

  /* r = divB_p - Ax */

  for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
    for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
      for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
        igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        r_old[igrid] = divB_p[igrid] - Ax[igrid];
      }

  for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
    for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
      for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
        igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        p[igrid] = r_old[igrid];
      }

  double *Ap = Ax;  //reuse that allocated space for Ax
  double a = 0.0, g = 0.0, dotnr = 0.0;

  bool converge = false;

  double r_norm = sqrt(dot(r_old, r_old, size));

  if (r_norm < threshold) {
    return SUCCESS;
  }

  // Step 3: Run unpreconditioned CG loop until ||r_new||_2 < threshold or
  // iteration counter reaches grid size.
  int counter = 0;
  while (!converge && counter < size) {
    if (PoissonBoundaryType == Dirichlet) {
      setDirichletBC(p, MatrixStartIndex, MatrixEndIndex);
    }

    counter++;

    if (difftype == 1) {
      multA(p, Ap, MatrixStartIndex, MatrixEndIndex);
    } else if (difftype == 2) {
      multA2(p, Ap, MatrixStartIndex, MatrixEndIndex);
    }

    if (PoissonBoundaryType == Neumann) {
      setNeumannBC(Ap, MatrixStartIndex, MatrixEndIndex, 1);
    }

    // Compute step length alpha = (r_old . r_old) / (p . Ap).
    a = dot(r_old, r_old, size) / dot(p, Ap, size);

    /* x = x + a * p */

    for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
      for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
        for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          x[igrid] += a * p[igrid];
        }

    /* r_new = r - a * Ap */

    for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
      for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
        for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          r_new[igrid] = r_old[igrid] - a * Ap[igrid];
        }

    // Evaluate CG direction coefficient g = (r_new . r_new) / (r_old . r_old).
    dotnr = dot(r_new, r_new, size);
    g = dotnr / dot(r_old, r_old, size);

    /* p = r_new + g*p */

    for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
      for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
        for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          p[igrid] = r_new[igrid] + g * p[igrid];
        }

    /* r = r_new */

    for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++)
      for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++)
        for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          r_old[igrid] = r_new[igrid];
        }

    /* maxnr = 0.0;
       for (int k = MatrixStartIndex[2]; k <= MatrixEndIndex[2]; k++) {
       for (int j = MatrixStartIndex[1]; j <= MatrixEndIndex[1]; j++) {
       for (int i = MatrixStartIndex[0]; i <= MatrixEndIndex[0]; i++) {
       igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
       if (maxnr < abs(r_new[igrid])) 
       maxnr = abs(r_new[igrid]);
       }
       }
       } 
       printf("maxnr = %g\n", maxnr); */
    /* if (maxnr < threshold) converge = true; */

    r_norm = sqrt(dotnr);
    if (r_norm < threshold)
      converge = true;
  }

  if (debug) {
    //    printf("Iteration times = %" ISYM "\n", counter);

    if (counter == size)
      enzo::print("Iterations reached limit, maxnr = {:g}\n", dotnr);
  }

  // Step 4: Reapply boundary mask and write full buffer back to Phi_pNum.
  if (PoissonBoundaryType == Neumann)
    setNeumannBC(x, MatrixStartIndex, MatrixEndIndex, 0);

  if (PoissonBoundaryType == Dirichlet) {
    setDirichletBC(x, MatrixStartIndex, MatrixEndIndex);
  }

  for (int igrid = 0; igrid < size; igrid++)
    BaryonField[Phi_pNum][igrid] = x[igrid];

  return SUCCESS;
}
