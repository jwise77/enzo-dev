/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR EULERIAN PPM SOLVER)
/
/  written by: John H. Wise
/  date:       May 2007
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "euler_sweep.h"
//#include "fortran.def"

Eint grid::zEulerSweep(Eint j, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                       std::int64_t GridGlobalStart[], Real *CellWidthTemp[], Eint GravityOn,
                       Eint NumberOfColours, Eint colnum[], Real *pressure) {
  Eint dim = 2, idim = 0, jdim = 1;
  Eint dim_p1 = dim + 1;  // To match definition in calcdiss

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;

  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  Eint nxz, nyz;

  nxz = GridEndIndex[0] - GridStartIndex[0] + 1;
  nyz = GridEndIndex[1] - GridStartIndex[1] + 1;

  Real MinimumPressure = tiny_number;

  // Copy from field to slice

  // Single contiguous thread-local slice workspace (reused across slices to avoid
  // per-slice heap allocation and allocator lock contention under OpenMP).
  const std::size_t usize =
      static_cast<std::size_t>(GridDimension[2]) * static_cast<std::size_t>(GridDimension[0]);
  const std::size_t col_size =
      static_cast<std::size_t>(enzo::max<Eint>(NumberOfColours, 0)) * usize;
  const std::size_t ws_size =
      (29 + (GravityOn ? 1 : 0) + (DualEnergyFormalism ? 1 : 0)) * usize + 4 * col_size;
  thread_local std::vector<Real> slice_ws;
  if (slice_ws.size() < ws_size) {
    slice_ws.resize(ws_size);
  }
  Real *ws = slice_ws.data();
  auto next_buf = [&](std::size_t n_elems) -> Real * {
    Real *p = ws;
    ws += n_elems;
    return p;
  };

  Eint size = GridDimension[2] * GridDimension[0];
  Real *dslice = next_buf(usize);
  Real *eslice = next_buf(usize);
  Real *uslice = next_buf(usize);
  Real *vslice = next_buf(usize);
  Real *wslice = next_buf(usize);
  Real *pslice = next_buf(usize);
  Real *grslice = GravityOn ? next_buf(usize) : NULL;
  Real *geslice = DualEnergyFormalism ? next_buf(usize) : NULL;
  Real *colslice = (NumberOfColours > 0) ? next_buf(col_size) : NULL;

  Eint i, k, n, ncolour, index2, index3;

  for (i = 0; i < GridDimension[0]; i++) {
    index2 = i * GridDimension[2];
    for (k = 0; k < GridDimension[2]; k++) {
      index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
      dslice[index2 + k] = BaryonField[DensNum][index3];
      eslice[index2 + k] = BaryonField[TENum][index3];
      pslice[index2 + k] = pressure[index3];
      vslice[index2 + k] = BaryonField[Vel1Num][index3];
    }  // ENDFOR i

    // Set velocities to zero if rank < 3 since hydro routines are
    // hard-coded for 3-d

    if (GridRank > 1)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        wslice[index2 + k] = BaryonField[Vel2Num][index3];
      }
    else
      for (k = 0; k < GridDimension[2]; k++)
        wslice[index2 + k] = 0;

    if (GridRank > 2)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        uslice[index2 + k] = BaryonField[Vel3Num][index3];
      }
    else
      for (k = 0; k < GridDimension[2]; k++)
        uslice[index2 + k] = 0;

    if (GravityOn)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        grslice[index2 + k] = AccelerationField[dim][index3];
      }

    if (DualEnergyFormalism)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        geslice[index2 + k] = BaryonField[GENum][index3];
      }

    for (n = 0; n < NumberOfColours; n++) {
      index2 = (n * GridDimension[0] + i) * GridDimension[2];
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        colslice[index2 + k] = BaryonField[colnum[n]][index3];
      }
    }  // ENDFOR colours
  }  // ENDFOR j

  /* Slice pointers for temporaries from thread-local workspace */

  Real *dls = next_buf(usize);
  Real *drs = next_buf(usize);
  Real *flatten = next_buf(usize);
  Real *pbar = next_buf(usize);
  Real *pls = next_buf(usize);
  Real *prs = next_buf(usize);
  Real *ubar = next_buf(usize);
  Real *uls = next_buf(usize);
  Real *urs = next_buf(usize);
  Real *vls = next_buf(usize);
  Real *vrs = next_buf(usize);
  Real *gels = next_buf(usize);
  Real *gers = next_buf(usize);
  Real *wls = next_buf(usize);
  Real *wrs = next_buf(usize);
  Real *diffcoef = next_buf(usize);
  Real *df = next_buf(usize);
  Real *ef = next_buf(usize);
  Real *uf = next_buf(usize);
  Real *vf = next_buf(usize);
  Real *wf = next_buf(usize);
  Real *gef = next_buf(usize);
  Real *ges = next_buf(usize);
  Real *colf = (NumberOfColours > 0) ? next_buf(col_size) : NULL;
  Real *colls = (NumberOfColours > 0) ? next_buf(col_size) : NULL;
  Real *colrs = (NumberOfColours > 0) ? next_buf(col_size) : NULL;

  /* Convert start and end indexes into 1-based for FORTRAN */

  Eint is, ie, js, je, is_m3, ie_p3, ie_p1, k_p1;

  is = GridStartIndex[2] + 1;
  ie = GridEndIndex[2] + 1;
  js = 1;
  je = GridDimension[0];
  is_m3 = is - 3;
  ie_p1 = ie + 1;
  ie_p3 = ie + 3;
  k_p1 = j + 1;

  /* Compute the pressure on a slice */
  /*
  if (DualEnergyFormalism)
    FORTRAN_NAME(pgas2d_dual)(dslice, eslice, geslice, pslice, uslice, vslice, 
			      wslice, &DualEnergyFormalismEta1, 
			      &DualEnergyFormalismEta2, &GridDimension[2], 
			      &GridDimension[0], &is_m3, &ie_p3, &js, &je, 
			      &Gamma, &MinimumPressure);
  else
    FORTRAN_NAME(pgas2d)(dslice, eslice, pslice, uslice, vslice, 
			 wslice, &GridDimension[2], &GridDimension[0], 
			 &is_m3, &ie_p3, &js, &je, &Gamma, &MinimumPressure);
  */
  /* If requested, compute diffusion and slope flattening coefficients */

  if (PPMDiffusionParameter != 0 || PPMFlatteningParameter != 0)
    FORTRAN_NAME(calcdiss)(dslice, eslice, uslice, BaryonField[Vel1Num], BaryonField[Vel2Num],
                           pslice, CellWidthTemp[2], CellWidthTemp[0], CellWidthTemp[1],
                           &GridDimension[2], &GridDimension[0], &GridDimension[1], &is, &ie, &js,
                           &je, &k_p1, &nyz, &dim_p1, &GridDimension[0], &GridDimension[1],
                           &GridDimension[2], &dtFixed, &Gamma, &PPMDiffusionParameter,
                           &PPMFlatteningParameter, diffcoef, flatten);

  /* Compute Eulerian left and right states at zone edges via interpolation */

  if (ReconstructionMethod == PPM) {
#ifdef _OPENMP
    if (ConservativeReconstruction == TRUE || PositiveReconstruction == TRUE) {
      FORTRAN_NAME(inteuler)(
          dslice, pslice, &GravityOn, grslice, geslice, uslice, vslice, wslice, CellWidthTemp[2],
          flatten, &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je, &DualEnergyFormalism,
          &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &PPMSteepeningParameter,
          &PPMFlatteningParameter, &ConservativeReconstruction, &PositiveReconstruction, &dtFixed,
          &Gamma, &PressureFree, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs, wls, wrs,
          &NumberOfColours, colslice, colls, colrs);
    } else {
      this->inteuler(dim, dslice, pslice, GravityOn, grslice, geslice, uslice, vslice, wslice,
                     CellWidthTemp[2], flatten, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs,
                     wls, wrs, NumberOfColours, colslice, colls, colrs);
    }
#else
    FORTRAN_NAME(inteuler)(
        dslice, pslice, &GravityOn, grslice, geslice, uslice, vslice, wslice, CellWidthTemp[2],
        flatten, &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je, &DualEnergyFormalism,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &PPMSteepeningParameter,
        &PPMFlatteningParameter, &ConservativeReconstruction, &PositiveReconstruction, &dtFixed,
        &Gamma, &PressureFree, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs, wls, wrs,
        &NumberOfColours, colslice, colls, colrs);
#endif
  }

  /* Compute (Lagrangian part of the) Riemann problem at each zone boundary */

  switch (RiemannSolver) {
    case TwoShock:
      FORTRAN_NAME(twoshock)(dls, drs, pls, prs, uls, urs, &GridDimension[2], &GridDimension[0],
                             &is, &ie_p1, &js, &je, &dtFixed, &Gamma, &MinimumPressure,
                             &PressureFree, pbar, ubar, &GravityOn, grslice, &DualEnergyFormalism,
                             &DualEnergyFormalismEta1);

      FORTRAN_NAME(flux_twoshock)(
          dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[2], diffcoef,
          &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je, &dtFixed, &Gamma,
          &PPMDiffusionParameter, &DualEnergyFormalism, &DualEnergyFormalismEta1,
          &RiemannSolverFallback, dls, drs, pls, prs, gels, gers, uls, urs, vls, vrs, wls, wrs,
          pbar, ubar, df, ef, uf, vf, wf, gef, ges, &NumberOfColours, colslice, colls, colrs, colf);
      break;

    case HLL:
      FORTRAN_NAME(flux_hll)(dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[2],
                             diffcoef, &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je,
                             &dtFixed, &Gamma, &PPMDiffusionParameter, &DualEnergyFormalism,
                             &DualEnergyFormalismEta1, &RiemannSolverFallback, dls, drs, pls, prs,
                             uls, urs, vls, vrs, wls, wrs, gels, gers, df, uf, vf, wf, ef, gef, ges,
                             &NumberOfColours, colslice, colls, colrs, colf);
      break;

    case HLLC:
      FORTRAN_NAME(flux_hllc)(dslice, eslice, geslice, uslice, vslice, wslice, CellWidthTemp[2],
                              diffcoef, &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je,
                              &dtFixed, &Gamma, &PPMDiffusionParameter, &DualEnergyFormalism,
                              &DualEnergyFormalismEta1, &RiemannSolverFallback, dls, drs, pls, prs,
                              uls, urs, vls, vrs, wls, wrs, gels, gers, df, uf, vf, wf, ef, gef,
                              ges, &NumberOfColours, colslice, colls, colrs, colf);
      break;

    default:
      for (Eint index = 0; index < size; index++) {
        df[index] = 0;
        ef[index] = 0;
        uf[index] = 0;
        vf[index] = 0;
        wf[index] = 0;
        gef[index] = 0;
        ges[index] = 0;
      }
      break;

  }  // ENDCASE

  /* Compute Eulerian fluxes and update zone-centered quantities */

  FORTRAN_NAME(euler)(dslice, eslice, grslice, geslice, uslice, vslice, wslice, CellWidthTemp[2],
                      diffcoef, &GridDimension[2], &GridDimension[0], &is, &ie, &js, &je, &dtFixed,
                      &Gamma, &PPMDiffusionParameter, &GravityOn, &DualEnergyFormalism,
                      &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, df, ef, uf, vf, wf, gef,
                      ges, &NumberOfColours, colslice, colf, &SmallRho);

  /* If necessary, recompute the pressure to correctly set ge and e */

  if (DualEnergyFormalism)
    FORTRAN_NAME(pgas2d_dual)(dslice, eslice, geslice, pslice, uslice, vslice, wslice,
                              &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &GridDimension[2],
                              &GridDimension[0], &is_m3, &ie_p3, &js, &je, &Gamma,
                              &MinimumPressure);

  /* Check this slice against the list of subgrids (all subgrid
     quantities are zero-based) */

  Eint offset, nfi, lface, rface, lindex, rindex, fistart, fiend, fjstart, fjend, clindex, crindex;

  for (n = 0; n < NumberOfSubgrids; n++) {
    fistart = SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][idim] - GridGlobalStart[idim];
    fiend = SubgridFluxes[n]->RightFluxEndGlobalIndex[dim][idim] - GridGlobalStart[idim];
    fjstart = SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][jdim] - GridGlobalStart[jdim];
    fjend = SubgridFluxes[n]->RightFluxEndGlobalIndex[dim][jdim] - GridGlobalStart[jdim];

    if (j >= fjstart && j <= fjend) {
      nfi = fiend - fistart + 1;
      for (i = fistart; i <= fiend; i++) {
        offset = (i - fistart) + (j - fjstart) * nfi;

        lface = SubgridFluxes[n]->LeftFluxStartGlobalIndex[dim][dim] - GridGlobalStart[dim];
        lindex = i * GridDimension[dim] + lface;

        rface = SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][dim] - GridGlobalStart[dim] + 1;
        rindex = i * GridDimension[dim] + rface;

        SubgridFluxes[n]->LeftFluxes[DensNum][dim][offset] = df[lindex];
        SubgridFluxes[n]->RightFluxes[DensNum][dim][offset] = df[rindex];
        SubgridFluxes[n]->LeftFluxes[TENum][dim][offset] = ef[lindex];
        SubgridFluxes[n]->RightFluxes[TENum][dim][offset] = ef[rindex];

        if (nxz > 1) {
          SubgridFluxes[n]->LeftFluxes[Vel1Num][dim][offset] = vf[lindex];
          SubgridFluxes[n]->RightFluxes[Vel1Num][dim][offset] = vf[rindex];
        }  // ENDIF x-data

        if (nyz > 1) {
          SubgridFluxes[n]->LeftFluxes[Vel2Num][dim][offset] = wf[lindex];
          SubgridFluxes[n]->RightFluxes[Vel2Num][dim][offset] = wf[rindex];
        }  // ENDIF y-data

        SubgridFluxes[n]->LeftFluxes[Vel3Num][dim][offset] = uf[lindex];
        SubgridFluxes[n]->RightFluxes[Vel3Num][dim][offset] = uf[rindex];

        if (DualEnergyFormalism) {
          SubgridFluxes[n]->LeftFluxes[GENum][dim][offset] = gef[lindex];
          SubgridFluxes[n]->RightFluxes[GENum][dim][offset] = gef[rindex];
        }  // ENDIF DualEnergyFormalism

        for (ncolour = 0; ncolour < NumberOfColours; ncolour++) {
          clindex = (i + ncolour * GridDimension[0]) * GridDimension[dim] + lface;
          crindex = (i + ncolour * GridDimension[0]) * GridDimension[dim] + rface;

          SubgridFluxes[n]->LeftFluxes[colnum[ncolour]][dim][offset] = colf[clindex];
          SubgridFluxes[n]->RightFluxes[colnum[ncolour]][dim][offset] = colf[crindex];
        }  // ENDFOR ncolour

      }  // ENDFOR J

    }  // ENDIF k inside

  }  // ENDFOR n

  /* Copy from slice to field */

  for (i = 0; i < GridDimension[0]; i++) {
    index2 = i * GridDimension[2];
    for (k = 0; k < GridDimension[2]; k++) {
      index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
      BaryonField[DensNum][index3] = dslice[index2 + k];
      BaryonField[TENum][index3] = eslice[index2 + k];
      BaryonField[Vel1Num][index3] = vslice[index2 + k];
    }  // ENDFOR i

    if (GridRank > 1)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        BaryonField[Vel2Num][index3] = wslice[index2 + k];
      }

    if (GridRank > 2)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        BaryonField[Vel3Num][index3] = uslice[index2 + k];
      }

    if (DualEnergyFormalism)
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        BaryonField[GENum][index3] = geslice[index2 + k];
      }

    for (n = 0; n < NumberOfColours; n++) {
      index2 = (n * GridDimension[0] + i) * GridDimension[2];
      for (k = 0; k < GridDimension[2]; k++) {
        index3 = (k * GridDimension[1] + j) * GridDimension[0] + i;
        BaryonField[colnum[n]][index3] = colslice[index2 + k];
      }
    }  // ENDFOR colours

  }  // ENDFOR j

  return SUCCESS;
}
