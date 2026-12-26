/***********************************************************************
/
/  GRID CLASS (Find Shocks)
/
/  written by: Sam Skillman
/  date:       May, 2008
/  modified1: 
/
/  PURPOSE:Finds all shock mach numbers 
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

namespace {

struct ShockWorkspace {
  int size = 0;
  Real *density = NULL;
  Real *velocity1 = NULL;
  Real *velocity2 = NULL;
  Real *velocity3 = NULL;
  Real *mach = NULL;
  Real *pstemp = NULL;
  Real *psden = NULL;
  Real *entropy = NULL;
  Real *tempgrad_dot_entropygrad = NULL;
  double *flowdivergence = NULL;
  Real *temperature = NULL;
  Real VelocityUnits = 1;
};

// Identifies shock fields on grid g, computes cell temperatures [K] and
// pseudo-entropy T / rho^(Gamma - 1), and allocates scratch buffers in scratch
// for shock divergence/gradient diagnostics. Assumes baryon fields reside on host.
ShockWorkspace PrepareShockWorkspace(grid &g, Real *const *BaryonField,
                                     enzo::ScratchScope &scratch) {
  ShockWorkspace ws;
  const auto ctx =
      g.BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, false, true));
  ws.size = ctx.size;

  int MachNum = 0, PSTempNum = 0, PSDenNum = 0;
  if (g.IdentifyShockSpeciesFields(MachNum, PSTempNum, PSDenNum) == FAIL) {
    ENZO_FAIL("Error in IdentifyShockSpeciesFields.");
  }

  ws.density = BaryonField[ctx.hydro.Dens];
  ws.velocity1 = BaryonField[ctx.hydro.Vel1];
  ws.velocity2 = BaryonField[ctx.hydro.Vel2];
  ws.velocity3 = BaryonField[ctx.hydro.Vel3];
  ws.mach = BaryonField[MachNum];
  ws.pstemp = BaryonField[PSTempNum];
  ws.psden = BaryonField[PSDenNum];

  const std::size_t n = static_cast<std::size_t>(ws.size);
  ws.entropy = scratch.alloc<Real>(n);
  ws.tempgrad_dot_entropygrad = scratch.alloc<Real>(n);
  ws.flowdivergence = scratch.alloc<double>(n);
  ws.temperature = scratch.alloc<Real>(n);

  if (g.ComputeTemperatureField(ws.temperature) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.");
  }

  ws.VelocityUnits = ctx.units.VelocityUnits;

  // Initialize specific pseudo-entropy s = T / rho^(Gamma - 1) and zero outputs.
  for (int i = 0; i < ws.size; i++) {
    ws.tempgrad_dot_entropygrad[i] = 0.0;
    ws.flowdivergence[i] = 0.0;
    ws.entropy[i] = ws.temperature[i] / (pow(ws.density[i], (Gamma - 1.0)));
    ws.mach[i] = 0.0;
    if (StorePreShockFields) {
      ws.pstemp[i] = 0.0;
      ws.psden[i] = 0.0;
    }
  }
  return ws;
}

}  // namespace

// Purpose & pipeline role:
//   Detects hydrodynamic shocks using the unsplit temperature-jump method of
//   Skillman et al. (2008, ApJ 689, 1063) and writes the Mach number field
//   (plus PreShockTemperature [K] and PreShockDensity [code] if StorePreShockFields).
//
// Governing physics & discretization:
//   Evaluates centered velocity divergence div(v) [1/code_time] and the inner
//   product grad(max(T, ShockTemperatureFloor)) . grad(T / rho^(Gamma - 1)).
//   Candidate shock centers (div(v) < 0 and grad(T).grad(s) > 0) walk forward
//   and backward along the normalized temperature gradient until monotonicity
//   breaks, div(v) >= 0, a deeper divergence minimum is hit, or div(v) ceases
//   to increase toward zero. Computes M from the Rankine-Hugoniot temperature
//   ratio assuming Gamma = 5/3: M = sqrt((8*r - 7 + sqrt((7 - 8*r)^2 + 15)) / 5).
//
// Algorithm steps:
//   Step 1: Guard ownership/baryons and build the host shock scratch workspace.
//   Step 2: Compute centered grad(T).grad(s) and div(v) on interior and inner ghost cells.
//   Step 3: Walk along grad(T) from each candidate cell to bracket pre/post-shock Mach.
//
// Residency & invariants:
//   Host-only (RequireOnHost kBaryons); local to owning MPI rank; assumes cubic
//   cells of width CellWidth[0][0] and writes Mach/pre-shock fields on host.
int grid::FindShocks() {
  // Step 1: Guard grid ownership/baryon presence and allocate shock scratch workspace.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck((char *)"FindShocks");

  Real invdx = 1. / (CellWidth[0][0]);
  Real inv2dx = 1. / (2. * CellWidth[0][0]);
  Real inv2dx2 = invdx * invdx;

  int is = GridStartIndex[0];
  int js = GridStartIndex[1];
  int ks = GridStartIndex[2];
  int ie = GridEndIndex[0];
  int je = GridEndIndex[1];
  int ke = GridEndIndex[2];

  int i, j, k, index, tempi = 0, posti = 0, prei = 0;
  Real preT, postT, tempjumpmag, gradtx, gradty, gradtz, maxdiv, temprat, tempmach;
  Real num;

  enzo::ScratchScope scratch;
  const ShockWorkspace ws = PrepareShockWorkspace(*this, BaryonField, scratch);
  Real *density = ws.density;
  Real *velocity1 = ws.velocity1;
  Real *velocity2 = ws.velocity2;
  Real *velocity3 = ws.velocity3;
  Real *mach = ws.mach;
  Real *pstemp = ws.pstemp;
  Real *psden = ws.psden;
  Real *entropy = ws.entropy;
  Real *tempgrad_dot_entropygrad = ws.tempgrad_dot_entropygrad;
  double *flowdivergence = ws.flowdivergence;
  Real *temperature = ws.temperature;

  // Step 2: Compute centered grad(T).grad(s) and div(v) across interior/inner ghost cells.
  int kstart = 1;
  int kend = GridDimension[2] - 1;
  int jstart = 1;
  int jend = GridDimension[1] - 1;
  if (GridRank < 3) {
    kstart = 0;
    kend = 1;
  }
  if (GridRank < 2) {
    jstart = 0;
    jend = 1;
  }

  for (k = kstart; k < kend; k++) {
    for (j = jstart; j < jend; j++) {
      for (i = 1; i < GridDimension[0] - 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        tempgrad_dot_entropygrad[index] =
            inv2dx2 * ((enzo::max(ShockTemperatureFloor, temperature[index + 1]) -
                        enzo::max(ShockTemperatureFloor, temperature[index - 1])) *
                       (entropy[index + 1] - entropy[index - 1]));
        if (GridRank > 1)
          tempgrad_dot_entropygrad[index] +=
              inv2dx2 * ((enzo::max(ShockTemperatureFloor, temperature[index + GridDimension[0]]) -
                          enzo::max(ShockTemperatureFloor, temperature[index - GridDimension[0]])) *
                         (entropy[index + GridDimension[0]] - entropy[index - GridDimension[0]]));
        if (GridRank > 2)
          tempgrad_dot_entropygrad[index] +=
              inv2dx2 * ((enzo::max(ShockTemperatureFloor,
                                    temperature[index + GridDimension[0] * GridDimension[1]]) -
                          enzo::max(ShockTemperatureFloor,
                                    temperature[index - GridDimension[0] * GridDimension[1]])) *
                         (entropy[index + GridDimension[0] * GridDimension[1]] -
                          entropy[index - GridDimension[0] * GridDimension[1]]));

        // Evaluate centered velocity divergence in double precision across active axes.
        flowdivergence[index] =
            (double)(inv2dx) * ((double)(velocity1[index + 1]) - (double)(velocity1[index - 1]));
        if (GridRank > 1)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity2[index + GridDimension[0]]) -
                                  (double)(velocity2[index - GridDimension[0]]));
        if (GridRank > 2)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity3[index + GridDimension[0] * GridDimension[1]]) -
                                  (double)(velocity3[index - GridDimension[0] * GridDimension[1]]));
      }
    }
  }

  // Step 3: Walk along grad(T) from each candidate cell to locate pre/post-shock bounds
  // and record the Rankine-Hugoniot Mach number (and pre-shock state if enabled).
  if (GridRank < 3) {
    ks = 0;
    ke = 0;
  }
  if (GridRank < 2) {
    js = 0;
    je = 0;
  }
  for (k = ks; k <= ke; k++) {
    for (j = js; j <= je; j++) {
      for (i = is; i <= ie; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        if (tempgrad_dot_entropygrad[index] <= 0.0 || flowdivergence[index] >= 0.0)
          continue;

        gradtx = gradty = gradtz = 0.0;

        preT = temperature[index];
        postT = temperature[index];

        // Squared magnitude of centered floored temperature gradient across active axes.
        tempjumpmag = (enzo::max(ShockTemperatureFloor, temperature[index + 1]) -
                       enzo::max(ShockTemperatureFloor, temperature[index - 1])) *
                      (enzo::max(ShockTemperatureFloor, temperature[index + 1]) -
                       enzo::max(ShockTemperatureFloor, temperature[index - 1]));
        if (GridRank > 1)
          tempjumpmag += (enzo::max(ShockTemperatureFloor, temperature[index + GridDimension[0]]) -
                          enzo::max(ShockTemperatureFloor, temperature[index - GridDimension[0]])) *
                         (enzo::max(ShockTemperatureFloor, temperature[index + GridDimension[0]]) -
                          enzo::max(ShockTemperatureFloor, temperature[index - GridDimension[0]]));
        if (GridRank > 2)
          tempjumpmag += (enzo::max(ShockTemperatureFloor,
                                    temperature[index + GridDimension[0] * GridDimension[1]]) -
                          enzo::max(ShockTemperatureFloor,
                                    temperature[index - GridDimension[0] * GridDimension[1]])) *
                         (enzo::max(ShockTemperatureFloor,
                                    temperature[index + GridDimension[0] * GridDimension[1]]) -
                          enzo::max(ShockTemperatureFloor,
                                    temperature[index - GridDimension[0] * GridDimension[1]]));

        tempjumpmag = sqrt(tempjumpmag);

        // Normalize temperature gradient vector to unit length for ray stepping.
        gradtx = (enzo::max(ShockTemperatureFloor, temperature[index + 1]) -
                  enzo::max(ShockTemperatureFloor, temperature[index - 1])) /
                 tempjumpmag;
        if (GridRank > 1)
          gradty = (enzo::max(ShockTemperatureFloor, temperature[index + GridDimension[0]]) -
                    enzo::max(ShockTemperatureFloor, temperature[index - GridDimension[0]])) /
                   tempjumpmag;
        if (GridRank > 2)
          gradtz = (enzo::max(ShockTemperatureFloor,
                              temperature[index + GridDimension[0] * GridDimension[1]]) -
                    enzo::max(ShockTemperatureFloor,
                              temperature[index - GridDimension[0] * GridDimension[1]])) /
                   tempjumpmag;

        num = 0.0;
        maxdiv = flowdivergence[index];
        tempi = posti = index;
        while (true) {
          //Find next post-cell along temperature gradient
          //Make sure you are still in the grid
          if (((i + (int)(num * gradtx)) > (GridDimension[0] - 1)) ||
              ((i + (int)(num * gradtx)) < 0))
            break;
          posti = index + (int)(num * gradtx);

          if (GridRank > 1) {
            if (((j + (int)(num * gradty)) > (GridDimension[1] - 1)) ||
                ((j + (int)(num * gradty)) < 0))
              break;
            posti += ((int)(num * gradty)) * GridDimension[0];
          }
          if (GridRank > 2) {
            if (((k + (int)(num * gradtz)) > (GridDimension[2] - 1)) ||
                ((k + (int)(num * gradtz)) < 0))
              break;
            posti += ((int)(num * gradtz)) * GridDimension[0] * GridDimension[1];
          }

          //If we haven't gone anywhere, increment num.
          if (posti == tempi) {
            num++;
            continue;
          }
          //Make sure temperature keeps increasing
          if (temperature[posti] < postT) {
            posti = tempi;
            break;
          }
          //Check for a shock in the current cell.  If not, set postT
          //and break out.
          if (tempgrad_dot_entropygrad[posti] <= 0.0 || flowdivergence[posti] >= 0.0) {
            postT = temperature[posti];
            break;
          }
          //Check for better center of the shock.  If so, get out.
          if (flowdivergence[posti] < flowdivergence[index]) {
            num = -1;
            break;
          }
          //Check for local maximum in divergence.  If so, set
          //postT and break out
          if (flowdivergence[posti] < maxdiv) {
            //  postT = temperature[tempi];  //Debatable
            postT = temperature[posti];
            break;
          }
          //Update temporary i, maximum divergence, and increment num.
          tempi = posti;
          maxdiv = flowdivergence[posti];
          postT = temperature[posti];
          num++;
        }
        //If a center was found, continue to next cell.
        if (num == -1)
          continue;

        //Now find pre-shock cell
        num = 0.0;
        maxdiv = flowdivergence[index];
        tempi = prei = index;
        while (true) {
          //Find next pre-cell along max(ShockTemperatureFloor,temperature gradient
          //Make sure you are still in the grid
          if (((i - (int)(num * gradtx)) > (GridDimension[0] - 1)) ||
              ((i - (int)(num * gradtx)) < 0))
            break;
          prei = index - (int)(num * gradtx);

          if (GridRank > 1) {
            if (((j - (int)(num * gradty)) > (GridDimension[1] - 1)) ||
                ((j - (int)(num * gradty)) < 0))
              break;
            prei -= ((int)(num * gradty)) * GridDimension[0];
          }
          if (GridRank > 2) {
            if (((k - (int)(num * gradtz)) > (GridDimension[2] - 1)) ||
                ((k - (int)(num * gradtz)) < 0))
              break;
            prei -= ((int)(num * gradtz)) * GridDimension[0] * GridDimension[1];
          }

          //If we haven't gone anywhere, increment num.
          if (prei == tempi) {
            num++;
            continue;
          }
          //Make sure temperature keeps decreasing
          if (temperature[prei] > preT) {
            prei = tempi;
            break;
          }
          //Check for a shock in the current cell.  If not, set preT
          //and break out.
          if (tempgrad_dot_entropygrad[prei] <= 0.0 || flowdivergence[prei] >= 0.0) {
            preT = temperature[prei];
            break;
          }
          //Check for better center of the shock.  If so, get out.
          if (flowdivergence[prei] < flowdivergence[index]) {
            num = -1;
            break;
          }
          //Check for local maximum in divergence.  If so, set
          //preT and break out
          if (flowdivergence[prei] < maxdiv) {
            // preT = temperature[tempi];  //Debatable
            preT = temperature[prei];
            break;
          }
          //Update temporary i, maximum divergence, and increment num.
          tempi = prei;
          maxdiv = flowdivergence[prei];
          preT = temperature[prei];
          num++;
        }
        //If a center was found, continue to next cell.
        if (num == -1)
          continue;

        temprat =
            enzo::max(ShockTemperatureFloor, postT) / (enzo::max(ShockTemperatureFloor, preT));
        //temprat = max(postT,ShockTemperatureFloor)/(max(preT,ShockTemperatureFloor));

        if (temprat < 1.0)
          continue;

        if (density[posti] < density[prei])
          continue;

        tempmach = sqrt((8.0 * temprat - 7.0e0 +
                         sqrt((7.0e0 - 8.0e0 * temprat) * (7.0e0 - 8.0e0 * temprat) + 15.0e0)) /
                        5.0e0);
        if (tempmach <= 1.0)
          continue;

        mach[index] = tempmach;

        if (StorePreShockFields) {
          pstemp[index] = enzo::max(temperature[prei], ShockTemperatureFloor);
          psden[index] = density[prei];
        }
      }
    }
  }

  /* deallocate temporary space */

  return SUCCESS;
}

// Purpose & pipeline role:
//   Detects hydrodynamic shocks using the unsplit velocity-jump method of
//   Skillman et al. (2008, ApJ 689, 1063) and writes the Mach number field
//   (plus PreShockTemperature [K] and PreShockDensity [code] if StorePreShockFields).
//
// Governing physics & discretization:
//   Evaluates centered velocity divergence div(v) [1/code_time]. In converging
//   cells (div(v) < 0), normalizes the centered velocity difference vector and
//   aligns its sign along each axis with the local temperature gradient. Walks
//   forward and backward along that direction while projected velocity jump,
//   temperature, and density remain monotonic, stopping at div(v) >= 0, a
//   deeper divergence minimum, or a local extremum. Solves M from the velocity
//   jump dv and pre-shock sound speed c_s [code velocity] assuming Gamma = 5/3:
//   M = (1/3) * (2*dv/c_s + sqrt(9 + 4*(dv/c_s)^2)).
//
// Algorithm steps:
//   Step 1: Guard ownership/baryons and build the host shock scratch workspace.
//   Step 2: Compute centered velocity divergence on interior and inner ghost cells.
//   Step 3: Walk along the temperature-aligned velocity gradient to compute Mach.
//
// Residency & invariants:
//   Host-only (RequireOnHost kBaryons); local to owning MPI rank; assumes uniform
//   cubic cells (CellWidth[0][0]) and writes Mach/pre-shock fields on host.
int grid::FindVelShocks() {
  // Step 1: Guard grid ownership/baryon presence and build shock scratch workspace.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck((char *)"FindShocks");

  Real inv2dx = 1. / (2. * CellWidth[0][0]);

  int is = GridStartIndex[0];
  int js = GridStartIndex[1];
  int ks = GridStartIndex[2];
  int ie = GridEndIndex[0];
  int je = GridEndIndex[1];
  int ke = GridEndIndex[2];

  int i, j, k, index, tempi = 0, posti = 0, prei = 0;
  Real Csound, centervelx = 0.0, centervely = 0.0, centervelz = 0.0, veljumpmag, v1jump, v2jump,
               v3jump, gradvx, gradvy, gradvz, maxdiv, thisjump, oldjump, velmach;
  Real num;

  enzo::ScratchScope scratch;
  const ShockWorkspace ws = PrepareShockWorkspace(*this, BaryonField, scratch);
  Real *density = ws.density;
  Real *velocity1 = ws.velocity1;
  Real *velocity2 = ws.velocity2;
  Real *velocity3 = ws.velocity3;
  Real *mach = ws.mach;
  Real *pstemp = ws.pstemp;
  Real *psden = ws.psden;
  double *flowdivergence = ws.flowdivergence;
  Real *temperature = ws.temperature;
  const Real VelocityUnits = ws.VelocityUnits;

  //  fprintf(stdout, "ShockTemperatureFloor= %e TemperatureUnits= %e\n",ShockTemperatureFloor,
  //  TemperatureUnits);

  // Step 2: Compute centered velocity divergence across interior and inner ghost cells.
  int kstart = 1;
  int kend = GridDimension[2] - 1;
  int jstart = 1;
  int jend = GridDimension[1] - 1;
  if (GridRank < 3) {
    kstart = 0;
    kend = 1;
  }
  if (GridRank < 2) {
    jstart = 0;
    jend = 1;
  }

  for (k = kstart; k < kend; k++) {
    for (j = jstart; j < jend; j++) {
      for (i = 1; i < GridDimension[0] - 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        flowdivergence[index] =
            (double)(inv2dx) * ((double)(velocity1[index + 1]) - (double)(velocity1[index - 1]));
        if (GridRank > 1)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity2[index + GridDimension[0]]) -
                                  (double)(velocity2[index - GridDimension[0]]));
        if (GridRank > 2)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity3[index + GridDimension[0] * GridDimension[1]]) -
                                  (double)(velocity3[index - GridDimension[0] * GridDimension[1]]));
      }
    }
  }

  // Step 3: Walk along the temperature-aligned velocity gradient from converging cells
  // to bracket pre/post-shock states and record Rankine-Hugoniot Mach numbers.
  if (GridRank < 3) {
    ks = 0;
    ke = 0;
  }
  if (GridRank < 2) {
    js = 0;
    je = 0;
  }
  for (k = ks; k <= ke; k++) {
    for (j = js; j <= je; j++) {
      for (i = is; i <= ie; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        if (flowdivergence[index] >= 0.0)
          continue;

        gradvx = gradvy = gradvz = 0.0;

        // Compute centered velocity-difference magnitude across active dimensions.
        veljumpmag = (velocity1[index + 1] - velocity1[index - 1]) *
                     (velocity1[index + 1] - velocity1[index - 1]);
        if (GridRank > 1)
          veljumpmag +=
              (velocity2[index + GridDimension[0]] - velocity2[index - GridDimension[0]]) *
              (velocity2[index + GridDimension[0]] - velocity2[index - GridDimension[0]]);
        if (GridRank > 2)
          veljumpmag += (velocity3[index + GridDimension[0] * GridDimension[1]] -
                         velocity3[index - GridDimension[0] * GridDimension[1]]) *
                        (velocity3[index + GridDimension[0] * GridDimension[1]] -
                         velocity3[index - GridDimension[0] * GridDimension[1]]);

        veljumpmag = sqrt(veljumpmag);
        oldjump = 0.0;
        thisjump = 0.0;

        if (veljumpmag == 0.0)
          continue;

        gradvx = (velocity1[index + 1] - velocity1[index - 1]) / veljumpmag;
        if (GridRank > 1)
          gradvy = (velocity2[index + GridDimension[0]] - velocity2[index - GridDimension[0]]) /
                   veljumpmag;
        if (GridRank > 2)
          gradvz = (velocity3[index + GridDimension[0] * GridDimension[1]] -
                    velocity3[index - GridDimension[0] * GridDimension[1]]) /
                   veljumpmag;

        //Correct gradvx to point in the same direction as temperature gradient

        gradvx = ((temperature[index + 1] > temperature[index - 1]) ? (sqrt(gradvx * gradvx))
                                                                    : (-sqrt(gradvx * gradvx)));
        if (GridRank > 1)
          gradvy = ((temperature[index + GridDimension[0]] > temperature[index - GridDimension[0]])
                        ? (sqrt(gradvy * gradvy))
                        : (-sqrt(gradvy * gradvy)));
        if (GridRank > 2)
          gradvz = ((temperature[index + GridDimension[0] * GridDimension[1]] >
                     temperature[index - GridDimension[0] * GridDimension[1]])
                        ? (sqrt(gradvz * gradvz))
                        : (-sqrt(gradvz * gradvz)));

        num = 0.0;
        centervelx = velocity1[index];
        if (GridRank > 1)
          centervely = velocity2[index];
        if (GridRank > 2)
          centervelz = velocity3[index];

        maxdiv = flowdivergence[index];
        tempi = posti = index;
        while (true) {
          //Find next post-cell along velocity gradient
          //Make sure you are still in the grid
          if (((i + (int)(num * gradvx)) > (GridDimension[0] - 1)) ||
              ((i + (int)(num * gradvx)) < 0))
            break;
          posti = index + (int)(num * gradvx);

          if (GridRank > 1) {
            if (((j + (int)(num * gradvy)) > (GridDimension[1] - 1)) ||
                ((j + (int)(num * gradvy)) < 0))
              break;
            posti += ((int)(num * gradvy)) * GridDimension[0];
          }
          if (GridRank > 2) {
            if (((k + (int)(num * gradvz)) > (GridDimension[2] - 1)) ||
                ((k + (int)(num * gradvz)) < 0))
              break;
            posti += ((int)(num * gradvz)) * GridDimension[0] * GridDimension[1];
          }

          //If we haven't gone anywhere, increment num.
          if (posti == tempi) {
            num++;
            continue;
          }
          v1jump = gradvx * (velocity1[posti] - centervelx);
          if (GridRank > 1)
            v2jump = gradvy * (velocity2[posti] - centervely);
          if (GridRank > 2)
            v3jump = gradvz * (velocity3[posti] - centervelz);

          thisjump = v1jump * v1jump;
          if (GridRank > 1)
            thisjump += v2jump * v2jump;
          if (GridRank > 2)
            thisjump += v3jump * v3jump;
          thisjump = sqrt(thisjump);

          //Make sure velocity (dot) velgrad keeps increasing
          if (thisjump < oldjump) {
            posti = tempi;
            break;
          }
          //Make sure density/temperature keeps increasing
          if (temperature[posti] < temperature[tempi] || density[posti] < density[tempi]) {
            posti = tempi;
            break;
          }
          oldjump = thisjump;
          //Check for a shock in the current cell.  If not, set postV
          //and break out. Use last actual shocked cell as cell, not
          //the next one.
          if (flowdivergence[posti] >= 0.0) {
            posti = tempi;
            break;
          }
          //Check for better center of the shock.  If so, get out.
          if (flowdivergence[posti] < flowdivergence[index]) {
            num = -1;
            break;
          }
          //Check for local maximum in divergence.  If so, set
          //postV and break out
          if (flowdivergence[posti] < maxdiv) {
            //  postV = temperature[tempi];  //Debatable
            break;
          }
          //Update temporary i, maximum divergence, and increment num.
          tempi = posti;
          maxdiv = flowdivergence[posti];
          num++;
        }
        //If a center was found, continue to next cell.
        if (num == -1)
          continue;

        thisjump = 0.0;

        //Now find pre-shock cell
        num = 0.0;
        maxdiv = flowdivergence[index];
        tempi = prei = index;
        while (true) {
          //Find next pre-cell along max(ShockTemperatureFloor,temperature gradient
          //Make sure you are still in the grid
          if (((i - (int)(num * gradvx)) > (GridDimension[0] - 1)) ||
              ((i - (int)(num * gradvx)) < 0))
            break;
          prei = index - (int)(num * gradvx);

          if (GridRank > 1) {
            if (((j - (int)(num * gradvy)) > (GridDimension[1] - 1)) ||
                ((j - (int)(num * gradvy)) < 0))
              break;
            prei -= ((int)(num * gradvy)) * GridDimension[0];
          }
          if (GridRank > 2) {
            if (((k - (int)(num * gradvz)) > (GridDimension[2] - 1)) ||
                ((k - (int)(num * gradvz)) < 0))
              break;
            prei -= ((int)(num * gradvz)) * GridDimension[0] * GridDimension[1];
          }

          //If we haven't gone anywhere, increment num.
          if (prei == tempi) {
            num++;
            continue;
          }
          v1jump = gradvx * (velocity1[posti] - velocity1[prei]);
          if (GridRank > 1)
            v2jump = gradvy * (velocity2[posti] - velocity2[prei]);
          if (GridRank > 2)
            v3jump = gradvz * (velocity3[posti] - velocity3[prei]);

          thisjump = v1jump * v1jump;
          if (GridRank > 1)
            thisjump += v2jump * v2jump;
          if (GridRank > 2)
            thisjump += v3jump * v3jump;
          thisjump = sqrt(thisjump);

          //Make sure velocity jump keeps increasing
          if (thisjump < oldjump) {
            prei = tempi;
            break;
          }
          //Make sure density/temperature keeps decreasing
          if (temperature[prei] > temperature[tempi] || density[prei] > density[tempi]) {
            posti = tempi;
            break;
          }
          //Check for a shock in the current cell.  If not, set preV
          //and break out.
          if (flowdivergence[prei] >= 0.0) {
            break;
          }
          //Check for better center of the shock.  If so, get out.
          if (flowdivergence[prei] < flowdivergence[index]) {
            num = -1;
            break;
          }
          //Check for local maximum in divergence.  If so, set
          //preV and break out
          if (flowdivergence[prei] < maxdiv) {
            // preV = temperature[tempi];  //Debatable
            break;
          }
          //Update temporary i, maximum divergence, and increment num.
          tempi = prei;
          maxdiv = flowdivergence[prei];
          oldjump = thisjump;
          num++;
        }
        //If a center was found, continue to next cell.
        if (num == -1)
          continue;

        //temprat = max(ShockTemperatureFloor,postV)/(max(ShockTemperatureFloor,preV));
        //temprat = max(postV,ShockTemperatureFloor)/(max(preV,ShockTemperatureFloor));

        if (enzo::max(temperature[posti], ShockTemperatureFloor) <=
            enzo::max(temperature[prei], ShockTemperatureFloor))
          continue;

        if (density[posti] <= density[prei])
          continue;

        v1jump = gradvx * (velocity1[posti] - velocity1[prei]);
        if (GridRank > 1)
          v2jump = gradvy * (velocity2[posti] - velocity2[prei]);
        if (GridRank > 2)
          v3jump = gradvz * (velocity3[posti] - velocity3[prei]);

        thisjump = v1jump * v1jump;
        if (GridRank > 1)
          thisjump += v2jump * v2jump;
        if (GridRank > 2)
          thisjump += v3jump * v3jump;
        thisjump = sqrt(thisjump);

        //Speed of sound in code units of velocity

        //Figure out which one is the pre-shock cell:
        prei = ((temperature[prei] < temperature[posti]) ? prei : posti);

        Csound = sqrt(Gamma * kboltz * temperature[prei] / (Mu * mh)) / VelocityUnits;

        velmach = (1.0 / 3.0) * (2.0 * thisjump / Csound +
                                 sqrt(9.0 + 4.0 * thisjump * thisjump / Csound / Csound));

        if (velmach < 1.0)
          continue;

        mach[index] = velmach;

        if (StorePreShockFields) {
          pstemp[index] = enzo::max(temperature[prei], ShockTemperatureFloor);
          psden[index] = density[prei];
        }
      }
    }
  }

  /* deallocate temporary space */

  return SUCCESS;
}

// Purpose & pipeline role:
//   Detects shocks using a dimensionally split velocity-jump finder (Skillman
//   et al. 2008, ApJ 689, 1063), accumulating directional Mach numbers in
//   quadrature into the upstream (pre-shock) cell of each converging stencil.
//
// Governing physics & discretization:
//   Computes centered div(v) [1/code_time]. For each cell with div(v) < 0
//   (including one bordering ghost layer), inspects each coordinate axis
//   independently: picks the upstream neighbor where velocity enters faster,
//   evaluates pre-shock c_s [code velocity], and solves M_d = (1/3)*(2*|dv_d|/c_s
//   + sqrt(9 + 4*(dv_d/c_s)^2)) (Gamma = 5/3), combining M^2 = sum_d M_d^2.
//
// Algorithm steps:
//   Step 1: Guard ownership/baryons and build the host shock scratch workspace.
//   Step 2: Compute centered velocity divergence on interior and inner ghost cells.
//   Step 3: Sweep converging cells and accumulate axial Mach numbers in quadrature.
//
// Residency & invariants:
//   Host-only (RequireOnHost kBaryons); local to owning MPI rank; assumes uniform
//   cubic cells (CellWidth[0][0]) and writes Mach directly into pre-shock cells.
int grid::FindVelSplitShocks() {
  // Step 1: Guard grid ownership/baryon presence and build shock scratch workspace.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck((char *)"FindShocks");

  Real inv2dx = 1. / (2. * CellWidth[0][0]);

  int is = GridStartIndex[0];
  int js = GridStartIndex[1];
  int ks = GridStartIndex[2];
  int ie = GridEndIndex[0];
  int je = GridEndIndex[1];
  int ke = GridEndIndex[2];

  int i, j, k, index, prei;
  Real v1jump, v2jump, v3jump, Csound;

  enzo::ScratchScope scratch;
  const ShockWorkspace ws = PrepareShockWorkspace(*this, BaryonField, scratch);
  Real *density = ws.density;
  Real *velocity1 = ws.velocity1;
  Real *velocity2 = ws.velocity2;
  Real *velocity3 = ws.velocity3;
  Real *mach = ws.mach;
  Real *pstemp = ws.pstemp;
  Real *psden = ws.psden;
  double *flowdivergence = ws.flowdivergence;
  Real *temperature = ws.temperature;
  const Real VelocityUnits = ws.VelocityUnits;

  //  fprintf(stdout, "ShockTemperatureFloor= %e TemperatureUnits= %e\n",ShockTemperatureFloor, TemperatureUnits);

  // Step 2: Compute centered velocity divergence across interior and inner ghost cells.
  int kstart = 1;
  int kend = GridDimension[2] - 1;
  int jstart = 1;
  int jend = GridDimension[1] - 1;
  if (GridRank < 3) {
    kstart = 0;
    kend = 1;
  }
  if (GridRank < 2) {
    jstart = 0;
    jend = 1;
  }

  for (k = kstart; k < kend; k++) {
    for (j = jstart; j < jend; j++) {
      for (i = 1; i < GridDimension[0] - 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        flowdivergence[index] =
            (double)(inv2dx) * ((double)(velocity1[index + 1]) - (double)(velocity1[index - 1]));
        if (GridRank > 1)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity2[index + GridDimension[0]]) -
                                  (double)(velocity2[index - GridDimension[0]]));
        if (GridRank > 2)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity3[index + GridDimension[0] * GridDimension[1]]) -
                                  (double)(velocity3[index - GridDimension[0] * GridDimension[1]]));
      }
    }
  }

  // Step 3: Sweep converging cells (including one boundary ghost layer) and accumulate
  // directional velocity-jump Mach numbers in quadrature into pre-shock cells.
  // For 1D/2D runs, collapse unused dimensions so only k=0 or j=0 executes.
  if (GridRank < 3) {
    ks = 1;
    ke = -1;
  }
  if (GridRank < 2) {
    js = 1;
    je = -1;
  }
  for (k = ks - 1; k <= ke + 1; k++) {
    for (j = js - 1; j <= je + 1; j++) {
      for (i = is - 1; i <= ie + 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        if (flowdivergence[index] >= 0.0)
          continue;

        //x-direction
        v1jump = fabs(velocity1[index + 1] - velocity1[index - 1]);
        if (velocity1[index + 1] > velocity1[index - 1])
          prei = index - 1;
        else
          prei = index + 1;

        Csound = sqrt(Gamma * kboltz * temperature[prei] / (Mu * mh)) / VelocityUnits;
        mach[prei] = (1.0 / 3.0) *
                     (2.0 * v1jump / Csound + sqrt(9.0 + 4.0 * v1jump * v1jump / Csound / Csound));

        //y-direction

        if (GridRank > 1) {
          v2jump = fabs(velocity2[index + GridDimension[0]] - velocity2[index - GridDimension[0]]);
          if (velocity2[index + GridDimension[0]] > velocity2[index - GridDimension[0]])
            prei = index - GridDimension[0];
          else
            prei = index + GridDimension[0];
          Csound = sqrt(Gamma * kboltz * temperature[prei] / (Mu * mh)) / VelocityUnits;
          mach[prei] = sqrt(
              mach[prei] * mach[prei] +
              (1.0 / 3.0) *
                  (2.0 * v2jump / Csound + sqrt(9.0 + 4.0 * v2jump * v2jump / Csound / Csound)) *
                  (1.0 / 3.0) *
                  (2.0 * v2jump / Csound + sqrt(9.0 + 4.0 * v2jump * v2jump / Csound / Csound)));
        }

        //z-direction

        if (GridRank > 2) {
          v3jump = fabs(velocity3[index + GridDimension[0] * GridDimension[1]] -
                        velocity3[index - GridDimension[0] * GridDimension[1]]);
          if (velocity3[index + GridDimension[0] * GridDimension[1]] >
              velocity3[index - GridDimension[0] * GridDimension[1]])
            prei = index - GridDimension[0] * GridDimension[1];
          else
            prei = index + GridDimension[0] * GridDimension[1];
          Csound = sqrt(Gamma * kboltz * temperature[prei] / (Mu * mh)) / VelocityUnits;
          mach[prei] = sqrt(
              mach[prei] * mach[prei] +
              (1.0 / 3.0) *
                  (2.0 * v3jump / Csound + sqrt(9.0 + 4.0 * v3jump * v3jump / Csound / Csound)) *
                  (1.0 / 3.0) *
                  (2.0 * v3jump / Csound + sqrt(9.0 + 4.0 * v3jump * v3jump / Csound / Csound)));
        }

        if (StorePreShockFields) {
          pstemp[index] = enzo::max(temperature[prei], ShockTemperatureFloor);
          psden[index] = density[prei];
        }
      }
    }
  }

  /* deallocate temporary space */

  return SUCCESS;
}

// Purpose & pipeline role:
//   Detects shocks using a dimensionally split temperature-jump finder (Skillman
//   et al. 2008, ApJ 689, 1063), bracketing pre/post-shock states along each
//   coordinate axis and storing the maximum axial Mach number in Mach.
//
// Governing physics & discretization:
//   Evaluates centered grad(max(T, ShockTemperatureFloor)) . grad(s) and
//   div(v) [1/code_time]. For converging cells with grad(T).grad(s) > 0, steps
//   along +/-x, +/-y, and +/-z toward increasing (post-shock) and decreasing
//   (pre-shock) T and rho until monotonicity fails, div(v) >= 0, or a deeper
//   divergence minimum is found. Computes M from the floored Rankine-Hugoniot
//   temperature ratio assuming Gamma = 5/3 and keeps max(M_x, M_y, M_z).
//
// Algorithm steps:
//   Step 1: Guard ownership/baryons and build the host shock scratch workspace.
//   Step 2: Compute centered grad(T).grad(s) and div(v) on interior/inner ghost cells.
//   Step 3: Sweep each candidate cell independently along x, y, and z for max Mach.
//
// Residency & invariants:
//   Host-only (RequireOnHost kBaryons); local to owning MPI rank; assumes uniform
//   cubic cells (CellWidth[0][0]) and writes Mach/pre-shock fields on host.
int grid::FindTempSplitShocks() {
  // Step 1: Guard grid ownership/baryon presence and build shock scratch workspace.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck((char *)"FindShocks");

  Real invdx = 1. / (CellWidth[0][0]);
  Real inv2dx = 1. / (2. * CellWidth[0][0]);
  Real inv2dx2 = invdx * invdx;

  int is = GridStartIndex[0];
  int js = GridStartIndex[1];
  int ks = GridStartIndex[2];
  int ie = GridEndIndex[0];
  int je = GridEndIndex[1];
  int ke = GridEndIndex[2];

  int i, j, k, index, posti, prei;
  Real maxdiv;

  //Specific for Split Temperature:
  Real tempden, temptemp, mach1, postT, preT, temprat;
  int centerfound;

  enzo::ScratchScope scratch;
  const ShockWorkspace ws = PrepareShockWorkspace(*this, BaryonField, scratch);
  Real *density = ws.density;
  Real *velocity1 = ws.velocity1;
  Real *velocity2 = ws.velocity2;
  Real *velocity3 = ws.velocity3;
  Real *mach = ws.mach;
  Real *pstemp = ws.pstemp;
  Real *psden = ws.psden;
  Real *entropy = ws.entropy;
  Real *tempgrad_dot_entropygrad = ws.tempgrad_dot_entropygrad;
  double *flowdivergence = ws.flowdivergence;
  Real *temperature = ws.temperature;

  // Step 2: Compute centered grad(T).grad(s) and div(v) across interior/inner ghost cells.
  int kstart = 1;
  int kend = GridDimension[2] - 1;
  int jstart = 1;
  int jend = GridDimension[1] - 1;
  if (GridRank < 3) {
    kstart = 0;
    kend = 1;
  }
  if (GridRank < 2) {
    jstart = 0;
    jend = 1;
  }

  for (k = kstart; k < kend; k++) {
    for (j = jstart; j < jend; j++) {
      for (i = 1; i < GridDimension[0] - 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        tempgrad_dot_entropygrad[index] =
            inv2dx2 * ((enzo::max(ShockTemperatureFloor, temperature[index + 1]) -
                        enzo::max(ShockTemperatureFloor, temperature[index - 1])) *
                       (entropy[index + 1] - entropy[index - 1]));
        if (GridRank > 1)
          tempgrad_dot_entropygrad[index] +=
              inv2dx2 * ((enzo::max(ShockTemperatureFloor, temperature[index + GridDimension[0]]) -
                          enzo::max(ShockTemperatureFloor, temperature[index - GridDimension[0]])) *
                         (entropy[index + GridDimension[0]] - entropy[index - GridDimension[0]]));
        if (GridRank > 2)
          tempgrad_dot_entropygrad[index] +=
              inv2dx2 * ((enzo::max(ShockTemperatureFloor,
                                    temperature[index + GridDimension[0] * GridDimension[1]]) -
                          enzo::max(ShockTemperatureFloor,
                                    temperature[index - GridDimension[0] * GridDimension[1]])) *
                         (entropy[index + GridDimension[0] * GridDimension[1]] -
                          entropy[index - GridDimension[0] * GridDimension[1]]));

        // Evaluate centered velocity divergence in double precision across active axes.
        flowdivergence[index] =
            (double)(inv2dx) * ((double)(velocity1[index + 1]) - (double)(velocity1[index - 1]));
        if (GridRank > 1)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity2[index + GridDimension[0]]) -
                                  (double)(velocity2[index - GridDimension[0]]));
        if (GridRank > 2)
          flowdivergence[index] +=
              (double)(inv2dx) * ((double)(velocity3[index + GridDimension[0] * GridDimension[1]]) -
                                  (double)(velocity3[index - GridDimension[0] * GridDimension[1]]));
      }
    }
  }

  // Step 3: Sweep candidate cells along x, y, and z independently to find pre/post-shock
  // bounds and keep the maximum axial Rankine-Hugoniot Mach number.
  // For 1D/2D runs, collapse unused dimensions so only k=0 or j=0 executes.
  if (GridRank < 3) {
    ks = 1;
    ke = -1;
  }
  if (GridRank < 2) {
    js = 1;
    je = -1;
  }
  for (k = ks - 1; k <= ke + 1; k++) {
    for (j = js - 1; j <= je + 1; j++) {
      for (i = is - 1; i <= ie + 1; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        if (tempgrad_dot_entropygrad[index] <= 0.0 || flowdivergence[index] >= 0.0)
          continue;

        //x-direction

        posti = index;
        tempden = density[index];
        maxdiv = flowdivergence[index];
        temptemp = temperature[index];
        while (true) {
          if (temperature[index + 1] >= temperature[index - 1]) {
            posti++;
          } else {
            posti--;
          }
          //Make sure temperature/density keeps increasing
          if (temperature[posti] < temptemp || density[posti] < tempden) {
            break;
          } else {
            temptemp = temperature[posti];
            tempden = density[posti];
          }

          if (flowdivergence[posti] < maxdiv || flowdivergence[posti] >= 0.0) {
            postT = temperature[posti];
            break;
          }
          if (flowdivergence[posti] < flowdivergence[index]) {
            centerfound = 1;
            break;
          }
          maxdiv = flowdivergence[posti];
        }
        prei = index;
        tempden = density[index];
        temptemp = temperature[index];
        while (true) {
          if (temperature[index + 1] < temperature[index - 1]) {
            prei++;
          } else {
            prei--;
          }
          //Make sure temperature/density keeps decreasing
          if (temperature[prei] > temptemp || density[prei] > tempden) {
            break;
          } else {
            temptemp = temperature[prei];
            tempden = density[prei];
          }
          if (flowdivergence[prei] < maxdiv || flowdivergence[prei] >= 0.0) {
            preT = temperature[prei];
            break;
          }
          if (flowdivergence[prei] < flowdivergence[index]) {
            centerfound = 1;
            break;
          }
          maxdiv = flowdivergence[prei];
        }
        if (centerfound != 1 && density[posti] > density[prei] &&
            temperature[posti] > temperature[prei]) {
          temprat =
              enzo::max(postT, ShockTemperatureFloor) / (enzo::max(preT, ShockTemperatureFloor));

          mach[index] =
              sqrt((8.0 * temprat - 7.0e0 +
                    sqrt((7.0e0 - 8.0e0 * temprat) * (7.0e0 - 8.0e0 * temprat) + 15.0e0)) /
                   5.0e0);
        }

        //y-direction
        if (GridRank > 1) {
          posti = index;
          tempden = density[index];
          temptemp = temperature[index];
          while (true) {
            maxdiv = flowdivergence[index];
            if (temperature[index + GridDimension[0]] >= temperature[index - GridDimension[0]]) {
              posti += GridDimension[0];
            } else {
              posti -= GridDimension[0];
            }
            //Make sure temperature/density keeps increasing
            if (temperature[posti] < temptemp || density[posti] < tempden) {
              break;
            } else {
              temptemp = temperature[posti];
              tempden = density[posti];
            }

            if (flowdivergence[posti] < maxdiv || flowdivergence[posti] >= 0.0) {
              postT = temperature[posti];
              break;
            }
            if (flowdivergence[posti] < flowdivergence[index]) {
              centerfound = 1;
              break;
            }
            maxdiv = flowdivergence[posti];
          }
          prei = index;
          tempden = density[index];
          temptemp = temperature[index];
          while (true) {
            if (temperature[index + GridDimension[0]] < temperature[index - GridDimension[0]]) {
              prei += GridDimension[0];
            } else {
              prei -= GridDimension[0];
            }
            //Make sure temperature/density keeps decreasing
            if (temperature[prei] > temptemp || density[prei] > tempden) {
              break;
            } else {
              temptemp = temperature[prei];
              tempden = density[prei];
            }

            if (flowdivergence[prei] < maxdiv || flowdivergence[prei] >= 0.0) {
              preT = temperature[prei];
              break;
            }
            if (flowdivergence[prei] < flowdivergence[index]) {
              centerfound = 1;
              break;
            }
            maxdiv = flowdivergence[prei];
          }
          if (centerfound != 1 && density[posti] > density[prei] &&
              temperature[posti] > temperature[prei]) {
            temprat =
                enzo::max(postT, ShockTemperatureFloor) / (enzo::max(preT, ShockTemperatureFloor));

            mach1 = sqrt((8.0 * temprat - 7.0e0 +
                          sqrt((7.0e0 - 8.0e0 * temprat) * (7.0e0 - 8.0e0 * temprat) + 15.0e0)) /
                         5.0e0);
            if (mach1 > mach[index])
              mach[index] = mach1;
          }
        }

        //z-direction
        if (GridRank > 2) {
          posti = index;
          tempden = density[index];
          temptemp = temperature[index];
          while (true) {
            maxdiv = flowdivergence[index];
            if (temperature[index + GridDimension[0] * GridDimension[1]] >=
                temperature[index - GridDimension[0] * GridDimension[1]]) {
              posti += GridDimension[0] * GridDimension[1];
            } else {
              posti -= GridDimension[0] * GridDimension[1];
            }
            //Make sure temperature/density keeps increasing
            if (temperature[posti] < temptemp || density[posti] < tempden) {
              break;
            } else {
              temptemp = temperature[posti];
              tempden = density[posti];
            }

            if (flowdivergence[posti] < maxdiv || flowdivergence[posti] >= 0.0) {
              postT = temperature[posti];
              break;
            }
            if (flowdivergence[posti] < flowdivergence[index]) {
              centerfound = 1;
              break;
            }
            maxdiv = flowdivergence[posti];
          }
          prei = index;
          tempden = density[index];
          temptemp = temperature[index];
          while (true) {
            if (temperature[index + GridDimension[0] * GridDimension[1]] <
                temperature[index - GridDimension[0] * GridDimension[1]]) {
              prei += GridDimension[0] * GridDimension[1];
            } else {
              prei -= GridDimension[0] * GridDimension[1];
            }
            //Make sure temperature/density keeps decreasing
            if (temperature[prei] > temptemp || density[prei] > tempden) {
              break;
            } else {
              temptemp = temperature[prei];
              tempden = density[prei];
            }

            if (flowdivergence[prei] < maxdiv || flowdivergence[prei] >= 0.0) {
              preT = temperature[prei];
              break;
            }
            if (flowdivergence[prei] < flowdivergence[index]) {
              centerfound = 1;
              break;
            }
            maxdiv = flowdivergence[prei];
          }
          if (centerfound != 1 && density[posti] > density[prei] &&
              temperature[posti] > temperature[prei]) {
            temprat =
                enzo::max(postT, ShockTemperatureFloor) / (enzo::max(preT, ShockTemperatureFloor));

            mach1 = sqrt((8.0 * temprat - 7.0e0 +
                          sqrt((7.0e0 - 8.0e0 * temprat) * (7.0e0 - 8.0e0 * temprat) + 15.0e0)) /
                         5.0e0);
            if (mach1 > mach[index])
              mach[index] = mach1;
          }
        }  // GridRank > 2
        if (StorePreShockFields) {
          pstemp[index] = enzo::max(temperature[prei], ShockTemperatureFloor);
          psden[index] = density[prei];
        }
      }  // for i
    }  // for j
  }  // for k

  /* deallocate temporary space */

  return SUCCESS;
}
