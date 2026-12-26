/***********************************************************************
/
/  INTERPOLATE PARTICLE QUANTITIES TO GRID
/
/  written by: John Wise
/  date:       June, 2009
/  modified1:  
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "phys_constants.h"

#include "FOF_allvars.h"
#include "FOF_nrutil.h"
#include "FOF_proto.h"

#ifdef USE_MPI
#endif /* USE_MPI */

/*
 * Interpolate SPH-smoothed dark matter density (and optionally velocity dispersion and
 * 3D bulk velocity when OutputSmoothedDarkMatter == 2) from the FOF/Subfind neighbor tree
 * onto this grid's active cells in InterpolatedField[0..NumberOfFields-1].
 *
 * Governing equations and unit conversions:
 * - Tree coordinates in D->P are in comoving kpc (LengthConversion = (LengthUnits / kpc_cm)
 *   * (1 + z)), particle masses in 1e10 Msun, and velocities in proper km/s.
 * - For each active cell inside the local rank's x-slab, ngb_treefind locates the
 *   D->DesDensityNgb nearest neighbors and smoothing length h = sqrt(h2).
 * - Tabulated cubic-spline kernel weights wk[n] = m_n * W(r_n/h) accumulate density
 *   (scaled by h^-3 * 6.76779e-22 * (1+z)^3 / DensityUnits to code density units) and
 *   velocity moments (scaled by 1e5 / VelocityUnits to code velocity units).
 *
 * Algorithm steps:
 *   Step 1: Determine overlapping x-slabs [min_slab, max_slab] and output field count.
 *   Step 2: In COMMUNICATION_POST_RECEIVE, post MPI_Irecv buffers on ProcessorNumber.
 *   Step 3: In COMMUNICATION_SEND, slice the grid to the local x-slab and evaluate SPH
 *           kernel sums over D->DesDensityNgb neighbors per cell.
 *   Step 4: Normalize, convert to code units, and send non-local slab buffers to
 *           ProcessorNumber (or accumulate incoming slabs in COMMUNICATION_RECEIVE).
 *
 * MPI/residency invariants:
 * - Executes on host CPU only; D must be non-null in COMMUNICATION_SEND.
 * - Overlapping x-slabs from ranks [min_slab, max_slab] are summed onto ProcessorNumber's
 *   InterpolatedField; non-overlapping owning ranks still zero-allocate InterpolatedField.
 */
int grid::InterpolateParticlesToGrid(FOFData *D) {
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
      CommunicationDirection == COMMUNICATION_RECEIVE)
    if (NumberOfProcessors == 1 || MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

  if (CommunicationDirection == COMMUNICATION_SEND && D == NULL)
    ENZO_FAIL("D (FOFData) cannot be null in send-mode!");

  int ActiveDim[MAX_DIMENSION];
  int min_slab, max_slab, NumberOfFields = 0;
  int i, j, k, n, field, dim, size;
  int DensNum, VrmsNum, Vel1Num, Vel3Num;

#ifdef USE_MPI
  int proc;
  MPI_Datatype DataType = enzo::mpi_type<Real>();
  int Count;
  int Source;
  int Tag;
  Real *buffer;
#endif /* USE_MPI */

  /* Calculate the overlapping slabs */

  // Step 1: Bound MPI x-slabs overlapping [GridLeftEdge[0], GridRightEdge[0]].
  if (NumberOfProcessors == 1) {
    min_slab = 0;
    max_slab = 0;
  } else {
    min_slab = (int)(NumberOfProcessors * (GridLeftEdge[0] - DomainLeftEdge[0]) /
                     (DomainRightEdge[0] - DomainLeftEdge[0]));
    max_slab = (int)(NumberOfProcessors * (GridRightEdge[0] - DomainLeftEdge[0]) /
                     (DomainRightEdge[0] - DomainLeftEdge[0]));
    min_slab = enzo::max(min_slab, 0);
    max_slab = enzo::min(max_slab, NumberOfProcessors - 1);
  }

  /* Post receive mode :: allocate memory and post receives */

  switch (OutputSmoothedDarkMatter) {
    case 1:
      NumberOfFields = 1;
      break;  // density
    case 2:
      NumberOfFields = 5;
      break;  // + rms velocity + 3-velocity
    default:
      enzo::print(stdout, "Unrecognized value for OutputSmoothedDarkMatter = {}\n",
                  OutputSmoothedDarkMatter);
      enzo::print(stdout, "Setting to 1.  Outputting smoothed density only.\n");
      OutputSmoothedDarkMatter = 1;
      NumberOfFields = 1;
      break;
  }  // ENDSWITCH

  /* Assign field numbers */

  DensNum = 0;
  VrmsNum = 1;
  Vel1Num = 2;
  Vel3Num = 4;

  size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    size *= ActiveDim[dim];
  }

  /************************* POST-RECEIVE MODE *************************/

#ifdef USE_MPI
  // Step 2: Post asynchronous receives from all overlapping remote x-slabs.
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    Count = size;
    for (proc = min_slab; proc <= max_slab; proc++)
      if (proc != MyProcessorNumber) {
        Source = proc;
        for (field = 0; field < NumberOfFields; field++) {
          buffer = new Real[size];
          Tag = MPI_SENDPARTFIELD_TAG + field;
          MPI_Request req = MPI_REQUEST_NULL;
          MPI_Irecv(buffer, Count, DataType, Source, Tag, MPI_COMM_WORLD, &req);
          grid *self = this;
          enzo::mpi::post_grid_receive(
              req, enzo::mpi::SendRecvSlab::from_typed(buffer), self, nullptr, 17,
              /*parallel_safe=*/false,
              [self](fluxes **[], int[], TopGridData *) -> int {
                return self->InterpolateParticlesToGrid(NULL);
              },
              field);

        }  // ENDFOR field

      }  // ENDIF different processor
  }  // ENDIF post_receive
#endif /* USE_MPI */

  /************************* SEND MODE *************************/
  // Interpolate from particles to grid here.  Then send if needed.

  // Step 3: Evaluate SPH-smoothed fields on the local x-slab and convert units.
  if (CommunicationDirection == COMMUNICATION_SEND) {
    Real *r2list = NULL;
    int *ngblist = NULL;

    int slab, ind, ik, SlabStartIndex, SlabEndIndex, index;
    FLOAT SlabLeftEdge, SlabRightEdge;
    double CellPos[MAX_DIMENSION];
    double r, h, h2, hinv, hinv3, u, delv, weight;
    double *wk = NULL;

    FLOAT a, dadt, CurrentRedshift = 0.0;
    Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits, LengthConversion;
    Real UnitConversion[MAX_NUMBER_OF_BARYON_FIELDS];

    // Exit if not overlapping.  But we still need to allocate memory if
    // this is the host processor.

    if (MyProcessorNumber < min_slab || MyProcessorNumber > max_slab) {
      if (MyProcessorNumber == ProcessorNumber)
        for (field = 0; field < NumberOfFields; field++) {
          InterpolatedField[field] = new Real[size];
          for (i = 0; i < size; i++)
            InterpolatedField[field][i] = 0.0;
        }
      return SUCCESS;
    }

    // Get units
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
    if (ComovingCoordinates) {
      CosmologyComputeExpansionFactor(Time, &a, &dadt);
      CurrentRedshift = (1 + InitialRedshift) / a - 1;
    }

    // 1e10 Msun / (comoving kpc)^3 -> DensityUnits
    // 6.77e-22 = 1e10 Msun / kpc^3 in amu
    UnitConversion[DensNum] = 6.76779e-22 * pow(1 + CurrentRedshift, 3) / DensityUnits;

    // proper km/s -> VelocityUnits
    for (field = VrmsNum; field <= Vel3Num; field++)
      UnitConversion[field] = 1e5 / VelocityUnits;

    // Determine where the slab starts / ends in the grid.
    slab = MyProcessorNumber;
    SlabLeftEdge = slab * (DomainRightEdge[0] - DomainLeftEdge[0]) / NumberOfProcessors;
    SlabRightEdge = (slab + 1) * (DomainRightEdge[0] - DomainLeftEdge[0]) / NumberOfProcessors;

    SlabStartIndex = (int)((SlabLeftEdge - GridLeftEdge[0]) / CellWidth[0][0]);
    SlabStartIndex = enzo::max(SlabStartIndex, 0);

    SlabEndIndex = (int)((SlabRightEdge - GridLeftEdge[0]) / CellWidth[0][0]) - 1;
    SlabEndIndex = enzo::min(SlabEndIndex, ActiveDim[0] - 1);

    // Allocate and zero memory
    for (field = 0; field < NumberOfFields; field++) {
      InterpolatedField[field] = new Real[size];
      for (i = 0; i < size; i++)
        InterpolatedField[field][i] = 0.0;
    }

    wk = new double[D->DesDensityNgb];

    // Tree is built in comoving kpc, so CellPos is.
    LengthConversion = (LengthUnits / kpc_cm) * (1.0 + CurrentRedshift);

    for (k = 0; k < ActiveDim[2]; k++) {
      CellPos[2] = LengthConversion * (GridLeftEdge[2] + (k + 0.5) * CellWidth[2][0]);
      for (j = 0; j < ActiveDim[1]; j++) {
        CellPos[1] = LengthConversion * (GridLeftEdge[1] + (j + 0.5) * CellWidth[1][0]);
        index = SlabStartIndex + ActiveDim[0] * (j + ActiveDim[1] * k);
        for (i = SlabStartIndex; i <= SlabEndIndex; i++, index++) {
          CellPos[0] = LengthConversion * (GridLeftEdge[0] + (i + 0.5) * CellWidth[0][0]);
          h2 = ngb_treefind(D->P, CellPos, D->DesDensityNgb, 0, &ngblist, &r2list);
          h = sqrt(h2);
          hinv = 1.0 / h;
          hinv3 = hinv * hinv * hinv;
          weight = 0;

          for (n = 0; n < D->DesDensityNgb; n++) {
            r = sqrt(r2list[n]);
            ind = ngblist[n];
            if (r < h) {
              u = r * hinv;
              ik = (int)(u * KERNEL_TABLE);
              wk[n] = D->P[ind].Mass * (D->Kernel[ik] + (D->Kernel[ik + 1] - D->Kernel[ik]) *
                                                            (u - D->KernelRad[ik]) * KERNEL_TABLE);
              weight += D->P[ind].Mass;

              // Density
              InterpolatedField[DensNum][index] += wk[n];

              // Particle velocities and velocity dispersions (later)
              if (OutputSmoothedDarkMatter > 1)
                for (dim = 0; dim < 3; dim++)
                  InterpolatedField[Vel1Num + dim][index] += wk[n] * D->P[ind].Vel[dim];
            }  // ENDIF r < h
            else
              wk[n] = 0.0;

          }  // ENDFOR n

          // After we've calculated the bulk velocity, we can compute
          // the rms velocity.
          if (OutputSmoothedDarkMatter > 1)
            for (n = 0; n < D->DesDensityNgb; n++) {
              ind = ngblist[n];
              for (dim = 0; dim < 3; dim++) {
                delv = InterpolatedField[Vel1Num + dim][index] - D->P[ind].Vel[dim];
                InterpolatedField[VrmsNum][index] += wk[n] * delv * delv;
              }  // ENDFOR dim
            }  // ENDFOR n

          // Step 4: Normalize smoothed density/velocities and convert to code units.
          // Normalize and convert to enzo units
          InterpolatedField[DensNum][index] *= hinv3;

          for (field = VrmsNum; field <= Vel3Num && field < NumberOfFields; field++)
            InterpolatedField[field][index] /= weight;

          if (OutputSmoothedDarkMatter > 1)
            InterpolatedField[VrmsNum][index] = sqrt(InterpolatedField[VrmsNum][index]);

          for (field = 0; field < NumberOfFields; field++)
            InterpolatedField[field][index] *= UnitConversion[field];

        }  // ENDFOR i
      }  // ENDFOR j
    }  // ENDFOR k

    delete[] wk;

#ifdef USE_MPI
    if (MyProcessorNumber != ProcessorNumber) {
      for (field = 0; field < NumberOfFields; field++) {
        Tag = MPI_SENDPARTFIELD_TAG + field;
        CommunicationBufferedSend(InterpolatedField[field], size, DataType, ProcessorNumber, Tag,
                                  MPI_COMM_WORLD, size * sizeof(Real));
        delete[] InterpolatedField[field];
        InterpolatedField[field] = NULL;
      }  // ENDFOR field

    }  // ENDIF different processors
#endif /* USE_MPI */

  }  // ENDIF send

  /************************* RECEIVE MODE *************************/
  // Sum the data that's received.

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE) {
    buffer = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    field = enzo::mpi::ExchangeContext::current_receive_arg();
    for (i = 0; i < size; i++)
      InterpolatedField[field][i] += buffer[i];

  }  // ENDIF receive
#endif /* USE_MPI */

  return SUCCESS;
}
