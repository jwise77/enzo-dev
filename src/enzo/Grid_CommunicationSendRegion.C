/***********************************************************************
/
/  GRID CLASS (SEND FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
/  INPUTS:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "EnzoProlongationKernels.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiExchange.h"

// function prototypes

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dststart3);

#ifdef USE_MPI
#endif /* USE_MPI */

/*
 * grid::CommunicationSendRegion
 *
 * Packs a rectangular subregion of baryon, face-centered MHD-CT, gravity,
 * potential, or acceleration fields from this grid into a contiguous buffer
 * and delivers it to a possibly remote replica grid ToGrid on ToProcessor.
 *
 * Protocol & layout:
 *   - Uses Enzo's non-blocking two-phase MPI exchange (POST_RECEIVE -> SEND ->
 *     RECEIVE). Cross-rank blocking COMMUNICATION_SEND_RECEIVE is retired and
 *     fails with ENZO_VFAIL.
 *   - Subregion extraction uses Fortran copy3d in a shared index frame:
 *     sstart = (0, 0, 0) and dstart = RegionStart copies
 *     source[RegionStart : RegionStart + RegionDim] into dest[0 : RegionDim].
 *   - All field values are transferred verbatim in code units without rescaling.
 *
 * Algorithm steps:
 *   Step 1: Validate protocol mode, exit uninvolved ranks, and size buffer
 *           (including load-balancing timers and MHD-CT face-centered slots).
 *   Step 2: Obtain staged receive buffer from ExchangeContext or allocate a
 *           temporary send/local buffer.
 *   Step 3: Sync requested source slabs to host (kReadOnly) and pack via copy3d.
 *   Step 4: For cross-rank transfers, initiate buffered MPI send on source or
 *           post MPI_Irecv and transfer buffer ownership to ExchangeContext.
 *   Step 5: On destination unpack, replace ToGrid field slots, copy out of
 *           buffer, restore timers, and free temporary non-staged buffers.
 *
 * Residency & ownership invariants:
 *   - Source slabs are pulled host-coherent via RequireOnHost before packing.
 *   - In COMMUNICATION_SEND, CommunicationBufferedSend(..., BUFFER_IN_PLACE)
 *     takes ownership of buffer; in COMMUNICATION_POST_RECEIVE, ExchangeContext
 *     owns buffer until COMMUNICATION_RECEIVE completes, so RECEIVE never
 *     deletes buffer here.
 */
int grid::CommunicationSendRegion(grid *ToGrid, int ToProcessor, int SendField, int NewOrOld,
                                  int RegionStart[], int RegionDim[],
                                  [[maybe_unused]] bool PreblendHighOrder,
                                  [[maybe_unused]] Real BlendCoef1,
                                  [[maybe_unused]] Real BlendCoef2) {
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<Real>();

  if (ProcessorNumber != ToProcessor && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::CommunicationSendRegion (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, ToProcessor);
  }

  /* Return if not on processor. */

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  //  if (MyProcessorNumber != ProcessorNumber &&
  //      MyProcessorNumber != ToProcessor)
  //    return SUCCESS;

  int i, index, field, dim, Zero[] = {0, 0, 0};

  // Step 1: Compute transfer element count (field count * RegionSize).

  int NumberOfFields =
      ((SendField == ALL_FIELDS) ? NumberOfBaryonFields : 1) * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

  if (SendField == ACCELERATION_FIELDS)
    NumberOfFields = GridRank * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

  int RegionSize = RegionDim[0] * RegionDim[1] * RegionDim[2];
  int TransferSize = RegionSize * NumberOfFields;

  // Reserve ObservedCost/EstimatedCost pairs appended after NEW_ONLY ALL_FIELDS.
  if (SendField == ALL_FIELDS && NewOrOld == NEW_ONLY)
    TransferSize += 2 * MAX_COMPUTE_TIMERS;

  // Account for staggered MHD-CT face-centered arrays (MHDAdd[f][d] = delta_fd).
  // Retains a historical 3*RegionSize reservation even though OldCenteredField
  // is not packed; MHDeRegionDim/Size are computed but unused here.

  int MHDRegionDim[3][3], MHDRegionSize[3] = {1, 1, 1};
  int MHDeRegionDim[3][3], MHDeRegionSize[3] = {1, 1, 1};

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    //Account for face centered field.  Note that I don't want to communicate the OldCenteredField
    TransferSize +=
        ((SendField == ALL_FIELDS) ? 3 * RegionSize : 0) * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

    for (field = 0; field < 3; field++) {
      for (dim = 0; dim < 3; dim++) {
        MHDRegionDim[field][dim] = RegionDim[dim] + MHDAdd[field][dim];
        MHDRegionSize[field] *= MHDRegionDim[field][dim];
        MHDeRegionDim[field][dim] = RegionDim[dim] + ((field == dim) ? 0 : 1);
        MHDeRegionSize[field] *= MHDeRegionDim[field][dim];
      }

      TransferSize += ((SendField == ALL_FIELDS) ? MHDRegionSize[field] : 0) *
                      ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

    }  //field

  }  //if(UseMHDCT)

  // Step 2: Reuse staged ExchangeContext buffer on RECEIVE; otherwise allocate.

  Real *buffer = NULL;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
    buffer = new Real[TransferSize];

  // Step 3: On source rank, sync requested slabs to host and pack via copy3d.

  if (MyProcessorNumber == ProcessorNumber) {
    const bool do_preblend =
        PreblendHighOrder && (NewOrOld == NEW_ONLY) && (SendField == ALL_FIELDS);
    // Ensure requested source slabs are coherent on host before MPI packing.
    std::uint32_t host_mask = enzo::target::kNone;
    if (SendField == ALL_FIELDS || (SendField >= 0 && SendField < NumberOfBaryonFields)) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        host_mask |= enzo::target::kBaryons;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY || do_preblend)
        host_mask |= enzo::target::kOldBaryons;
      if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
        if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
          host_mask |= enzo::target::kMhdCt;
        if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY || do_preblend)
          host_mask |= enzo::target::kOldMhdCt;
      }
    }
    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES)
      host_mask |= enzo::target::kGravMassParticles;
    if (SendField == GRAVITATING_MASS_FIELD)
      host_mask |= enzo::target::kGravMass;
    if (SendField == POTENTIAL_FIELD)
      host_mask |= enzo::target::kPotential;
    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        host_mask |= enzo::target::kAccel;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        host_mask |= enzo::target::kOldAccel;
    }
    if (host_mask != enzo::target::kNone) {
      this->RequireOnHost(host_mask, enzo::target::AccessMode::kReadOnly);
    }
    if (do_preblend && (this->HasValidDenseOutputSlopes() || this->HasValidDenseMagSlopes())) {
      this->EnsureDenseOutputSlopesOnHost();
    }

    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
      const bool use_b_slopes =
          do_preblend && this->HasValidDenseOutputSlopes() && BlendCoef1 > Real(0.0) &&
          BlendCoef2 > Real(0.0) && this->GetDenseOutputSlope0Host() != nullptr &&
          this->GetDenseOutputSlope1Host() != nullptr && this->GetDenseOutputSlopeStride() > 0;
      const Real *ps0_slab = use_b_slopes ? this->GetDenseOutputSlope0Host() : nullptr;
      const Real *ps1_slab = use_b_slopes ? this->GetDenseOutputSlope1Host() : nullptr;
      const std::size_t ds_stride =
          use_b_slopes ? static_cast<std::size_t>(this->GetDenseOutputSlopeStride()) : 0u;
      const std::size_t gd0 = static_cast<std::size_t>(GridDimension[0]);
      const std::size_t gplane = gd0 * static_cast<std::size_t>(GridDimension[1]);

      // Pack each requested baryon field, optionally pre-blending with cubic Hermite slopes.
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          if (do_preblend && OldBaryonField[field] != NULL && BaryonField[field] != NULL) {
            const Real *pold = OldBaryonField[field];
            const Real *pnew = BaryonField[field];
            const Real *ps0_f =
                use_b_slopes ? (ps0_slab + static_cast<std::size_t>(field) * ds_stride) : nullptr;
            const Real *ps1_f =
                use_b_slopes ? (ps1_slab + static_cast<std::size_t>(field) * ds_stride) : nullptr;
            const bool is_pos =
                enzo::prolong::is_positive_baryon_field_type(static_cast<int>(FieldType[field]));
            Real *dst = &buffer[index];
            std::size_t out_off = 0;
            for (int kk = 0; kk < RegionDim[2]; ++kk) {
              const std::size_t kbase = static_cast<std::size_t>(RegionStart[2] + kk) * gplane;
              for (int jj = 0; jj < RegionDim[1]; ++jj) {
                const std::size_t row = kbase +
                                        static_cast<std::size_t>(RegionStart[1] + jj) * gd0 +
                                        static_cast<std::size_t>(RegionStart[0]);
                for (int ii = 0; ii < RegionDim[0]; ++ii) {
                  const std::size_t pidx = row + static_cast<std::size_t>(ii);
                  dst[out_off++] = enzo::prolong::eval_temporal_parent_cell(
                      pold[pidx], pnew[pidx], use_b_slopes ? ps0_f[pidx] : Real(0.0),
                      use_b_slopes ? ps1_f[pidx] : Real(0.0), use_b_slopes, BlendCoef1, BlendCoef2,
                      is_pos);
                }
              }
            }
          } else {
            FORTRAN_NAME(copy3d)(BaryonField[field], &buffer[index], GridDimension,
                                 GridDimension + 1, GridDimension + 2, RegionDim, RegionDim + 1,
                                 RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
                                 RegionStart + 1, RegionStart + 2);
          }
          index += RegionSize;
        }

      // Send the observed cost for load balancing
      if (NewOrOld == NEW_ONLY && SendField == ALL_FIELDS) {
        for (i = 0; i < MAX_COMPUTE_TIMERS; i++) {
          buffer[index++] = this->ObservedCost[i];
          buffer[index++] = this->EstimatedCost[i];
        }
      }
    }

    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
      // Pack each requested baryon field, optionally pre-blending with cubic Hermite slopes.
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          FORTRAN_NAME(copy3d)(OldBaryonField[field], &buffer[index], GridDimension,
                               GridDimension + 1, GridDimension + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }

    if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        const bool use_m_slopes = do_preblend && this->HasValidDenseMagSlopes() &&
                                  BlendCoef1 > Real(0.0) && BlendCoef2 > Real(0.0);
        const Real th = BlendCoef2;
        const Real th2 = th * th;
        const Real th3 = th2 * th;
        const Real h00 = Real(1.0) - Real(3.0) * th2 + Real(2.0) * th3;
        const Real h01 = Real(3.0) * th2 - Real(2.0) * th3;
        const Real h10 = th - Real(2.0) * th2 + th3;
        const Real h11 = -th2 + th3;
        for (field = 0; field < 3; field++) {
          if (do_preblend && OldMagneticField[field] != NULL && MagneticField[field] != NULL) {
            const Real *pold = OldMagneticField[field];
            const Real *pnew = MagneticField[field];
            const Real *ms0 = use_m_slopes ? this->GetDenseMagSlope0Host(field) : nullptr;
            const Real *ms1 = use_m_slopes ? this->GetDenseMagSlope1Host(field) : nullptr;
            const bool field_has_ms = use_m_slopes && (ms0 != nullptr) && (ms1 != nullptr);
            const std::size_t md0 = static_cast<std::size_t>(MagneticDims[field][0]);
            const std::size_t mplane = md0 * static_cast<std::size_t>(MagneticDims[field][1]);
            Real *dst = &buffer[index];
            std::size_t out_off = 0;
            for (int kk = 0; kk < MHDRegionDim[field][2]; ++kk) {
              const std::size_t kbase = static_cast<std::size_t>(RegionStart[2] + kk) * mplane;
              for (int jj = 0; jj < MHDRegionDim[field][1]; ++jj) {
                const std::size_t row = kbase +
                                        static_cast<std::size_t>(RegionStart[1] + jj) * md0 +
                                        static_cast<std::size_t>(RegionStart[0]);
                for (int ii = 0; ii < MHDRegionDim[field][0]; ++ii) {
                  const std::size_t pidx = row + static_cast<std::size_t>(ii);
                  // Un-limited linear cubic Hermite preserves discrete div(B) = 0 identically.
                  dst[out_off++] = field_has_ms
                                       ? (h00 * pold[pidx] + h01 * pnew[pidx] + h10 * ms0[pidx] +
                                          h11 * ms1[pidx])
                                       : (BlendCoef1 * pold[pidx] + BlendCoef2 * pnew[pidx]);
                }
              }
            }
          } else {
            FORTRAN_NAME(copy3d)(MagneticField[field], &buffer[index], &MagneticDims[field][0],
                                 &MagneticDims[field][1], &MagneticDims[field][2],
                                 &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                                 &MHDRegionDim[field][2], Zero, Zero + 1, Zero + 2, RegionStart,
                                 RegionStart + 1, RegionStart + 2);
          }
          index += MHDRegionSize[field];
        }
      }

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        for (field = 0; field < 3; field++) {
          FORTRAN_NAME(copy3d)(OldMagneticField[field], &buffer[index], &MagneticDims[field][0],
                               &MagneticDims[field][1], &MagneticDims[field][2],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += MHDRegionSize[field];
        }
      }  //new and old or old only
    }  // if(UseMHDCT && SendField == ALL_FIELDS)

    // Gravity and potential slabs: GravitatingMassFieldParticles uses its own
    // dimension triple, whereas GravitatingMassField and PotentialField share
    // GravitatingMassFieldDimension.
    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES)
      FORTRAN_NAME(copy3d)(
          GravitatingMassFieldParticles, buffer, GravitatingMassFieldParticlesDimension,
          GravitatingMassFieldParticlesDimension + 1, GravitatingMassFieldParticlesDimension + 2,
          RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
          RegionStart + 1, RegionStart + 2);

    if (SendField == GRAVITATING_MASS_FIELD)
      FORTRAN_NAME(copy3d)(GravitatingMassField, buffer, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2,
                           RegionStart, RegionStart + 1, RegionStart + 2);

    if (SendField == POTENTIAL_FIELD)
      FORTRAN_NAME(copy3d)(PotentialField, buffer, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2,
                           RegionStart, RegionStart + 1, RegionStart + 2);

    // Acceleration pack: OldAccelerationField falls back to AccelerationField
    // when NULL (failing only if both are NULL for an active axis).
    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (dim = 0; dim < GridRank; dim++) {
          if (AccelerationField[dim] == NULL) {
            ENZO_VFAIL("CommunicationSendRegion: AccelerationField[{}] is NULL.\n", dim)
          }
          FORTRAN_NAME(copy3d)(AccelerationField[dim], &buffer[index], GridDimension,
                               GridDimension + 1, GridDimension + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }
      }
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        for (dim = 0; dim < GridRank; dim++) {
          Real *old_acc = (OldAccelerationField[dim] != NULL) ? OldAccelerationField[dim]
                                                              : AccelerationField[dim];
          if (old_acc == NULL) {
            ENZO_VFAIL("CommunicationSendRegion: OldAccelerationField[{}] is NULL.\n", dim)
          }
          FORTRAN_NAME(copy3d)(old_acc, &buffer[index], GridDimension, GridDimension + 1,
                               GridDimension + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero,
                               Zero + 1, Zero + 2, RegionStart, RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }
      }
    }
  }

  // Step 4: Cross-rank transfer via MPI_SENDREGION_TAG (no-op on same rank).

  if (ProcessorNumber != ToProcessor) {
#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif

    /* Send the data if on send processor, but leave buffer until the data
       has been transfered out. */

    if (MyProcessorNumber == ProcessorNumber) {
#ifdef MPI_INSTRUMENTATION
      if (traceMPI)
        enzo::print(tracePtr, "CSR Sending {} floats from {} to {}\n", TransferSize,
                    MyProcessorNumber, ToProcessor);
#endif
      CommunicationBufferedSend(buffer, TransferSize, DataType, ToProcessor, MPI_SENDREGION_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);
    }

    if (MyProcessorNumber == ToProcessor) {
      /* Post the receive message without waiting for the message to
         be received.  When the data arrives, this will be called again
         in (the real) receive mode. */

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, TransferSize, DataType, ProcessorNumber, MPI_SENDREGION_TAG,
                  MPI_COMM_WORLD, &req);
        enzo::mpi::ExchangeContext::global().commit_staged_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), CommunicationReceiveCurrentDependsOn);
      }

    }  // ENDIF ToProcessor

#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[5] += endtime - starttime;
    counter[5]++;
    timer[6] += double(TransferSize);
    RecvComm += endtime - starttime;
    CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

  }  // ENDIF different processors

  // Step 5: Unpack into ToGrid on destination (SEND_RECEIVE, RECEIVE, or local SEND).

  if (MyProcessorNumber == ToProcessor &&
      (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
       CommunicationDirection == COMMUNICATION_RECEIVE ||
       (CommunicationDirection == COMMUNICATION_SEND && ProcessorNumber == ToProcessor))) {
    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          ToGrid->FreeBaryonFieldSlot(field);
          ToGrid->BaryonField[field] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->BaryonField[field], RegionDim, RegionDim + 1,
                               RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero,
                               Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }

      if (NewOrOld == NEW_ONLY && SendField == ALL_FIELDS) {
        for (i = 0; i < MAX_COMPUTE_TIMERS; i++) {
          ToGrid->ObservedCost[i] = buffer[index++];
          ToGrid->EstimatedCost[i] = buffer[index++];
        }
      }
    }

    // Old-time baryon unpack mirrors the slot-replacement path without timers.
    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
      // Pack each requested baryon field, optionally pre-blending with cubic Hermite slopes.
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          ToGrid->FreeOldBaryonFieldSlot(field);
          ToGrid->OldBaryonField[field] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldBaryonField[field], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }

    if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
      // Face-centered MHD-CT unpack uses staggered MHDRegionSize[field] buffers.
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (field = 0; field < 3; field++) {
          ToGrid->FreeMagneticFieldSlot(field);
          ToGrid->MagneticField[field] = new Real[MHDRegionSize[field]];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->MagneticField[field],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], &MHDRegionDim[field][0],
                               &MHDRegionDim[field][1], &MHDRegionDim[field][2], Zero, Zero + 1,
                               Zero + 2, Zero, Zero + 1, Zero + 2);
          index += MHDRegionSize[field];
        }
      }

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        for (field = 0; field < 3; field++) {
          // Legacy quirk: checks source OldMagneticField rather than ToGrid's.
          if (OldMagneticField[field] != NULL)
            enzo::print(stderr, "Warning: CommSendRegion: OldMagneticField != NULL");
          ToGrid->FreeOldMagneticFieldSlot(field);
          ToGrid->OldMagneticField[field] = new Real[MHDRegionSize[field]];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldMagneticField[field],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], &MHDRegionDim[field][0],
                               &MHDRegionDim[field][1], &MHDRegionDim[field][2], Zero, Zero + 1,
                               Zero + 2, Zero, Zero + 1, Zero + 2);
          index += MHDRegionSize[field];
        }
    }  // if( UseMHDCT && SendField == ALL_FIELDS )

    // Gravity and potential slabs: GravitatingMassFieldParticles uses its own
    // dimension triple, whereas GravitatingMassField and PotentialField share
    // GravitatingMassFieldDimension.
    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES) {
      ToGrid->ReleaseGravMassParticlesSlab();
      ToGrid->GravitatingMassFieldParticles = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->GravitatingMassFieldParticles, RegionDim, RegionDim + 1,
                           RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1,
                           Zero + 2, Zero, Zero + 1, Zero + 2);
    }

    if (SendField == GRAVITATING_MASS_FIELD) {
      ToGrid->ReleaseGravMassSlab();
      ToGrid->GravitatingMassField = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->GravitatingMassField, RegionDim, RegionDim + 1,
                           RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1,
                           Zero + 2, Zero, Zero + 1, Zero + 2);
    }

    if (SendField == POTENTIAL_FIELD) {
      ToGrid->ReleasePotentialSlab();
      ToGrid->PotentialField = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->PotentialField, RegionDim, RegionDim + 1, RegionDim + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero,
                           Zero + 1, Zero + 2);
    }

    // Acceleration unpack releases ToGrid's device-tracked accel slabs once
    // per time level before allocating GridRank arrays of length RegionSize.
    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        ToGrid->ReleaseAccelSlab();
        for (dim = 0; dim < GridRank; dim++) {
          ToGrid->AccelerationField[dim] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->AccelerationField[dim], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }
      }
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        ToGrid->ReleaseOldAccelSlab();
        for (dim = 0; dim < GridRank; dim++) {
          ToGrid->OldAccelerationField[dim] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldAccelerationField[dim], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }
      }
    }

    /* Only delete the buffer if we're in receive mode (in send mode
       it will be deleted by CommunicationBufferedSend and if we're in
       post-receive mode then it will be deleted when we get to
       receive-mode). */

    if (CommunicationDirection != COMMUNICATION_RECEIVE) {
      delete[] buffer;
    }

  }  // ENDIF unpack

#endif /* USE_MPI */

  return SUCCESS;
}
