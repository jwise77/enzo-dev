/***********************************************************************
/
/  GRID CLASS (MARK SUBGRID)
/
/  written by: Tom Abel
/  date:       August 2004
/  modified1:  John Wise, May, 2010 -- modified the subgrid version to
/              accept parent grids on different processors.  Must use
/              grid IDs instead of grid pointers.
/
/  PURPOSE:
/
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif
#include <algorithm>
#include <cstdint>
#include <stdlib.h>
#include <stdio.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoLevelPipeline.h"
#include "EnzoMpiTags.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "communication.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"

#define LEVEL_BIT_OFFSET 24

/* function prototypes */

#ifdef USE_MPI
#endif /* USE_MPI */

int grid::SetSubgridMarkerFromParent(grid *Parent, int level) {
  /* Return if this grid is not on this processor. */

  if (this->CommunicationMethodShouldExit(Parent))
    return SUCCESS;

  /* declarations */

  int i, j, k, dim, index, pindex;
  int pi, pj, pk;
  int GZStart[MAX_DIMENSION], GZEnd[MAX_DIMENSION];
  int ParentStart[MAX_DIMENSION], CellOffset[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION];

  /* check if the field has been allocated.  It should have been
     earlier! */

  if (MyProcessorNumber == ProcessorNumber)
    if (SubgridMarker == NULL)
      ENZO_VFAIL("SubgridMarker not allocated! level={}", level)
  if (MyProcessorNumber == Parent->ProcessorNumber)
    if (Parent->SubgridMarker == NULL)
      ENZO_VFAIL("Parent SubgridMarker not allocated! level={}", level)

  /* Calculate where the grid (including ghost zones) lies in the
     parent grid */

  Parent->ComputeRefinementFactors(this, Refinement);
  for (dim = 0; dim < GridRank; dim++) {
    ParentStart[dim] =
        int((CellLeftEdge[dim][0] - Parent->CellLeftEdge[dim][0]) / Parent->CellWidth[dim][0]);
    CellOffset[dim] = enzo::nint(
        (CellLeftEdge[dim][0] - Parent->CellLeftEdge[dim][ParentStart[dim]]) / CellWidth[dim][0]);
  }
  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentStart[dim] = 1;
    CellOffset[dim] = 1;
  }

  /* If the parent grid is on the same processor, we can copy the
     SubgridMarker pointer directly.  Make sure not to overwrite any
     pre-existing pointers that were set from the siblings. */

  if (ProcessorNumber == Parent->ProcessorNumber) {
    const int d0 = GridDimension[0];
    const int d1 = GridDimension[1];
    const int d2 = GridDimension[2];
    const int gs0 = GridStartIndex[0];
    const int ge0 = GridEndIndex[0];
    const int gs1 = GridStartIndex[1];
    const int ge1 = GridEndIndex[1];
    const int gs2 = GridStartIndex[2];
    const int ge2 = GridEndIndex[2];
    const int pd0 = Parent->GridDimension[0];
    const int pd1 = Parent->GridDimension[1];
    grid *const *const p_sm = Parent->SubgridMarker;

    // Fast path for standard 3D RefineBy=2 non-negative offsets: partition the 6 ghost slabs
    // into disjoint regions (no duplicate edge/corner writes) and replace integer divisions
    // with bitshifts plus hoisted parent row pointers.
    if (GridRank == 3 && Refinement[0] == 2 && Refinement[1] == 2 && Refinement[2] == 2 &&
        CellOffset[0] >= 0 && CellOffset[1] >= 0 && CellOffset[2] >= 0) {
      const int ps0 = ParentStart[0];
      const int ps1 = ParentStart[1];
      const int ps2 = ParentStart[2];
      const int co0 = CellOffset[0];
      const int co1 = CellOffset[1];
      const int co2 = CellOffset[2];
      auto fill_slab = [&](int x0, int x1, int y0, int y1, int z0, int z1) noexcept {
        for (int kk = z0; kk <= z1; ++kk) {
          const int pk_base = (ps2 + ((kk + co2) >> 1)) * pd1;
          for (int jj = y0; jj <= y1; ++jj) {
            const grid *const *const p_row = p_sm + (pk_base + ps1 + ((jj + co1) >> 1)) * pd0 + ps0;
            grid **const dst = SubgridMarker + (kk * d1 + jj) * d0;
            for (int ii = x0; ii <= x1; ++ii) {
              dst[ii] = const_cast<grid *>(p_row[(ii + co0) >> 1]);
            }
          }
        }
      };
      // X faces cover all Y and Z.
      fill_slab(0, gs0 - 1, 0, d1 - 1, 0, d2 - 1);
      fill_slab(ge0 + 1, d0 - 1, 0, d1 - 1, 0, d2 - 1);
      // Y faces cover interior X and all Z.
      fill_slab(gs0, ge0, 0, gs1 - 1, 0, d2 - 1);
      fill_slab(gs0, ge0, ge1 + 1, d1 - 1, 0, d2 - 1);
      // Z faces cover interior X and interior Y.
      fill_slab(gs0, ge0, gs1, ge1, 0, gs2 - 1);
      fill_slab(gs0, ge0, gs1, ge1, ge2 + 1, d2 - 1);
    } else {
      for (dim = 0; dim < 3; dim++) {
        // Left face
        for (i = 0; i < 3; i++) {
          GZStart[i] = 0;
          GZEnd[i] = (i == dim) ? GridStartIndex[i] - 1 : GridDimension[i] - 1;
        }

        for (k = GZStart[2]; k <= GZEnd[2]; k++) {
          pk = ParentStart[2] + (k + CellOffset[2]) / Refinement[2];
          for (j = GZStart[1]; j <= GZEnd[1]; j++) {
            pj = ParentStart[1] + (j + CellOffset[1]) / Refinement[1];
            index = (k * d1 + j) * d0 + GZStart[0];
            for (i = GZStart[0]; i <= GZEnd[0]; i++, index++) {
              pi = ParentStart[0] + (i + CellOffset[0]) / Refinement[0];
              pindex = pi + pd0 * (pj + pk * pd1);
              SubgridMarker[index] = p_sm[pindex];
            }
          }
        }

        // Right face
        for (i = 0; i < 3; i++) {
          GZStart[i] = (i == dim) ? GridEndIndex[i] + 1 : 0;
          GZEnd[i] = GridDimension[i] - 1;
        }

        for (k = GZStart[2]; k <= GZEnd[2]; k++) {
          pk = ParentStart[2] + (k + CellOffset[2]) / Refinement[2];
          for (j = GZStart[1]; j <= GZEnd[1]; j++) {
            pj = ParentStart[1] + (j + CellOffset[1]) / Refinement[1];
            index = (k * d1 + j) * d0 + GZStart[0];
            for (i = GZStart[0]; i <= GZEnd[0]; i++, index++) {
              pi = ParentStart[0] + (i + CellOffset[0]) / Refinement[0];
              pindex = pi + pd0 * (pj + pk * pd1);
              SubgridMarker[index] = p_sm[pindex];
            }
          }
        }

      }  // ENDFOR dim
    }

  }  // ENDIF same processor
#ifdef USE_MPI
  // Different processors
  else {
    int gzsize, buffer_index, marker_level, MarkerRefinement;
    std::int32_t *buffer = NULL;
    grid *marker = NULL;

    // Calculate sizes of the ghost zones including overlap next to
    // the edges
    int dim1, dim2;
    for (dim = 0, gzsize = 0; dim < GridRank; dim++) {
      dim1 = (dim + 1) % 3;
      dim2 = (dim + 2) % 3;
      gzsize += 2 * GridStartIndex[dim] * GridDimension[dim1] * GridDimension[dim2];
    }

    if (CommunicationDirection == COMMUNICATION_RECEIVE)
      buffer = (std::int32_t *)enzo::mpi::ExchangeContext::current_receive_buffer();
    else
      buffer = new std::int32_t[gzsize];

    /* Copy grid IDs and levels to buffer on Parent processor.  IDs
       and levels are packed together in one integer with the level in
       the last 7 bits of the integer.  In future for simulations with
       more than 16M grids on a level, we should go to a 64-bit
       integer. */

    if (MyProcessorNumber == Parent->ProcessorNumber) {
      for (i = 0; i < gzsize; i++)
        buffer[i] = 0;

      buffer_index = 0;
      for (dim = 0; dim < 3; dim++) {
        // Left face
        for (i = 0; i < 3; i++) {
          GZStart[i] = 0;
          GZEnd[i] = (i == dim) ? GridStartIndex[i] - 1 : GridDimension[i] - 1;
        }

        for (k = GZStart[2]; k <= GZEnd[2]; k++) {
          pk = ParentStart[2] + (k + CellOffset[2]) / Refinement[2];
          for (j = GZStart[1]; j <= GZEnd[1]; j++) {
            pj = ParentStart[1] + (j + CellOffset[1]) / Refinement[1];
            for (i = GZStart[0]; i <= GZEnd[0]; i++, buffer_index++) {
              pi = ParentStart[0] + (i + CellOffset[0]) / Refinement[0];
              pindex = pi + Parent->GridDimension[0] * (pj + pk * Parent->GridDimension[1]);
              marker = Parent->SubgridMarker[pindex];
              if (marker != NULL) {
                buffer[buffer_index] = marker->GetGridID();

                // Determine the level of the grid pointed to by the
                // subgrid marker
                MarkerRefinement =
                    enzo::nint(Parent->SubgridMarker[pindex]->CellWidth[0][0] / CellWidth[0][0]);
                marker_level = level;
                while (MarkerRefinement > 1) {
                  MarkerRefinement /= RefineBy;
                  marker_level--;
                }
                buffer[buffer_index] |= (marker_level << LEVEL_BIT_OFFSET);
              } else {
                buffer[buffer_index] = INT_UNDEFINED;
              }
            }
          }
        }

        // Right face
        for (i = 0; i < 3; i++) {
          GZStart[i] = (i == dim) ? GridEndIndex[i] + 1 : 0;
          GZEnd[i] = GridDimension[i] - 1;
        }

        for (k = GZStart[2]; k <= GZEnd[2]; k++) {
          pk = ParentStart[2] + (k + CellOffset[2]) / Refinement[2];
          for (j = GZStart[1]; j <= GZEnd[1]; j++) {
            pj = ParentStart[1] + (j + CellOffset[1]) / Refinement[1];
            for (i = GZStart[0]; i <= GZEnd[0]; i++, buffer_index++) {
              pi = ParentStart[0] + (i + CellOffset[0]) / Refinement[0];
              pindex = pi + Parent->GridDimension[0] * (pj + pk * Parent->GridDimension[1]);
              marker = Parent->SubgridMarker[pindex];
              if (marker != NULL) {
                buffer[buffer_index] = marker->GetGridID();

                // Determine the level of the grid pointed to by the
                // subgrid marker
                MarkerRefinement = enzo::nint(marker->CellWidth[0][0] / CellWidth[0][0]);
                marker_level = level;
                while (MarkerRefinement > 1) {
                  MarkerRefinement /= RefineBy;
                  marker_level--;
                }
                buffer[buffer_index] |= (marker_level << LEVEL_BIT_OFFSET);
              } else {
                buffer[buffer_index] = INT_UNDEFINED;
              }
            }
          }
        }

      }  // ENDFOR dim

      /* Send the buffer */

      //      printf("P%" ISYM ": Send %" ISYM " Subgrid markers from grid %" ISYM ":%" ISYM " to %" ISYM ":%" ISYM "\n",
      //	     MyProcessorNumber, gzsize, level-1, Parent->ID, level, ID);
      CommunicationBufferedSend(buffer, gzsize, MPI_INT, ProcessorNumber, MPI_SENDMARKER_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);

    }  // ENDIF Parent processor

    else if (MyProcessorNumber == ProcessorNumber) {
      /* Post the receive call */

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, gzsize, MPI_INT, Parent->ProcessorNumber, MPI_SENDMARKER_TAG,
                  MPI_COMM_WORLD, &req);
        grid *self = this;
        enzo::mpi::post_grid_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), self, Parent, 19,
            /*parallel_safe=*/false,
            [self, Parent, level](fluxes **[], int[], TopGridData *) -> int {
              return self->SetSubgridMarkerFromParent(Parent, level);
            });
      }  // ENDIF post receive

      /* Process the received data */

      if (CommunicationDirection == COMMUNICATION_RECEIVE) {
        /* Store the buffer in SubgridMarker, as we can't convert them
	   to a grid pointer here because we don't have LevelArray[].
	   Can't pass it without modifying
	   CommunicationReceiveHandler() everywhere */

        //	printf("P%" ISYM ": Processing receive for %" ISYM " Subgrid markers from "
        //	       "grid %d:%d to %d:%d\n",
        //	       MyProcessorNumber, gzsize, level-1, Parent->ID, level, ID);

        buffer_index = 0;
        for (dim = 0; dim < 3; dim++) {
          // Left face
          for (i = 0; i < 3; i++) {
            GZStart[i] = 0;
            GZEnd[i] = (i == dim) ? GridStartIndex[i] - 1 : GridDimension[i] - 1;
          }

          for (k = GZStart[2]; k <= GZEnd[2]; k++)
            for (j = GZStart[1]; j <= GZEnd[1]; j++) {
              index = GRIDINDEX_NOGHOST(GZStart[0], j, k);
              for (i = GZStart[0]; i <= GZEnd[0]; i++, index++, buffer_index++)
                if (buffer[buffer_index] == INT_UNDEFINED)
                  SubgridMarker[index] = NULL;
                else
                  SubgridMarker[index] = (grid *)(long)buffer[buffer_index];
            }  // ENDFOR j

          // Right face
          for (i = 0; i < 3; i++) {
            GZStart[i] = (i == dim) ? GridEndIndex[i] + 1 : 0;
            GZEnd[i] = GridDimension[i] - 1;
          }

          for (k = GZStart[2]; k <= GZEnd[2]; k++)
            for (j = GZStart[1]; j <= GZEnd[1]; j++) {
              index = GRIDINDEX_NOGHOST(GZStart[0], j, k);
              for (i = GZStart[0]; i <= GZEnd[0]; i++, index++, buffer_index++)
                if (buffer[buffer_index] == INT_UNDEFINED)
                  SubgridMarker[index] = NULL;
                else
                  SubgridMarker[index] = (grid *)(long)buffer[buffer_index];
            }  // ENDFOR j

        }  // ENDFOR dim

        // buffer is owned and freed by ExchangeContext after callback completes.

      }  // ENDIF receive

    }  // ENDIF ProcessorNumber

  }  // ENDELSE different processors
#endif /* USE_MPI */

  return SUCCESS;
}

// Exchanges parent-compressed SubgridMarker ghost-face values across MPI ranks
// in one coalesced pass using pre-posted irecv_large and overlapping local
// parent->child copies, then decodes grid pointers directly on the receiver
// (eliminating the multi-pass SubgridMarkerPostParallelGZ host sweep).
bool enzo::level::LevelPipeline::ExchangeSubgridMarkerFromParentLevel(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *NumberOfGrids,
    [[maybe_unused]] const char *UpdateMask, [[maybe_unused]] int level) {
#ifdef USE_MPI
  if (level <= 0 || NumberOfGrids == nullptr || Grids[level] == nullptr) {
    return false;
  }
  const int nlev = NumberOfGrids[level];
  if (nlev <= 0) {
    return true;
  }
  if (Grids[level][0]->GridData->GridRank != 3) {
    return false;
  }

  struct FaceBox {
    int p_lo[3];
    int pn[3];
    int gz_start[3];
    int gz_end[3];
    std::size_t off;
  };
  struct MarkerXferItem {
    grid *child = nullptr;
    grid *parent = nullptr;
    int parent_start[3] = {0, 0, 0};
    int cell_offset[3] = {0, 0, 0};
    int ref[3] = {1, 1, 1};
    FaceBox faces[6]{};
    std::size_t total_elems = 0;
    std::size_t buf_off = 0;
  };

  // Precompute parent-to-child cell alignment and the six compressed parent
  // ghost-shell face boxes for a single parent/child pair.
  auto compute_item = [](grid *child, grid *parent, MarkerXferItem &it) {
    it.child = child;
    it.parent = parent;
    parent->ComputeRefinementFactors(child, it.ref);
    for (int d = 0; d < 3; ++d) {
      it.parent_start[d] =
          int((child->CellLeftEdge[d][0] - parent->CellLeftEdge[d][0]) / parent->CellWidth[d][0]);
      it.cell_offset[d] =
          enzo::nint((child->CellLeftEdge[d][0] - parent->CellLeftEdge[d][it.parent_start[d]]) /
                     child->CellWidth[d][0]);
    }
    std::size_t cur = 0;
    for (int dim = 0; dim < 3; ++dim) {
      for (int side = 0; side < 2; ++side) {
        FaceBox &fb = it.faces[dim * 2 + side];
        for (int d = 0; d < 3; ++d) {
          if (side == 0) {
            fb.gz_start[d] = 0;
            fb.gz_end[d] =
                (d == dim) ? (child->GridStartIndex[d] - 1) : (child->GridDimension[d] - 1);
          } else {
            fb.gz_start[d] = (d == dim) ? (child->GridEndIndex[d] + 1) : 0;
            fb.gz_end[d] = child->GridDimension[d] - 1;
          }
          // Map child ghost-face bounds onto inclusive parent cell ranges.
          if (fb.gz_start[d] > fb.gz_end[d]) {
            fb.p_lo[d] = 0;
            fb.pn[d] = 0;
          } else {
            const int plo = it.parent_start[d] + (fb.gz_start[d] + it.cell_offset[d]) / it.ref[d];
            const int phi = it.parent_start[d] + (fb.gz_end[d] + it.cell_offset[d]) / it.ref[d];
            fb.p_lo[d] = plo;
            fb.pn[d] = phi - plo + 1;
          }
        }
        fb.off = cur;
        cur += static_cast<std::size_t>(fb.pn[0]) * static_cast<std::size_t>(fb.pn[1]) *
               static_cast<std::size_t>(fb.pn[2]);
      }
    }
    it.total_elems = cur;
  };

  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<int> local_same_rank;
  local_same_rank.reserve(static_cast<std::size_t>(nlev));
  std::vector<std::vector<MarkerXferItem>> send_by_peer(static_cast<std::size_t>(nranks));
  std::vector<std::vector<MarkerXferItem>> recv_by_peer(static_cast<std::size_t>(nranks));
  std::vector<int> send_peers;
  std::vector<int> recv_peers;

  // Partition active level grids into same-rank local updates, outbound parent
  // faces, and inbound child faces grouped by peer rank.
  for (int g1 = 0; g1 < nlev; ++g1) {
    if (!UpdateMask[g1]) {
      continue;
    }
    grid *child = Grids[level][g1]->GridData;
    grid *parent = Grids[level][g1]->ParentGrid->GridData;
    const int gp = child->ProcessorNumber;
    const int pp = parent->ProcessorNumber;
    if (gp == pp) {
      if (gp == MyProcessorNumber) {
        local_same_rank.push_back(g1);
      }
    } else if (pp == MyProcessorNumber) {
      if (parent->SubgridMarker == NULL) {
        ENZO_VFAIL("Parent SubgridMarker not allocated! level={}", level);
      }
      auto &vec = send_by_peer[static_cast<std::size_t>(gp)];
      if (vec.empty()) {
        send_peers.push_back(gp);
      }
      MarkerXferItem it;
      compute_item(child, parent, it);
      vec.push_back(it);
    } else if (gp == MyProcessorNumber) {
      if (child->SubgridMarker == NULL) {
        ENZO_VFAIL("SubgridMarker not allocated! level={}", level);
      }
      auto &vec = recv_by_peer[static_cast<std::size_t>(pp)];
      if (vec.empty()) {
        recv_peers.push_back(pp);
      }
      MarkerXferItem it;
      compute_item(child, parent, it);
      vec.push_back(it);
    }
  }

  // Sort peer lists deterministically and lay out contiguous per-peer send and
  // receive spans in flat staging buffers before posting non-blocking receives.
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };
  std::vector<PeerSpan> send_spans;
  std::vector<MarkerXferItem> send_items;
  std::size_t total_send = 0;
  for (int peer : send_peers) {
    const std::size_t p_off = total_send;
    for (auto &it : send_by_peer[static_cast<std::size_t>(peer)]) {
      it.buf_off = total_send;
      total_send += it.total_elems;
      send_items.push_back(it);
    }
    send_spans.push_back({peer, p_off, total_send - p_off});
  }

  std::vector<PeerSpan> recv_spans;
  std::vector<MarkerXferItem> recv_items;
  std::size_t total_recv = 0;
  for (int peer : recv_peers) {
    const std::size_t p_off = total_recv;
    for (auto &it : recv_by_peer[static_cast<std::size_t>(peer)]) {
      it.buf_off = total_recv;
      total_recv += it.total_elems;
      recv_items.push_back(it);
    }
    recv_spans.push_back({peer, p_off, total_recv - p_off});
  }

  std::vector<std::int32_t> send_buf(total_send);
  std::vector<std::int32_t> recv_buf(total_recv);
  std::vector<MPI_Request> requests;
  requests.reserve(send_spans.size() + recv_spans.size());
  constexpr int kMarkerTag = enzo::mpi::Tag::kSendMarker;
  for (const PeerSpan &rs : recv_spans) {
    enzo::mpi::irecv_large(recv_buf.data() + rs.offset, rs.count, MPI_INT, rs.peer, kMarkerTag,
                           MPI_COMM_WORLD, requests);
  }

  // Parallel pack of unique parent ghost-shell cells into send_buf.
  const int nsend = static_cast<int>(send_items.size());
#ifdef _OPENMP
#pragma omp parallel for if (nsend > 1) schedule(dynamic, 16)
#endif
  for (int idx = 0; idx < nsend; ++idx) {
    const MarkerXferItem &it = send_items[static_cast<std::size_t>(idx)];
    grid *parent = it.parent;
    const int pdim0 = parent->GridDimension[0];
    const int pdim1 = parent->GridDimension[1];
    grid *const *pmarker = parent->SubgridMarker;
    const FLOAT child_dx = it.child->CellWidth[0][0];
    std::int32_t *out_base = send_buf.data() + it.buf_off;

    for (int f = 0; f < 6; ++f) {
      const FaceBox &fb = it.faces[f];
      const int pn0 = fb.pn[0];
      const int pn1 = fb.pn[1];
      const int pn2 = fb.pn[2];
      if (pn0 <= 0 || pn1 <= 0 || pn2 <= 0) {
        continue;
      }
      std::int32_t *out = out_base + fb.off;
      std::size_t out_idx = 0;
      for (int kk = 0; kk < pn2; ++kk) {
        const int pk = fb.p_lo[2] + kk;
        for (int jj = 0; jj < pn1; ++jj) {
          const int pj = fb.p_lo[1] + jj;
          const int pbase = pdim0 * (pj + pk * pdim1) + fb.p_lo[0];
          for (int ii = 0; ii < pn0; ++ii, ++out_idx) {
            // Pack GridID and its hierarchy level (in upper bits) for wire transfer.
            grid *marker = pmarker[pbase + ii];
            if (marker != NULL) {
              std::int32_t packed = marker->GetGridID();
              int mref = enzo::nint(marker->CellWidth[0][0] / child_dx);
              int mlev = level;
              while (mref > 1) {
                mref /= RefineBy;
                mlev--;
              }
              packed |= (mlev << LEVEL_BIT_OFFSET);
              out[out_idx] = packed;
            } else {
              out[out_idx] = INT_UNDEFINED;
            }
          }
        }
      }
    }
  }

  for (const PeerSpan &ss : send_spans) {
    enzo::mpi::isend_large(send_buf.data() + ss.offset, ss.count, MPI_INT, ss.peer, kMarkerTag,
                           MPI_COMM_WORLD, requests);
  }

  // Overlap same-rank parent->child marker copies while MPI messages are in flight.
  const int nloc = static_cast<int>(local_same_rank.size());
  CommunicationDirection = COMMUNICATION_SEND;
  enzo_omp::ParallelExceptionGuard local_exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 16)
#endif
  for (int idx = 0; idx < nloc; ++idx) {
    local_exc_guard.run([&]() -> int {
      const int g1 = local_same_rank[static_cast<std::size_t>(idx)];
      return Grids[level][g1]->GridData->SetSubgridMarkerFromParent(
          Grids[level][g1]->ParentGrid->GridData, level);
    });
  }

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (local_exc_guard.check_or_rethrow() == FAIL) {
    return false;
  }

  // Parallel direct unpack + pointer decode (eliminates SubgridMarkerPostParallelGZ).
  const int nrecv = static_cast<int>(recv_items.size());
  constexpr int kIdMask = (1 << LEVEL_BIT_OFFSET) - 1;
#ifdef _OPENMP
#pragma omp parallel for if (nrecv > 1) schedule(dynamic, 16)
#endif
  for (int idx = 0; idx < nrecv; ++idx) {
    const MarkerXferItem &it = recv_items[static_cast<std::size_t>(idx)];
    grid *child = it.child;
    const int cdim0 = child->GridDimension[0];
    const int cdim1 = child->GridDimension[1];
    grid **cmarker = child->SubgridMarker;
    const std::int32_t *in_base = recv_buf.data() + it.buf_off;

    for (int f = 0; f < 6; ++f) {
      const FaceBox &fb = it.faces[f];
      const int pn0 = fb.pn[0];
      const int pn1 = fb.pn[1];
      const int pn2 = fb.pn[2];
      if (pn0 <= 0 || pn1 <= 0 || pn2 <= 0) {
        continue;
      }
      const std::int32_t *in = in_base + fb.off;
      for (int k = fb.gz_start[2]; k <= fb.gz_end[2]; ++k) {
        const int pk_rel = it.parent_start[2] + (k + it.cell_offset[2]) / it.ref[2] - fb.p_lo[2];
        for (int j = fb.gz_start[1]; j <= fb.gz_end[1]; ++j) {
          const int pj_rel = it.parent_start[1] + (j + it.cell_offset[1]) / it.ref[1] - fb.p_lo[1];
          const int in_row = (pk_rel * pn1 + pj_rel) * pn0;
          int cidx = (k * cdim1 + j) * cdim0 + fb.gz_start[0];
          for (int i = fb.gz_start[0]; i <= fb.gz_end[0]; ++i, ++cidx) {
            // Decode packed (level, grid_id) back into a live hierarchy `grid *`.
            const int pi_rel =
                it.parent_start[0] + (i + it.cell_offset[0]) / it.ref[0] - fb.p_lo[0];
            const std::int32_t packed = in[in_row + pi_rel];
            if (packed == INT_UNDEFINED) {
              cmarker[cidx] = NULL;
            } else {
              const int grid_id = packed & kIdMask;
              const int grid_lvl = packed >> LEVEL_BIT_OFFSET;
              cmarker[cidx] = Grids[grid_lvl][grid_id]->GridData;
            }
          }
        }
      }
    }
  }

  return true;
#else
  return false;
#endif
}
