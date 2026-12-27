#ifndef __GROUP_PHOTON_LIST_H
#define __GROUP_PHOTON_LIST_H

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdint>

#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "PhotonPackage.h"

struct PhotonBuffer {
  enzo::Coord SourcePosition[3];
  enzo::Coord CurrentTime;
  enzo::Coord EmissionTimeInterval;
  enzo::Coord EmissionTime;
  enzo::Coord Radius;
  double CrossSection;
  enzo::Real Photons;
  enzo::Real Energy;
  enzo::Real ColumnDensity;
  enzo::Real SourcePositionDiff;
  std::int64_t ipix;
  std::int32_t SuperSourceID;
  std::int16_t Type;
  std::int16_t level;

  // Flatten an AoS PhotonRaySlot into this MPI-serializable PhotonBuffer,
  // converting Type/level to 16-bit integers and packing SourcePosition[3]. Transient
  // GridFlatID is intentionally omitted because grid indices are rank-local.
  inline void pack_from(const PhotonRaySlot &ray) noexcept {
    Photons = ray.Photons;
    Type = static_cast<std::int16_t>(ray.Type);
    Energy = ray.Energy;
    ColumnDensity = ray.ColumnDensity;
    CrossSection = ray.CrossSection;
    EmissionTimeInterval = ray.EmissionTimeInterval;
    EmissionTime = ray.EmissionTime;
    CurrentTime = ray.CurrentTime;
    Radius = ray.Radius;
    ipix = ray.ipix;
    level = static_cast<std::int16_t>(ray.level);
    SourcePosition[0] = ray.SourcePositionX;
    SourcePosition[1] = ray.SourcePositionY;
    SourcePosition[2] = ray.SourcePositionZ;
    SourcePositionDiff = ray.SourcePositionDiff;
    SuperSourceID = ray.SuperSourceID;
  }

  inline void pack_from(const PhotonSoAConstView &v, std::size_t idx) noexcept {
    PhotonRaySlot ray;
    ray.load(v, idx);
    pack_from(ray);
  }

  // Restore a PhotonRaySlot from this PhotonBuffer after reception or queue
  // transfer. Clears SuperSourceID to -1 when keep_supersource is false
  // (e.g., cross-rank transfers where super-source leaf IDs are rank-local)
  // and assigns the destination grid_flat_id (default -1). Host-only helper.
  inline void unpack_to(PhotonRaySlot &slot, bool keep_supersource,
                        std::int32_t grid_flat_id = -1) const noexcept {
    slot.Photons = Photons;
    slot.Type = static_cast<std::int32_t>(Type);
    slot.Energy = Energy;
    slot.ColumnDensity = ColumnDensity;
    slot.CrossSection = CrossSection;
    slot.EmissionTimeInterval = EmissionTimeInterval;
    slot.EmissionTime = EmissionTime;
    slot.CurrentTime = CurrentTime;
    slot.Radius = Radius;
    slot.ipix = ipix;
    slot.level = static_cast<std::int32_t>(level);
    slot.SourcePositionX = SourcePosition[0];
    slot.SourcePositionY = SourcePosition[1];
    slot.SourcePositionZ = SourcePosition[2];
    slot.SourcePositionDiff = SourcePositionDiff;
    slot.SuperSourceID = keep_supersource ? SuperSourceID : -1;
    slot.GridFlatID = grid_flat_id;
  }

  inline void unpack_to(const PhotonSoAView &dv, std::size_t out, bool keep_supersource,
                        std::int32_t grid_flat_id = -1) const noexcept {
    PhotonRaySlot slot;
    unpack_to(slot, keep_supersource, grid_flat_id);
    slot.store(dv, out);
  }
};

struct GroupPhotonList {
  PhotonBuffer buffer;
  std::int32_t ToGrid;
  std::int16_t ToLevel;
  char PausedPhoton;
};

struct RemotePhotonPacket {
  int ToProcessor;
  GroupPhotonList pkt;
};

#ifdef USE_MPI
#include "mpi/EnzoMpi.h"

namespace enzo_rt {

template <typename PacketT>
inline MPI_Datatype MpiPacketType() {
  return enzo::mpi::contiguous_type<PacketT>();
}

}  // namespace enzo_rt
#endif

#endif /* __GROUP_PHOTON_LIST_H */
