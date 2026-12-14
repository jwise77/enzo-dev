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
  enzo::Real Photons;
  enzo::Int Type;
  enzo::Real Energy;
  enzo::Real ColumnDensity;
  double CrossSection;
  enzo::Coord EmissionTimeInterval;
  enzo::Coord EmissionTime;
  enzo::Coord CurrentTime;
  enzo::Coord Radius;
  std::int64_t ipix;
  std::int32_t level;
  enzo::Coord SourcePosition[3];
  enzo::Real SourcePositionDiff;
  std::int32_t SuperSourceID;

  inline void pack_from(const PhotonRaySlot &ray) noexcept {
    Photons = ray.Photons;
    Type = static_cast<enzo::Int>(ray.Type);
    Energy = ray.Energy;
    ColumnDensity = ray.ColumnDensity;
    CrossSection = ray.CrossSection;
    EmissionTimeInterval = ray.EmissionTimeInterval;
    EmissionTime = ray.EmissionTime;
    CurrentTime = ray.CurrentTime;
    Radius = ray.Radius;
    ipix = ray.ipix;
    level = ray.level;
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
    slot.level = level;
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
  char PausedPhoton;
  enzo::Int ToLevel;
  enzo::Int ToGrid;
  PhotonBuffer buffer;
};

struct RemotePhotonPacket {
  enzo::Int ToProcessor;
  GroupPhotonList pkt;
};

#ifdef USE_MPI
namespace enzo_rt {

template <typename PacketT>
inline MPI_Datatype MpiPacketType() {
  static MPI_Datatype dtype = []() {
    MPI_Datatype dt;
    MPI_Type_contiguous(enzo::mpi_count(sizeof(PacketT)), enzo::mpi_type<char>(), &dt);
    MPI_Type_commit(&dt);
    return dt;
  }();
  return dtype;
}

}  // namespace enzo_rt
#endif

#endif /* __GROUP_PHOTON_LIST_H */
