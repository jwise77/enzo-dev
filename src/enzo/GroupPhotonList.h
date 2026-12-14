#ifndef __GROUP_PHOTON_LIST_H
#define __GROUP_PHOTON_LIST_H

#include <cstdint>

struct PhotonBuffer {
  Real Photons;
  Eint Type;
  Real Energy;
  Real ColumnDensity;
  double CrossSection;
  FLOAT EmissionTimeInterval;
  FLOAT EmissionTime;
  FLOAT CurrentTime;
  FLOAT Radius;
  std::int64_t ipix;
  std::int32_t level;
  FLOAT SourcePosition[3];
  Real SourcePositionDiff;
  std::int32_t SuperSourceID;
};

struct GroupPhotonList {
  char PausedPhoton;
  Eint ToLevel;
  Eint ToGrid;
  PhotonBuffer buffer;
};

struct RemotePhotonPacket {
  Eint ToProcessor;
  GroupPhotonList pkt;
};

#endif /* __GROUP_PHOTON_LIST_H */
