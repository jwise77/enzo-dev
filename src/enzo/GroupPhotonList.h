struct PhotonBuffer {
  Real		Photons;
  int		Type;
  Real		Energy;                   
  Real		ColumnDensity;
  double	CrossSection;
  FLOAT		EmissionTimeInterval;
  FLOAT		EmissionTime;
  FLOAT		CurrentTime;
  FLOAT		Radius;
  long		ipix;
  int		level;
  FLOAT		SourcePosition[3];
  Real		SourcePositionDiff;
  int		SuperSourceID;
};

struct GroupPhotonList {
  char PausedPhoton;
  int ToLevel;
  int ToGrid;
  //  int FromLevel;
  //  int FromGrid;
  PhotonBuffer buffer;
};

