struct PhotonBuffer {
  Real		Photons;
  Eint		Type;
  Real		Energy;                   
  Real		ColumnDensity;
  double	CrossSection;
  FLOAT		EmissionTimeInterval;
  FLOAT		EmissionTime;
  FLOAT		CurrentTime;
  FLOAT		Radius;
  long		ipix;
  Eint		level;
  FLOAT		SourcePosition[3];
  Real		SourcePositionDiff;
  Eint		SuperSourceID;
};

struct GroupPhotonList {
  char PausedPhoton;
  Eint ToLevel;
  Eint ToGrid;
  //  int FromLevel;
  //  int FromGrid;
  PhotonBuffer buffer;
};

