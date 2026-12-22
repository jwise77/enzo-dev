/* Region structure used for Parallel FFT */

#ifndef REGION_DEFINED__
#define REGION_DEFINED__

struct region {
  int StartIndex[MAX_DIMENSION];
  int RegionDim[MAX_DIMENSION];
  int Processor;
  Real *Data;
};

#endif
