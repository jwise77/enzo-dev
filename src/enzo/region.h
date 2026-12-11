/* Region structure used for Parallel FFT */

#ifndef REGION_DEFINED__
#define REGION_DEFINED__

struct region {
  Eint StartIndex[MAX_DIMENSION];
  Eint RegionDim[MAX_DIMENSION];
  Eint Processor;
  Real *Data;
};

/*
struct commSndRcv {
 struct region *Sends, *Receives;
 int sends, receives, SendSize, ReceiveSize;
} *cSndRcv;
*/

struct commSndRcv {
  struct region *Sends, *Receives;
  Eint sends, receives, SendSize, ReceiveSize;
};

/* int first_pass = 0; */

#endif
