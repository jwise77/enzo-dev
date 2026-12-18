/***********************************************************************
/
/  PROTO SUBGRID CLASS
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifndef PROTO_SUBGRID_DEFINED__
#define PROTO_SUBGRID_DEFINED__

namespace enzo::level {
struct LevelPipeline;
}

class ProtoSubgrid {
  friend struct enzo::level::LevelPipeline;

 private:
  Eint GridRank;
  Eint GridDimension[MAX_DIMENSION];

  Eint Level;

  FLOAT GridLeftEdge[MAX_DIMENSION];
  FLOAT GridRightEdge[MAX_DIMENSION];

  Eint StartIndex[MAX_DIMENSION];
  Eint EndIndex[MAX_DIMENSION];

  Eint NumberFlagged;

  Eint *GridFlaggingField;
  Eint *Signature[MAX_DIMENSION];

 public:
  ProtoSubgrid();
  ~ProtoSubgrid();

  Eint AcceptableSubgrid();
  Eint ReturnNthLongestDimension(Eint n);
  Eint ComputeSignature(Eint dim);
  Eint FindGridsByZeroSignature(Eint dim, Eint &NumberOfNewGrids,
                                Eint GridEnds[MAX_NUMBER_OF_SUBGRIDS][2]);
  Eint CopyToNewSubgrid(Eint dim, Eint GridStart, Eint GridEnd, ProtoSubgrid *NewGrid);
  Eint ComputeSecondDerivative(Eint dim, Eint &ZeroCrossStrength, Eint GridEnds[2][2]);
  Eint LargeAxisRatioCheck(Eint &dim, Eint GridEnds[MAX_DIMENSION * 2][2], Real CriticalRatio);
  Eint CopyFlaggedZonesFromGrid(grid *Grid);
  Eint ShrinkToMinimumSize();
  Eint CleanUp();

  Eint ReturnGridRank() { return GridRank; };
  Eint *ReturnGridDimension() { return GridDimension; };
  FLOAT *ReturnGridLeftEdge() { return GridLeftEdge; };
  FLOAT *ReturnGridRightEdge() { return GridRightEdge; };

  /* Return, set level */

  void SetLevel(Eint level) { Level = level; };
  Eint GetLevel(void) { return Level; };
};

#endif
