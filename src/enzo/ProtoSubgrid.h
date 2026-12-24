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

#include <array>
#include <vector>

namespace enzo::level {
struct LevelPipeline;
}

class ProtoSubgrid {
  friend struct enzo::level::LevelPipeline;

 private:
  int GridRank;
  int GridDimension[MAX_DIMENSION];

  int Level;

  FLOAT GridLeftEdge[MAX_DIMENSION];
  FLOAT GridRightEdge[MAX_DIMENSION];

  int StartIndex[MAX_DIMENSION];
  int EndIndex[MAX_DIMENSION];

  int NumberFlagged;

  int *GridFlaggingField;
  int *Signature[MAX_DIMENSION];

 public:
  ProtoSubgrid();
  ~ProtoSubgrid();

  int AcceptableSubgrid();
  int ReturnNthLongestDimension(int n);
  int ComputeSignature(int dim);
  int FindGridsByZeroSignature(int dim, int &NumberOfNewGrids,
                               std::vector<std::array<int, 2>> &GridEnds);
  int CopyToNewSubgrid(int dim, int GridStart, int GridEnd, ProtoSubgrid *NewGrid);
  int ComputeSecondDerivative(int dim, int &ZeroCrossStrength, int GridEnds[2][2]);
  int LargeAxisRatioCheck(int &dim, int GridEnds[MAX_DIMENSION * 2][2], Real CriticalRatio);
  int CopyFlaggedZonesFromGrid(grid *Grid);
  int ShrinkToMinimumSize();
  int CleanUp();

  int ReturnGridRank() { return GridRank; };
  int *ReturnGridDimension() { return GridDimension; };
  FLOAT *ReturnGridLeftEdge() { return GridLeftEdge; };
  FLOAT *ReturnGridRightEdge() { return GridRightEdge; };

  /* Return, set level */

  void SetLevel(int level) { Level = level; };
  int GetLevel(void) { return Level; };
};

#endif
