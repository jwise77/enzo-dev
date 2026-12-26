#include <stdlib.h>
#include <string.h>
#include <hdf5.h>
#include <map>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "AnalysisBaseClass.h"
#include "phys_constants.h"

std::map<HierarchyEntry *, int> OriginalGridID;
std::map<HierarchyEntry *, int> OriginalTaskID;

void my_exit(int exit_status);

void FlagLevel(HierarchyEntry *Grid, HierarchyEntry ***GridArray, int *dx, Real cell_width);

// Construct an analysis driver over `topgrid` up to `level` (or
// `MaximumRefinementLevel` if `level < 0`) within code-coordinate bounds
// `[Left, Right]` (defaulting to the full domain), computing `CurrentRedshift`
// when `ComovingCoordinates` is enabled.
AnalysisBaseClass::AnalysisBaseClass(TopGridData *metadata, HierarchyEntry *topgrid, int level,
                                     FLOAT *Left, FLOAT *Right)

{
  int i;
  MetaData = metadata;
  TopGrid = topgrid;

  /* Create some calculated data to save flops. */
  for (i = 0; i < MAX_DIMENSION; i++)
    DomainDelta[i] = DomainRightEdge[i] - DomainLeftEdge[i];

  if (Left) {
    for (i = 0; i < MAX_DIMENSION; i++)
      AnalysisRegionLeftEdge[i] = Left[i];
  } else {
    for (i = 0; i < MAX_DIMENSION; i++)
      AnalysisRegionLeftEdge[i] = DomainLeftEdge[i];
  }

  if (Right) {
    for (i = 0; i < MAX_DIMENSION; i++)
      AnalysisRegionRightEdge[i] = Right[i];
  } else {
    for (i = 0; i < MAX_DIMENSION; i++)
      AnalysisRegionRightEdge[i] = DomainRightEdge[i];
  }

  if (level < 0) {
    MaximumAnalysisLevel = MaximumRefinementLevel;
  } else {
    MaximumAnalysisLevel = level;
  }

  CurrentRedshift = 0.0;
  if (ComovingCoordinates) {
    FLOAT a = 1.0, dadt, t = topgrid->GridData->ReturnTime();

    if (CosmologyComputeExpansionFactor(t, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in ComputeExpansionFactor.\n");
      my_exit(EXIT_FAILURE);
    }

    CurrentRedshift = (1.0 + InitialRedshift) / a - 1.0;

    /* Thought this was a good idea, but it isn't 
       if(CurrentRedshift < 0)
       CurrentRedshift = 0.0;
    */
  }

  FastFindGridArray = NULL;
  FastFindDeltaN = NULL;
  FastFindCellWidth = NULL;

  MyGridArray = NULL;

  GridsPerProcessor = NULL;
}

AnalysisBaseClass::~AnalysisBaseClass() {
  delete[] FastFindGridArray;
  delete[] FastFindDeltaN;
  delete[] FastFindCellWidth;
  delete[] GridsPerProcessor;
  delete[] MyGridArray;
}

void AnalysisBaseClass::PrintParameters() {
  //printf("Enzo Analysis class parameters:\n");
  enzo::print("MaximumAnalysisLevel                 = {}\n", MaximumAnalysisLevel);
  enzo::print("CurrentRedshift                      = {:f}\n", CurrentRedshift);
}

// Print rank, cell dimensions, and `LeftEdge`/`RightEdge` (code units) for
// `Grid` to stdout for diagnostics.
void AnalysisBaseClass::PrintGridInfo(grid *Grid) {
  int i;
  int grid_rank;
  int grid_dims[MAX_DIMENSION];
  FLOAT grid_left[MAX_DIMENSION];
  FLOAT grid_right[MAX_DIMENSION];

  Grid->ReturnGridInfo(&grid_rank, grid_dims, grid_left, grid_right);

  enzo::print("Grid information:\n");
  enzo::print("  Rank      = {}\n", grid_rank);
  enzo::print("  Dims      = ");
  for (i = 0; i < MAX_DIMENSION; i++)
    enzo::print(" {:4d}", grid_dims[i]);
  enzo::print("\n");

  enzo::print("  LeftEdge  = ");
  for (i = 0; i < MAX_DIMENSION; i++)
    enzo::print(" {:8.6f}", grid_left[i]);
  enzo::print("\n");

  enzo::print("  RightEdge = ");
  for (i = 0; i < MAX_DIMENSION; i++)
    enzo::print(" {:8.6f}", grid_right[i]);
  enzo::print("\n");
}

void AnalysisBaseClass::PrintTrueFalse(FILE *buffer, bool testvalue, const char *fmt) {
  if (testvalue) {
    fprintf(buffer, fmt, "TRUE");
  } else {
    fprintf(buffer, fmt, "FALSE");
  }
}

// Recursively count grids under `Grid` overlapping the analysis region up to
// `MaximumAnalysisLevel`, accumulating into `NumberOfGrids`.
void AnalysisBaseClass::LoopNumberOfGrids(HierarchyEntry *Grid, int current_level) {
  while (Grid) {
    if (Grid->GridData->IsInVolume(AnalysisRegionLeftEdge, AnalysisRegionRightEdge)) {
      if (current_level < MaximumAnalysisLevel) {
        LoopNumberOfGrids(Grid->NextGridNextLevel, current_level + 1);
      }
      NumberOfGrids++;
    }

    Grid = Grid->NextGridThisLevel;
  }
}

int AnalysisBaseClass::NumberOfGridsInVolume() {
  NumberOfGrids = 0;
  LoopNumberOfGrids(TopGrid, 0);
  return NumberOfGrids;
}

// Recursively count grids overlapping the analysis region up to
// `MaximumAnalysisLevel`, incrementing `GridsPerProcessor` by owning MPI rank.
void AnalysisBaseClass::LoopCountGridsPerProcessor(HierarchyEntry *Grid, int current_level) {
  int proc_index;

  while (Grid) {
    if (Grid->GridData->IsInVolume(AnalysisRegionLeftEdge, AnalysisRegionRightEdge)) {
      if (current_level < MaximumAnalysisLevel) {
        LoopCountGridsPerProcessor(Grid->NextGridNextLevel, current_level + 1);
      }
      proc_index = Grid->GridData->ReturnProcessorNumber();
      GridsPerProcessor[proc_index]++;
    }

    Grid = Grid->NextGridThisLevel;
  }
}

void AnalysisBaseClass::CountGridsPerProcessor() {
  if (!GridsPerProcessor)
    GridsPerProcessor = new std::int32_t[NumberOfProcessors];

  for (int i = 0; i < NumberOfProcessors; i++)
    GridsPerProcessor[i] = 0;

  LoopCountGridsPerProcessor(TopGrid, 0);
}

// Recursively collect `HierarchyEntry *` pointers owned by `MyProcessorNumber`
// within the analysis volume into `MyGridArray`, advancing `*current_index`.
void AnalysisBaseClass::LoopBuildMyGridArray(HierarchyEntry *Grid, int current_level,
                                             int *current_index) {
  while (Grid) {
    if (Grid->GridData->IsInVolume(AnalysisRegionLeftEdge, AnalysisRegionRightEdge)) {
      if (current_level < MaximumAnalysisLevel) {
        LoopBuildMyGridArray(Grid->NextGridNextLevel, current_level + 1, current_index);
      }
      if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        MyGridArray[(*current_index)++] = Grid;
      }
    }
    Grid = Grid->NextGridThisLevel;
  }
}

// Allocate and populate `MyGridArray` with all local-rank grids inside the
// analysis volume, computing `GridsPerProcessor` first if needed.
void AnalysisBaseClass::BuildMyGridArray() {
  int index = 0;

  if (GridsPerProcessor == NULL)
    CountGridsPerProcessor();

  delete[] MyGridArray;
  MyGridArray = new HierarchyEntry *[GridsPerProcessor[MyProcessorNumber]];

  LoopBuildMyGridArray(TopGrid, 0, &index);
}

// Clear `Grid`'s flagging field and mark cells covered by child subgrids on
// `Grid->NextGridNextLevel`, exiting on failure.
void AnalysisBaseClass::FlagGridCells(HierarchyEntry *Grid) {
  Grid->GridData->ClearFlaggingField();

  HierarchyEntry *SubGrid = Grid->NextGridNextLevel;

  while (SubGrid != NULL) {
    if (Grid->GridData->FlagRefinedCells(SubGrid->GridData) == FAIL)
      my_exit(EXIT_FAILURE);
    SubGrid = SubGrid->NextGridThisLevel;
  }
}

void AnalysisBaseClass::SetAnalysisRegion(FLOAT Left[MAX_DIMENSION], FLOAT Right[MAX_DIMENSION]) {
  for (int i = 0; i < MAX_DIMENSION; i++) {
    AnalysisRegionLeftEdge[i] = Left[i];
    AnalysisRegionRightEdge[i] = Right[i];
  }
}

// Build the uniform lookup grid `FastFindGridArray` over `TopGridDims` (or
// 16^3 when `MaximumAnalysisLevel == 0`) covering levels 0 and 1 to
// accelerate `FastFindGrid` spatial point queries.
void AnalysisBaseClass::InitializeFastFind() {
  // If we're re-initializing, clean up previous
  if (FastFindGridArray) {
    delete[] FastFindGridArray;
    delete[] FastFindDeltaN;
    delete[] FastFindCellWidth;
  }

  int i, num_cells = 1;

  HierarchyEntry *this_grid, *next_level;

  FastFindDeltaN = new int[MAX_DIMENSION];
  FastFindCellWidth = new Real[MAX_DIMENSION];

  // hard coded to 16 for unigrid case

  for (i = 0; i < MAX_DIMENSION; i++) {
    if (MaximumAnalysisLevel == 0) {
      num_cells *= 16;
      FastFindCellWidth[i] = (DomainRightEdge[i] - DomainLeftEdge[i]) / 16.0;
      FastFindDeltaN[i] = 16;
    } else {
      num_cells *= MetaData->TopGridDims[i];
      FastFindCellWidth[i] =
          (DomainRightEdge[i] - DomainLeftEdge[i]) / ((Real)(MetaData->TopGridDims[i]));
      FastFindDeltaN[i] = MetaData->TopGridDims[i];
    }
  }

  FastFindGridArray = new HierarchyEntry *[num_cells];

  this_grid = TopGrid;

  // hard coded one level, since that's all we can resolve with topgriddims

  while (this_grid) {
    this_grid->GridData->FlagGridArray(&FastFindGridArray, FastFindDeltaN, FastFindCellWidth,
                                       this_grid);
    if (MaximumAnalysisLevel > 0) {
      next_level = this_grid->NextGridNextLevel;
      while (next_level) {
        next_level->GridData->FlagGridArray(&FastFindGridArray, FastFindDeltaN, FastFindCellWidth,
                                            next_level);
        next_level = next_level->NextGridThisLevel;
      }
    }
    this_grid = this_grid->NextGridThisLevel;
  }

  return;
}

// Walk siblings along `NextGridThisLevel` from `Grid` and return the first
// `HierarchyEntry` containing `point` (code units), or `NULL` if none match.
HierarchyEntry *AnalysisBaseClass::ContainingGrid(HierarchyEntry *Grid, Real *point) {
  while (Grid != NULL) {
    if (Grid->GridData->PointInGrid(point))
      break;
    Grid = Grid->NextGridThisLevel;
  }

  return Grid;
}

// Descend the AMR hierarchy starting at `TopGrid` to return the finest
// `HierarchyEntry` containing `point` (code units); exits if outside domain.
HierarchyEntry *AnalysisBaseClass::FindGrid(Real *point) {
  HierarchyEntry *NextGrid;
  // Find level 0 parent or exit
  HierarchyEntry *ParentGrid = ContainingGrid(TopGrid, point);

  if (ParentGrid)
    while (ParentGrid->NextGridNextLevel) {
      NextGrid = ContainingGrid(ParentGrid->NextGridNextLevel, point);
      if (NextGrid)
        ParentGrid = NextGrid;
      else
        break;
    }
  else
    my_exit(EXIT_FAILURE);

  return ParentGrid;
}

// Locate the finest `HierarchyEntry` containing `point` (code units) by
// indexing `FastFindGridArray` (levels 0-1) and descending child levels.
// Initializes `FastFindGridArray` lazily on first call; exits if `point` misses.
HierarchyEntry *AnalysisBaseClass::FastFindGrid(Real *point) {
  int i, i_l[MAX_DIMENSION];
  HierarchyEntry *NextGrid;
  HierarchyEntry *Grid;

  if (!FastFindGridArray)
    InitializeFastFind();

  for (i = 0; i < MAX_DIMENSION; i++) {
    i_l[i] = int((point[i] - DomainLeftEdge[i]) / ((Real)(FastFindCellWidth[i])));
  }

  Grid = FastFindGridArray[i_l[0] + i_l[1] * FastFindDeltaN[0] +
                           i_l[2] * FastFindDeltaN[0] * FastFindDeltaN[1]];

  if (MaximumAnalysisLevel > 1) {
    if (Grid) {
      while (Grid->NextGridNextLevel) {
        NextGrid = ContainingGrid(Grid->NextGridNextLevel, point);
        if (NextGrid) {
          Grid = NextGrid;
        } else {
          break;
        }
      }
    } else {
      my_exit(EXIT_FAILURE);
    }
  }

  return Grid;
}
