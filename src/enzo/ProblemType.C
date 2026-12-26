/***********************************************************************
/
/  PROBLEM TYPE CLASS
/
/  written by: Matthew Turk, Oliver Hahn
/  date:       July, 2010
/
/  PURPOSE:
/
************************************************************************/

#ifdef NEW_PROBLEM_TYPES
#include <string>
#include <map>
#include <iostream>
#include <stdexcept>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

#include "ProblemType.h"

EnzoProblemMap &get_problem_types() {
  static EnzoProblemMap problem_type_map;
  return problem_type_map;
}

/* This takes a string, grabs the (static) plugin map defined above, and
   returns the plugin creator for that. */
EnzoProblemType *select_problem_type(std::string problem_type_name) {
  EnzoProblemType_creator *ept_creator = get_problem_types()[problem_type_name];

  /* Simply throw an error if no such plugin exists... */

  if (!ept_creator) {
    EnzoProblemMap mymap = get_problem_types();

    for (EnzoProblemMap::const_iterator it = mymap.begin(); it != mymap.end(); ++it) {
      std::cout << "Available: " << it->first << std::endl;
    }
    ENZO_FAIL("Unknown output plug-in.");
  }

  EnzoProblemType *ptype = ept_creator->create();

  return ptype;
}

EnzoProblemType::EnzoProblemType() {
  this->DataLabelCount = 0;
}

// Copies FieldName into a heap-allocated C string stored at
// DataLabel[DataLabelCount] and returns its assigned field index.
int EnzoProblemType::AddDataLabel(const char *FieldName) {
  /* We allocate a new copy of FieldName */
  /* Include NUL-terminator */
  int slen = strlen(FieldName) + 1;
  char *fcopy = new char[slen];
  strncpy(fcopy, FieldName, slen);
  DataLabel[this->DataLabelCount] = fcopy;
  std::cout << "Adding " << DataLabel[this->DataLabelCount] << " in place " << this->DataLabelCount
            << std::endl;
  return DataLabelCount++;
}

// Allocates and initializes a uniform grid inheriting properties from
// ParentGrid with the given geometry, particle count, and hydro/MHD state.
// Caller owns the returned grid pointer.
grid *EnzoProblemType::CreateNewUniformGrid(grid *ParentGrid, int Rank, int Dimensions[],
                                            FLOAT LeftEdge[], FLOAT RightEdge[], int NumParticles,
                                            Real UniformDensity, Real UniformTotalEnergy,
                                            Real UniformInternalEnergy, Real UniformVelocity[],
                                            Real UniformBField[]) {
  grid *grid_data = new grid;
  grid_data->InheritProperties(ParentGrid);
  grid_data->PrepareGrid(Rank, Dimensions, LeftEdge, RightEdge, NumParticles);
  this->InitializeUniformGrid(grid_data, UniformDensity, UniformTotalEnergy, UniformInternalEnergy,
                              UniformVelocity, UniformBField);
  return grid_data;
}

int EnzoProblemType::InitializeUniformGrid(grid *tg, Real UniformDensity, Real UniformTotalEnergy,
                                           Real UniformInternalEnergy, Real UniformVelocity[],
                                           Real UniformBField[]) {
  return tg->InitializeUniformGrid(UniformDensity, UniformTotalEnergy, UniformInternalEnergy,
                                   UniformVelocity, UniformBField);
}

// Projects initialized subgrid solutions upward from MaximumRefinementLevel - 1
// to TopGrid, or initializes TopGrid directly when MaximumRefinementLevel == 0.
void EnzoProblemType::FinalizeGrids(HierarchyEntry **RefLevels, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData) {
  /* set up subgrids from level 1 to max refinement level -1 */

  int lev;
  for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
    if (RefLevels[lev]->GridData->ProjectSolutionToParentGrid(*(RefLevels[lev - 1]->GridData)) ==
        FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }

  /* set up the root grid */

  if (MaximumRefinementLevel > 0) {
    if (RefLevels[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData)) == FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }
  } else if (this->InitializeGrid(TopGrid.GridData, TopGrid, MetaData) == FAIL) {
    ENZO_FAIL("Error in RotatingCylinderInitializeGrid.");
  }
}

#endif
