/***********************************************************************
/
/  MAGNETIC RECONNECTION PROBLEM TYPE
/
/  written by: J. S. Oishi, Matthew Turk, Brian O'Shea
/  date:       March, 2013
/
/  PURPOSE: to reconnect field lines
/
************************************************************************/

#ifdef NEW_PROBLEM_TYPES
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <iostream>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "ProblemType.h"
#include "EventHooks.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

class ProblemType_MagneticReconnection;

class MagneticReconnectionGrid : private grid {
  friend class ProblemType_MagneticReconnection;
};

class ProblemType_MagneticReconnection : public EnzoProblemType {
 private:
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT MagneticReconnectionCenterPosition[MAX_DIMENSION];
  Real MagneticReconnectionVelocity[3];  // gas initally at rest
  Real MagneticReconnectionBField[3];
  Real MagneticReconnectionBperturbk[MAX_DIMENSION];  // perturbation wavenumbers
  Real MagneticReconnectionLambda;
  Real MagneticReconnectionBperturbation;
  Real MagneticReconnectionOverdensity;
  Real MagneticReconnectionDensity;
  Real MagneticReconnectionTotalEnergy;
  int MagneticReconnectionRefineAtStart;

 public:
  ProblemType_MagneticReconnection() : EnzoProblemType() {
    std::cout << "Creating problem type Magnetic Reconnection" << std::endl;
    //RegisterEventPlugin("Printing", &JustPrintSomething);
    //RegisterEventHook("EvolveLevelTop", "Printing");
  }

  ~ProblemType_MagneticReconnection() {}

  virtual int InitializeFromRestart(HierarchyEntry &TopGrid, TopGridData &MetaData) {
    return SUCCESS;
  }

  // Purpose: Initializes the 2D/3D Harris-sheet magnetic reconnection problem, optionally
  // refining at start-up with B-field projection enabled before restoring E-field projection.
  //
  // Physics & Units: Background density, total energy, magnetic field, and perturbation
  // amplitude are in code units; MagneticReconnectionLambda is divided by LengthUnits in
  // InitializeGrid to obtain the code-length current-sheet thickness.
  //
  // Algorithm Steps:
  //   Step 1: Set default reconnection parameters and parse MagneticReconnection* inputs.
  //   Step 2: Initialize the root grid and optional start-up AMR levels with MHD_ProjectB on.
  //   Step 3: Register field labels and echo active parameters to Outfptr on ROOT_PROCESSOR.
  //   Step 4: Restore runtime MHD_ProjectE = TRUE / MHD_ProjectB = FALSE projection flags.
  //
  // Residency & Invariants: Collective on TopGrid and RefineHierarchyAtStart across MPI ranks;
  // parameter logging executes on ROOT_PROCESSOR only.
  virtual int InitializeSimulation(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
    /* local declarations */

    char line[MAX_LINE_LENGTH];
    int i, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

    for (i = 0; i < MAX_DIMENSION; i++)
      MagneticReconnectionCenterPosition[i] = 0.5;  // right in the middle of the box

    MagneticReconnectionBperturbk[0] = 2.0 * pi;
    MagneticReconnectionBperturbk[1] = pi;
    MagneticReconnectionBperturbk[2] = 0;

    this->MagneticReconnectionVelocity[0] = this->MagneticReconnectionVelocity[1] =
        this->MagneticReconnectionVelocity[2] = 0.0;  // gas initally at rest
    this->MagneticReconnectionBField[0] = 1.0;
    this->MagneticReconnectionBField[1] = this->MagneticReconnectionBField[2] =
        0.0;                                        // gas initally at rest
    this->MagneticReconnectionLambda = 0.5;         // in problem units!
    this->MagneticReconnectionBperturbation = 0.1;  // in problem units!
    this->MagneticReconnectionOverdensity = 1.;
    this->MagneticReconnectionDensity = 0.2;
    this->MagneticReconnectionTotalEnergy = 0.5;
    this->MagneticReconnectionRefineAtStart = TRUE;

    // Step 1: Read MagneticReconnection* and TestProblem* parameters from fptr.
    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
      ret = 0;

      /* read parameters specifically for radiating shock problem*/

      ret += enzo::read_param(line, "MagneticReconnectionOverdensity",
                              MagneticReconnectionOverdensity);
      ret += enzo::read_param(line, "MagneticReconnectionLambda", MagneticReconnectionLambda);
      ret += enzo::read_param(line, "MagneticReconnectionBperturbation",
                              MagneticReconnectionBperturbation);

      ret += enzo::read_param(line, "MagneticReconnectionTotalEnergy",
                              MagneticReconnectionTotalEnergy);

      ret += enzo::read_param_array(line, "MagneticReconnectionCenterPosition",
                                    MagneticReconnectionCenterPosition, 3);
      ret += enzo::read_param_array(line, "MagneticReconnectionBperturbk",
                                    MagneticReconnectionBperturbk, 3);
      ret +=
          enzo::read_param_array(line, "MagneticReconnectionBField", MagneticReconnectionBField, 3);
      ret += enzo::read_param(line, "MagneticReconnectionRefineAtStart",
                              MagneticReconnectionRefineAtStart);

      ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                              TestProblemData.UseMetallicityField);
      ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                              TestProblemData.MetallicityField_Fraction);

      /* if the line is suspicious, issue a warning */

      if (ret == 0 && strstr(line, "=") &&
          (strstr(line, "MagneticReconnection") || strstr(line, "TestProblem")) && line[0] != '#' &&
          MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                    line);

    }  // end input from parameter file

    // Step 2: Seed root grid and AMR hierarchy while projecting face-centered B fields.
    MHD_ProjectE = FALSE;
    MHD_ProjectB = TRUE;
    this->InitializeUniformGrid(TopGrid.GridData, MagneticReconnectionDensity,
                                MagneticReconnectionTotalEnergy, MagneticReconnectionTotalEnergy,
                                MagneticReconnectionVelocity, MagneticReconnectionBField);
    this->InitializeGrid(TopGrid.GridData, TopGrid, MetaData);
    if (MagneticReconnectionRefineAtStart) {
      enzo::init::RefineAtStartOptions opts;
      opts.project_to_parent = false;
      if (enzo::init::RefineHierarchyAtStart(
              MetaData, TopGrid,
              [&](grid *subgrid, int /*child_level*/) {
                if (this->InitializeGrid(subgrid, TopGrid, MetaData) == FAIL) {
                  ENZO_FAIL("Error in MagneticReconnection->InitializeGrid");
                }
                return SUCCESS;
              },
              opts) == FAIL) {
        return FAIL;
      }
    }

    // Step 3: Register baryon/MHD field labels and echo parameters on ROOT_PROCESSOR.
    enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "MagneticReconnectionOverdensity         = {:f}\n",
                  MagneticReconnectionOverdensity);
      enzo::print(Outfptr, "MagneticReconnectionLambda         = {:f}\n",
                  MagneticReconnectionLambda);
      enzo::print(Outfptr, "MagneticReconnectionBperturbation  = {:f}\n",
                  MagneticReconnectionBperturbation);
      enzo::print(Outfptr, "MagneticReconnectionTotalEnergy         = {:f}\n",
                  MagneticReconnectionTotalEnergy);
      enzo::print(Outfptr, "MagneticReconnectionCenterPosition = {:f} {:f} {:f}\n",
                  MagneticReconnectionCenterPosition, MagneticReconnectionCenterPosition + 1,
                  MagneticReconnectionCenterPosition + 2);
      enzo::print(Outfptr, "MagneticReconnectionBperturbk = {:f} {:f} {:f}\n",
                  MagneticReconnectionBperturbk, MagneticReconnectionBperturbk + 1,
                  MagneticReconnectionBperturbk + 2);
      enzo::print(Outfptr, "MagneticReconnectionBField = {:f} {:f} {:f}\n",
                  MagneticReconnectionBField, MagneticReconnectionBField + 1,
                  MagneticReconnectionBField + 2);
      enzo::print(Outfptr, "MagneticReconnectionRefineAtStart           = {}\n",
                  MagneticReconnectionRefineAtStart);
      enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                  TestProblemData.UseMetallicityField);
      enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                  TestProblemData.MetallicityField_Fraction);

    }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

    // Step 4: Restore standard runtime electric-field projection for MHD-CT evolution.
    MHD_ProjectE = TRUE;
    MHD_ProjectB = FALSE;

    if (debug) {
      enzo::print("Exiting MagneticReconnectionInitialize\n");
      fflush(stdout);
    }

    return SUCCESS;
  }

  /*

This is the grid-by-grid initializer.

*/
  int InitializeGrid(grid *thisgrid_orig, HierarchyEntry &TopGrid, TopGridData &MetaData) {
    MagneticReconnectionGrid *thisgrid = static_cast<MagneticReconnectionGrid *>(thisgrid_orig);

    if (thisgrid->ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    /* declarations */

    int size = 1, dim, cellindex;

    for (dim = 0; dim < thisgrid->GridRank; dim++)
      size *= thisgrid->GridDimension[dim];

    FLOAT r, x, y, z, xy, yx;

    Real TemperatureUnits = 1.0, DensityUnits = 1.0, LengthUnits = 1.0;
    Real VelocityUnits = 1.0, TimeUnits = 1.0;
    double MassUnits = 1.0;

    // Get system of units
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, thisgrid->Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }

    Real lambda_scaled = MagneticReconnectionLambda / LengthUnits;

    int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, MetalNum;
    thisgrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num);

    int MetallicityField = FALSE;
    if ((MetalNum = FindField(Metallicity, thisgrid->FieldType, thisgrid->NumberOfBaryonFields)) !=
        -1)
      MetallicityField = TRUE;
    else
      MetalNum = 0;

    /* set fields in the cylinder region */

    int index, jndex, i, j, k;
    Real outside_rho, outside_TE, outside_GE, kx, ky;
    kx = MagneticReconnectionBperturbk[0];
    ky = MagneticReconnectionBperturbk[1];

    outside_rho = thisgrid->BaryonField[DensNum][0];

    if (HydroMethod == 2) {  // ZEUS

      outside_TE = thisgrid->BaryonField[TENum][0];

    } else {  // PPM

      outside_TE = thisgrid->BaryonField[TENum][0];

      if (DualEnergyFormalism) {
        outside_GE = thisgrid->BaryonField[GENum][0];
      }

    }  // if(HydroMethod==2)

    // initialize B fields
    int field;
    for (field = 0; field < 3; field++)
      for (k = 0; k < thisgrid->MagneticDims[field][2]; k++)
        for (j = 0; j < thisgrid->MagneticDims[field][1]; j++)
          for (i = 0; i < thisgrid->MagneticDims[field][0]; i++) {
            /* Compute position */
            x = y = z = 0.0;

            cellindex = i + j * thisgrid->MagneticDims[field][0] +
                        k * thisgrid->MagneticDims[field][0] * thisgrid->MagneticDims[field][1];

            // for face centered fields, use functions f,g of position like so:
            // Bx = f(x,xy)
            // By = g(yx,y)
            x = thisgrid->CellLeftEdge[0][i];
            y = thisgrid->CellLeftEdge[1][j];
            xy = thisgrid->CellLeftEdge[0][i] + 0.5 * thisgrid->CellWidth[0][i];
            yx = thisgrid->CellLeftEdge[1][j] + 0.5 * thisgrid->CellWidth[1][j];

            if (thisgrid->GridRank == 3)
              z = thisgrid->CellLeftEdge[2][k] + k * thisgrid->CellWidth[2][k];

            switch (field) {
              case 0:
                thisgrid->MagneticField[field][cellindex] =
                    MagneticReconnectionBField[0] *
                        tanh((yx - MagneticReconnectionCenterPosition[1]) / lambda_scaled) +
                    MagneticReconnectionBperturbation * ky * cos(kx * LengthUnits * x) *
                        sin(ky * LengthUnits * (yx - MagneticReconnectionCenterPosition[1]));
                break;
              case 1:
                thisgrid->MagneticField[field][cellindex] =
                    MagneticReconnectionBField[1] -
                    MagneticReconnectionBperturbation * kx * sin(kx * LengthUnits * xy) *
                        cos(ky * LengthUnits * (y - MagneticReconnectionCenterPosition[1]));
                break;
              case 2:
                thisgrid->MagneticField[field][cellindex] = MagneticReconnectionBField[2];
                break;
            }
          }

    if (thisgrid->CenterMagneticField() == FAIL) {
      enzo::print(stderr, " error with CenterMagneticField\n");
      return FAIL;
    }

    // Thermal Physics compensates for the field profile with a density bump
    // and an assumed isothermal initial condition

    // Use the MagneticReconnectionTotalEnergy as an isothermal sound speed...
    MagneticReconnectionTotalEnergy =
        enzo::pow(MagneticReconnectionBField[0], 2) /
        (2. * (MagneticReconnectionOverdensity + MagneticReconnectionDensity));
    for (k = 0; k < thisgrid->GridDimension[2]; k++)
      for (j = 0; j < thisgrid->GridDimension[1]; j++)
        for (i = 0; i < thisgrid->GridDimension[0]; i++) {
          /* Compute position */
          x = y = z = 0.0;

          cellindex = i + j * thisgrid->GridDimension[0] +
                      k * thisgrid->GridDimension[0] * thisgrid->GridDimension[1];

          x = thisgrid->CellLeftEdge[0][i] + 0.5 * thisgrid->CellWidth[0][i];
          y = thisgrid->CellLeftEdge[1][j] + 0.5 * thisgrid->CellWidth[1][j];
          if (thisgrid->GridRank == 3)
            z = thisgrid->CellLeftEdge[2][k] + 0.5 * thisgrid->CellWidth[2][k];

          thisgrid->BaryonField[DensNum][cellindex] =
              MagneticReconnectionOverdensity /
                  enzo::pow(cosh((y - MagneticReconnectionCenterPosition[1]) / lambda_scaled), 2) +
              MagneticReconnectionDensity;

          thisgrid->BaryonField[TENum][cellindex] =
              MagneticReconnectionTotalEnergy / (Gamma - 1.0) +
              0.5 *
                  (enzo::pow(thisgrid->BaryonField[B1Num][cellindex], 2) +
                   enzo::pow(thisgrid->BaryonField[B2Num][cellindex], 2) +
                   enzo::pow(thisgrid->BaryonField[B3Num][cellindex], 2)) /
                  thisgrid->BaryonField[DensNum][cellindex];
        }  // for (i = 0; i < GridDimension[0]; i++)

    return SUCCESS;
  }
};

//.. register:
namespace {
EnzoProblemType_creator_concrete<ProblemType_MagneticReconnection> magnetic_reconnection(
    "MagneticReconnection");
}

#endif
