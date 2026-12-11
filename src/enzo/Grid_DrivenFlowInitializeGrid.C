/***********************************************************************
/
/  GRID CLASS: DrivenFlowInitializeGrid
/
/  written by: Wolfram Schmidt
/  date:       May, 2005
/  modified1:  Sep, 2014: modified to support enzo 2.4 // P. Grete
/
/  PURPOSE: Initializes grid for a driven flow simulation
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits,
              Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT *MassUnits, FLOAT Time);

Eint grid::DrivenFlowInitializeGrid(Real DrivenFlowDensity,
                   Real DrivenFlowPressure, Real DrivenFlowMagField, Eint SetBaryonFields)
{
  /* create fields */

  NumberOfBaryonFields = 0;
  FieldType[NumberOfBaryonFields++] = Density;


  FieldType[NumberOfBaryonFields++] = Velocity1;
  FieldType[NumberOfBaryonFields++] = Velocity2;
  FieldType[NumberOfBaryonFields++] = Velocity3;

  if (EquationOfState == 0)
    FieldType[NumberOfBaryonFields++] = TotalEnergy;

  if (DualEnergyFormalism)
      FieldType[NumberOfBaryonFields++] = InternalEnergy;

  if (UseMHD) {
    FieldType[NumberOfBaryonFields++] = Bfield1;
    FieldType[NumberOfBaryonFields++] = Bfield2;
    FieldType[NumberOfBaryonFields++] = Bfield3;
  }
  if (HydroMethod == MHD_RK){
    FieldType[NumberOfBaryonFields++] = PhiField;
    
    if(UsePoissonDivergenceCleaning)
      FieldType[NumberOfBaryonFields++] = Phi_pField;
  }


  FieldType[NumberOfBaryonFields++] = DrivingField1;
  FieldType[NumberOfBaryonFields++] = DrivingField2;
  FieldType[NumberOfBaryonFields++] = DrivingField3;


  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (!SetBaryonFields)
    return SUCCESS;


  Eint size = 1;

  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];


  this->AllocateGrids();

  /* set density, total energy and velocity in problem dimension */

  Real Energy = DrivenFlowPressure / ((Gamma-1.0) * DrivenFlowDensity);

  for (Eint i = 0; i < size; i++) {
    BaryonField[iden][i] = DrivenFlowDensity;
    BaryonField[ietot][i] = Energy;
  }

  if (DualEnergyFormalism) ///CF (internal energy = total energy, because v=0)
    for (Eint i = 0; i < size; i++) {
      BaryonField[ieint][i] = Energy;
    }
  enzo::print("DrivenFlowInitializeGrid {:f} {:f} {:f} {:f}\n", DrivenFlowDensity, DrivenFlowPressure, Gamma, Energy);
  
  if (HydroMethod == MHD_RK) {
      for (Eint i = 0; i < size; i++) {
          BaryonField[iBx  ][i]  = DrivenFlowMagField;
      }
      Energy += 0.5 * pow(DrivenFlowMagField,2) / DrivenFlowDensity;
  }
  
  if ( UseMHDCT ){
    for ( Eint i = 0; i < MagneticSize[0]; i++){
       MagneticField[0][i] = DrivenFlowMagField;
    }
    Energy += 0.5 * pow(DrivenFlowMagField,2) / DrivenFlowDensity;
  this->CenterMagneticField();
  }
  
  if (EquationOfState == 0)
    for( Eint i = 0; i < size; i++)
      BaryonField[ietot][i] = Energy;

  return SUCCESS;
}
