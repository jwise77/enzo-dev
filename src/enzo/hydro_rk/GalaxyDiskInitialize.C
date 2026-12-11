/***********************************************************************
/
/  INITIALIZE ISOLATED DISK GALAXY
/
/  written by: Peng Wang
/  date:       September, 2007
/  modified1:
/
/
************************************************************************/

#include <string.h>
#include <stdio.h>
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
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "phys_constants.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits,
	     Real *TemperatureUnits, Real *TimeUnits,
	     Real *VelocityUnits, FLOAT Time);
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData,
		     LevelHierarchyEntry *LevelArray[], Eint level);

Eint GalaxyDiskInitialize(FILE *fptr, FILE *Outfptr, 
			 HierarchyEntry &TopGrid, TopGridData &MetaData)
{
  const char *DensName = "Density";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *TEName   = "TotalEnergy";
  const char *GEName   = "GasEnergy";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *ElectronName = "Electron_Density";
  const char *HIName    = "HI_Density";
  const char *HIIName   = "HII_Density";
  const char *HeIName   = "HeI_Density";
  const char *HeIIName  = "HeII_Density";
  const char *HeIIIName = "HeIII_Density";
  const char *HMName    = "HM_Density";
  const char *H2IName   = "H2I_Density";
  const char *H2IIName  = "H2II_Density";
  const char *DIName    = "DI_Density";
  const char *DIIName   = "DII_Density";
  const char *HDIName   = "HDI_Density";
#ifdef TRANSFER
  const char *kphHIName    = "HI_kph";
  const char *gammaHIName  = "HI_gamma";
  const char *kphHeIName   = "HeI_kph";
  const char *gammaHeIName = "HeI_gamma";
  const char *kphHeIIName  = "HeII_kph";
  const char *gammaHeIIName= "HeII_gamma";
  const char *kdissH2IName = "H2I_kdiss";
  const char *RadAccel1Name = "RadAccel1";
  const char *RadAccel2Name = "RadAccel2";
  const char *RadAccel3Name = "RadAccel3";
#endif
  const char *Phi_pName = "Phip";

  /* declarations */

  char  line[MAX_LINE_LENGTH];
  Eint   dim, ret, level, sphere, i;

  /* set default parameters */

  Eint NumberOfHalos = 1;
  Eint RefineAtStart   = TRUE;
  Eint UseParticles    = FALSE,
    UseGas = TRUE;
  Real MediumTemperature = 1000, MediumDensity = 1.0;
  Eint   GalaxyType[MAX_SPHERES];
  Real HaloDensity[MAX_SPHERES],
    HaloTemperature[MAX_SPHERES],
    HaloVelocity[MAX_SPHERES][MAX_DIMENSION],
    HaloSpin[MAX_SPHERES],
    HaloAngVel[MAX_SPHERES],
    DiskDensity[MAX_SPHERES],
    DiskTemperature[MAX_SPHERES],
    DiskMassFraction[MAX_SPHERES],
    DiskFlaringParameter[MAX_SPHERES],
    UniformVelocity[MAX_DIMENSION];
  FLOAT HaloRadius[MAX_SPHERES],
    HaloCoreRadius[MAX_SPHERES],
    HaloPosition[MAX_SPHERES][MAX_DIMENSION],
    DiskRadius[MAX_SPHERES],
    DiskHeight[MAX_SPHERES];
  Real HaloMagneticField = 0.0;

  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    HaloRadius[sphere]     = 1.0;
    HaloCoreRadius[sphere] = 0.1;
    HaloDensity[sphere]    = 1.0;
    HaloSpin[sphere]       = 0.05;
    HaloTemperature[sphere] = 1.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      HaloPosition[sphere][dim] = 0.5*(DomainLeftEdge[dim] +
						   DomainRightEdge[dim]);
      HaloVelocity[sphere][dim] = 0;
    }
    GalaxyType[sphere]       = 0;
    DiskMassFraction[sphere] = 0.;
    DiskFlaringParameter[sphere] = 10.;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    UniformVelocity[dim] = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {

    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "NumberOfHalos", NumberOfHalos);
    ret += enzo::read_param(line, "RefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "UseParticles", UseParticles);
    ret += enzo::read_param(line, "UseGas", UseGas);
    ret += enzo::read_param(line, "MediumTemperature", MediumTemperature);
    ret += enzo::read_param(line, "MediumDensity", MediumDensity);
    ret += enzo::read_param(line, "HaloMagneticField", HaloMagneticField);
    ret += enzo::read_param_array(line, "UniformVelocity", UniformVelocity, 3);
    ret += enzo::read_param_indexed(line, "GalaxyType", GalaxyType);
    ret += enzo::read_param_indexed(line, "HaloRadius", HaloRadius);
    ret += enzo::read_param_indexed(line, "HaloCoreRadius", HaloCoreRadius);
    ret += enzo::read_param_indexed(line, "HaloDensity", HaloDensity);
    ret += enzo::read_param_indexed(line, "HaloTemperature", HaloTemperature);
    ret += enzo::read_param_indexed(line, "HaloAngVel", HaloAngVel);
    ret += enzo::read_param_indexed(line, "HaloSpin", HaloSpin);
    ret += enzo::read_param_indexed_array(line, "HaloPosition", HaloPosition);
    ret += enzo::read_param_indexed_array(line, "HaloVelocity", HaloVelocity);
    ret += enzo::read_param_indexed(line, "DiskRadius", DiskRadius);
    ret += enzo::read_param_indexed(line, "DiskHeight", DiskHeight);
    ret += enzo::read_param_indexed(line, "DiskDensity", DiskDensity);
    ret += enzo::read_param_indexed(line, "DiskTemperature", DiskTemperature);

    ret += enzo::read_param_indexed(line, "DiskMassFraction", DiskMassFraction);

    ret += enzo::read_param_indexed(line, "DiskFlaringParameter", DiskFlaringParameter);


    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "GalaxyDisk") 
	&& line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  } // end input from parameter file

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits,
	   &TimeUnits, &VelocityUnits, 1);
  Real MagneticUnits = sqrt(DensityUnits*4.0*M_PI)*VelocityUnits;
  Real PressureUnits = DensityUnits*pow(VelocityUnits,2);

  enzo::print("denu={:g}, velu={:g}, timeu={:g}, tempu={:g}, lenu={:g}, bu={:g}, presu={:g}\n", DensityUnits, VelocityUnits, TimeUnits, TemperatureUnits, LengthUnits, MagneticUnits, PressureUnits);

  enzo::print("timeu={:g}(year)\n", TimeUnits/3.1558e7);
  enzo::print("temp={:g}, diskmassf={:g} diskflarF={:g} radius={}, height={}, density={:g}\n", DiskTemperature[0], DiskMassFraction[0], DiskFlaringParameter[0], enzo::full_prec(DiskRadius[0]), enzo::full_prec(DiskHeight[0]), DiskDensity[0]);

  if (UsePhysicalUnit) {
    MediumDensity /= DensityUnits;
    for (Eint sphere = 0; sphere < NumberOfHalos; sphere++) {
      HaloDensity[sphere] /= DensityUnits;
      HaloAngVel[sphere] *= TimeUnits;
      DiskDensity[sphere] /= DensityUnits;
    }
    HaloMagneticField /= MagneticUnits;
    enzo::print("halodensity={:g}\n", HaloDensity[0]);
  }

  HaloVirialRadius  = HaloRadius[0]*LengthUnits;
  HaloConcentration = HaloVirialRadius/HaloCoreRadius[0]/LengthUnits;
  HaloCentralDensity = HaloDensity[0]*DensityUnits;

  if (DiskTemperature[0] > 0 && EOSSoundSpeed <= 0) {
    double tgamma = Gamma;
    if (EOSType == 3)
      tgamma = 1.;
    double c_s = sqrt(tgamma/Mu/mh * kboltz * DiskTemperature[0])/VelocityUnits;
    enzo::print("EOSSoundSpeed was not set.\n");
    enzo::print("Setting EOSSoundSpeed based on DiskTemperature[0]={:g} K to {:g} ({:g} in code units)\n", DiskTemperature[0], c_s*VelocityUnits, c_s);
    EOSSoundSpeed = c_s;
  }

  /* set up grid */

  if (TopGrid.GridData->GalaxyDiskInitializeGrid(
	     NumberOfHalos, HaloRadius,
	     HaloCoreRadius, HaloDensity,
	     HaloTemperature,
	     HaloPosition, HaloSpin,
	     HaloVelocity, HaloAngVel, HaloMagneticField,
	     DiskRadius, DiskHeight, 
	     DiskDensity, DiskTemperature, DiskMassFraction, DiskFlaringParameter, 
	     GalaxyType, UseParticles,
	     UseGas,
             UniformVelocity,
             MediumTemperature, MediumDensity, 0) == FAIL) {
    enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
    for (Eint dim = 0; dim < MetaData.TopGridRank; dim++)
      MinimumMassForRefinement[0] *=(DomainRightEdge[dim]-DomainLeftEdge[dim])/
	Real(MetaData.TopGridDims[dim]);
  }

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {

    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
    AddLevel(LevelArray, &TopGrid, 0);

    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

    for (level = 0; level < MaximumRefinementLevel; level++) {
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
	enzo::print(stderr, "Error in RebuildHierarchy.\n");
	return FAIL;
      }
      if (LevelArray[level+1] == NULL)
	break;
      LevelHierarchyEntry *Temp = LevelArray[level+1];
      while (Temp != NULL) {
	if (Temp->GridData->GalaxyDiskInitializeGrid(
	     NumberOfHalos, HaloRadius,
	     HaloCoreRadius, HaloDensity,
	     HaloTemperature,
	     HaloPosition, HaloSpin,
	     HaloVelocity, HaloAngVel, HaloMagneticField,
	     DiskRadius, DiskHeight, 
	     DiskDensity, DiskTemperature, DiskMassFraction, DiskFlaringParameter, 
	     GalaxyType, UseParticles,
	     UseGas,
	     UniformVelocity,
	     MediumTemperature, MediumDensity, level+1) == FAIL) {
	  enzo::print(stderr, "Error in GalaxyDiskInitializeGrid.\n");
	  return FAIL;
	}
	Temp = Temp->NextGridThisLevel;
      }
    } // end: loop over levels

    /* Loop back from the bottom, restoring the consistency among levels. */

    for (level = MaximumRefinementLevel; level > 0; level--) {
      LevelHierarchyEntry *Temp = LevelArray[level];
      while (Temp != NULL) {
	if (Temp->GridData->ProjectSolutionToParentGrid(
				   *LevelArray[level-1]->GridData) == FAIL) {
	  enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid.\n");
	  return FAIL;
	}
	Temp = Temp->NextGridThisLevel;
      }
    }

  } // end: if (RefineAtStart)

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = Vel1Name;
  DataLabel[count++] = Vel2Name;
  DataLabel[count++] = Vel3Name;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[count++] = GEName;
  if (HydroMethod == MHD_RK) {
      DataLabel[count++] = BxName;
      DataLabel[count++] = ByName;
      DataLabel[count++] = BzName;
      DataLabel[count++] = PhiName;
  }
  if(UsePoissonDivergenceCleaning){
    DataLabel[count++] = Phi_pName;
  }
  if (MultiSpecies) {
    DataLabel[count++] = ElectronName;
    DataLabel[count++] = HIName;
    DataLabel[count++] = HIIName;
    DataLabel[count++] = HeIName;
    DataLabel[count++] = HeIIName;
    DataLabel[count++] = HeIIIName;
    if (MultiSpecies > 1) {
      DataLabel[count++] = HMName;
      DataLabel[count++] = H2IName;
      DataLabel[count++] = H2IIName;
    }
    if (MultiSpecies > 2) {
      DataLabel[count++] = DIName;
      DataLabel[count++] = DIIName;
      DataLabel[count++] = HDIName;
    }
  }  // if Multispecies                                                                                                      
#ifdef TRANSFER
  if (RadiativeTransfer) {
    if (MultiSpecies) {
      DataLabel[count++]  = kphHIName;
      DataLabel[count++]  = gammaHIName;
      DataLabel[count++]  = kphHeIName;
      DataLabel[count++]  = gammaHeIName;
      DataLabel[count++]  = kphHeIIName;
      DataLabel[count++]  = gammaHeIIName;
      if (MultiSpecies > 1)
        DataLabel[count++]= kdissH2IName;
    }
  }

  if (RadiationPressure) {
    DataLabel[count++]  = RadAccel1Name;
    DataLabel[count++]  = RadAccel2Name;
    DataLabel[count++]  = RadAccel3Name;
  }
#endif

  for (i = 0; i < count; i++)
    DataUnits[i] = NULL;

  return SUCCESS;

}
