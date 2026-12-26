/***********************************************************************
/
/  READS A PARAMETER FILE FOR ANALYZE CLUSTER
/
/  written by: Greg Bryan
/  date:       August, 1997
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../enzo/macros_and_parameters.h"
#include "../enzo/typedefs.h"
#include "../enzo/global_data.h"
#include "../enzo/CosmologyParameters.h"
#include "AnalyzeClusters.h"
#include "EnzoParamIO.h"

/* function prototypes */

int AnalyzeClusterReadParameterFile(char *filename, int &NumberOfCenters, FLOAT *CenterList[],
                                    AnalyzeClusterParameters *parm)

{
  int dim, ret, j;
  char line[MAX_LINE_LENGTH], *char_dummy = new char[MAX_LINE_LENGTH];
  FLOAT center[MAX_DIMENSION], float_dummy;

  /* Set default vaules. */

  if (ComovingCoordinates != 1) {
    InitialRedshift = 0;
    //FinalRedshift = 0;
    HubbleConstantNow = 0.7;
    OmegaMatterNow = 0.3;
    OmegaLambdaNow = 0.7;
    //    float ComovingBoxSize = 1;
    //    float MaxExpansionRate = 1;
  }

  Real BoxSize = 1;

  if (ComovingCoordinates)
    BoxSize = ComovingBoxSize / HubbleConstantNow;

  char *CenterListName = NULL;
  center[0] = FLOAT_UNDEFINED;

  parm->rinner = 0.0001 * BoxSize;
  parm->router = 0.1 * BoxSize;
  parm->npoints = 16;
  parm->virial_dens = FLOAT_UNDEFINED;
  parm->MeanVelocityVirialFraction = 1.0;
  parm->ColdTemperatureCutoff = 15000;  // in K
  parm->ColdTemperatureCutoffVirialFraction = FLOAT_UNDEFINED;
  parm->VirialTemperatureNormalization = 1.0;  // M-T-z normalization
  parm->LowerDensityCutoff = 1.0e14;           /* in solar masses/Mpc^3 */
  parm->UpperDensityCutoff = 1.0e35;           /* a big number */
  parm->ComputeDiskInformation = FALSE;
  parm->DiskImageSize = 100;
  parm->DiskRadius = 0.2;  // as a fraction of virial radius
  parm->XrayLowerCutoffkeV = 0.5;
  parm->XrayUpperCutoffkeV = 2.5;
  parm->XrayTableFileName = NULL;
  parm->ComputeClumpingFactor = FALSE;
  parm->MetaData = NULL;
  parm->DiskRadiusCutoff = BoxSize;
  parm->LinearProfileRadiusForVertical = TRUE;
  parm->PrintGlobalProfileValues = FALSE;

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    center[dim] = FLOAT_UNDEFINED;

  /* Open file. */

  FILE *fptr;
  if ((fptr = fopen(filename, "r")) == NULL) {
    enzo::print(stderr, "error opening file {}\n", filename);
    exit(EXIT_FAILURE);
  }

  /* Read file. */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "Rinner", parm->rinner);
    ret += enzo::read_param(line, "Router", parm->router);
    ret += enzo::read_param_array(line, "CenterPosition", center, 3);
    ret += enzo::read_param(line, "NumberOfPoints", parm->npoints);
    ret += enzo::read_param(line, "VirialDensity", parm->virial_dens);
    ret += enzo::read_param(line, "MeanVelocityVirialFraction", parm->MeanVelocityVirialFraction);
    ret += enzo::read_param(line, "ColdTemperatureCutoff", parm->ColdTemperatureCutoff);
    ret += enzo::read_param(line, "ColdTemperatureCutoffVirialFraction",
                            parm->ColdTemperatureCutoffVirialFraction);
    ret += enzo::read_param(line, "VirialTemperatureNormalization",
                            parm->VirialTemperatureNormalization);
    ret += enzo::read_param(line, "LowerDensityCutoff", parm->LowerDensityCutoff);
    ret += enzo::read_param(line, "UpperDensityCutoff", parm->UpperDensityCutoff);
    ret += enzo::read_param(line, "ComputeDiskInformation", parm->ComputeDiskInformation);
    ret += enzo::read_param(line, "DiskImageSize", parm->DiskImageSize);
    ret += enzo::read_param(line, "DiskRadius", parm->DiskRadius);
    ret += enzo::read_param(line, "XrayLowerCutoffkeV", parm->XrayLowerCutoffkeV);
    ret += enzo::read_param(line, "XrayUpperCutoffkeV", parm->XrayUpperCutoffkeV);
    ret += enzo::read_param(line, "ComputeClumpingFactor", parm->ComputeClumpingFactor);
    ret += enzo::read_param(line, "DiskRadiusCutoff", parm->DiskRadiusCutoff);
    ret += enzo::read_param(line, "LinearProfileRadiusForVertical",
                            parm->LinearProfileRadiusForVertical);
    ret += enzo::read_param(line, "PrintGlobalProfileValues", parm->PrintGlobalProfileValues);

    if (enzo::read_param_str(line, "CenterListName", char_dummy, MAX_LINE_LENGTH) == 1)
      CenterListName = char_dummy;

    if (enzo::read_param_str(line, "XrayTableFileName", char_dummy, MAX_LINE_LENGTH) == 1)
      parm->XrayTableFileName = char_dummy;

    if (enzo::read_param_str(line, "MetaData", char_dummy, MAX_LINE_LENGTH) == 1)
      parm->MetaData = char_dummy;

    /* If the dummy char space was used, then make another. */

    if (*char_dummy != 0) {
      char_dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}", line);
  }

  /* Error check. */

  if (parm->rinner / BoxSize > 1 || parm->router / BoxSize > 1 ||
      (parm->router - parm->rinner <= 0.)) {
    enzo::print(stderr, "Rinner or Router > BoxSize.\n  {} {}", enzo::full_prec(parm->rinner),
                enzo::full_prec(parm->router));
    exit(EXIT_FAILURE);
  }

  /* Close file. */

  fclose(fptr);

  /* If a CenterListName was specified, read this file, otherwise copy
     Center into CenterList. */

  if (CenterListName == NULL) {
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      CenterList[dim] = new FLOAT[1];
      CenterList[dim][0] = center[dim];
      //fprintf(stderr, "CenterList[dim][0] = %g, center[dim] = %g", CenterList[dim][0], center[dim]);
    }
    NumberOfCenters = 1;

  } else {
    /* Open CenterListName. */

    if ((fptr = fopen(CenterListName, "r")) == NULL) {
      enzo::print(stderr, "error opening CenterListName {}\n", CenterListName);
      exit(EXIT_FAILURE);
    }

    /* Count lines and allocate space. */

    NumberOfCenters = 0;
    while (enzo::fscan_values(fptr, float_dummy) == 1) {
      NumberOfCenters++;
      if (fgets(char_dummy, MAX_LINE_LENGTH, fptr) == NULL)
        break;
    }
    if (debug)
      enzo::print("NumberOfCenters = {}\n", NumberOfCenters);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      CenterList[dim] = new FLOAT[NumberOfCenters];
    rewind(fptr);

    /* Read data. */

    j = 0;
    while (enzo::fscan_values(fptr, CenterList[0][j], CenterList[1][j], CenterList[2][j]) == 3) {
      j++;
      if (fgets(char_dummy, MAX_LINE_LENGTH, fptr) == NULL)  // get rid of rest of line
        break;
    }
    if (j != NumberOfCenters) {
      enzo::print(stderr, "Counting error ({}/{}) in {}\n", j, NumberOfCenters, CenterListName);
      exit(EXIT_FAILURE);
    }

  }  // end: if (CenterListName == NULL)

  return SUCCESS;
}
