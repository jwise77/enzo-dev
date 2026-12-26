/***********************************************************************
/
/  READS THE STAR PARTICLE DATA
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1: Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <hdf5.h>
#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "StarParticleData.h"

// defined in Grid_ReadHierarchyInformationHDF5.C
int HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, int &Attribute, FILE *log_fptr);
int HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, PINT &Attribute, FILE *log_fptr);

/* Read global star, active-particle, and other-particle counts plus NextParticleID
   and NextActiveParticleID from the root HDF5 hierarchy group or ASCII stream on
   restart; resets counts when AddParticleAttributes is active. */
int ReadStarParticleData(FILE *fptr, hid_t Hfile_id, FILE *log_fptr) {
  if (!AddParticleAttributes && HierarchyFileInputFormat % 2 == 0 && Hfile_id >= 0) {
    if (H5Aexists(Hfile_id, "NextParticleID") > 0) {
      HDF5_ReadAttribute(Hfile_id, "NextParticleID", NextParticleID, log_fptr);
    }
  }
  if (StarParticleCreation == FALSE && StarParticleFeedback == FALSE &&
      EnabledActiveParticlesCount == 0)
    return SUCCESS;

  /* read in number data. */

  if (!AddParticleAttributes) {
    if (HierarchyFileInputFormat % 2 == 0) {
      if (H5Aexists(Hfile_id, "NumberOfStarParticles") > 0) {
        HDF5_ReadAttribute(Hfile_id, "NumberOfStarParticles", NumberOfStarParticles, log_fptr);
      }
      if (H5Aexists(Hfile_id, "NumberOfActiveParticles") > 0) {
        HDF5_ReadAttribute(Hfile_id, "NumberOfActiveParticles", NumberOfActiveParticles, log_fptr);
      }
      if (H5Aexists(Hfile_id, "NextActiveParticleID") > 0) {
        HDF5_ReadAttribute(Hfile_id, "NextActiveParticleID", NextActiveParticleID, log_fptr);
      }
      if (H5Aexists(Hfile_id, "NumberOfOtherParticles") > 0) {
        HDF5_ReadAttribute(Hfile_id, "NumberOfOtherParticles", NumberOfOtherParticles, log_fptr);
      } else {
        NumberOfOtherParticles = 0;
      }
      if (H5Aexists(Hfile_id, "NextParticleID") > 0) {
        HDF5_ReadAttribute(Hfile_id, "NextParticleID", NextParticleID, log_fptr);
      }
    }

    if (HierarchyFileInputFormat == 1) {
      if (enzo::fscan_param_line(fptr, "NumberOfStarParticles", NumberOfStarParticles) != 1) {
        //      ENZO_FAIL("Error reading NumberOfStarParticles.\n");
      }
      if (enzo::fscan_param_line(fptr, "NumberOfActiveParticles", NumberOfActiveParticles) != 1) {
        //      ENZO_FAIL("Error reading NumberOfActiveParticles.\n");
      }
      if (enzo::fscan_param_line(fptr, "NextActiveParticleID", NextActiveParticleID) != 1) {
        //      ENZO_FAIL("Error reading NextActiveParticleID.\n");
      }
      if (enzo::fscan_param_line(fptr, "NumberOfOtherParticles", NumberOfOtherParticles) != 1) {
        NumberOfOtherParticles = 0;
      }
      (void)enzo::fscan_param_line(fptr, "NextParticleID", NextParticleID);
    }

  } else {
    NumberOfStarParticles = 0;
    NumberOfActiveParticles = 0;
    NextActiveParticleID = INT_UNDEFINED;
    NextParticleID = INT_UNDEFINED;
    NumberOfOtherParticles = 0;
  }

  return SUCCESS;
}
