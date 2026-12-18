/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  
/
/  PURPOSE:
/
************************************************************************/

#ifndef EXTERNAL_BOUNDARY_DEFINED__
#define EXTERNAL_BOUNDARY_DEFINED__

class ExternalBoundary {
 private:
  Eint BoundaryRank;                      // This is the rank and dimension
  Eint BoundaryDimension[MAX_DIMENSION];  //  of the grid to which the boundary
                                          //  values apply
  Eint NumberOfBaryonFields;              // Number of boundary fields
  Eint BoundaryFieldType[MAX_NUMBER_OF_BARYON_FIELDS];
  // Field types

  boundary_type *BoundaryType[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION][2];
  /* Type of boundary value:
                                              1 - reflecting
					      2 - outflow
					      3 - inflow
					      4 - periodic   */

  boundary_type ParticleBoundaryType;

  Eint MagneticBoundaryDims[3][MAX_DIMENSION];  //  of the grid to which the boundary
                                                //  values apply
  boundary_type MagneticBoundaryType[3][MAX_DIMENSION][2];
  Real *MagneticBoundaryValue[3][3][2];

  Real *BoundaryValue[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION][2];
  // boundary values for inflow (3)

  friend class grid;

 public:
  //
  // Constructor (set rank and dims from TopGrid)
  //
  ExternalBoundary();
  //
  // Release allocated boundary arrays
  //
  void CleanUp(void) {
    for (Eint field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
      for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
        for (Eint i = 0; i < 2; i++) {
          delete[] BoundaryType[field][dim][i];
          BoundaryType[field][dim][i] = NULL;
          delete[] BoundaryValue[field][dim][i];
          BoundaryValue[field][dim][i] = NULL;
        }
      }
    }
  }
  //
  // Prepare External Boundary (set dims, etc.) based on TopGrid in argument.
  //
  Eint Prepare(class grid *TopGrid);
  //
  // Checks if the External Boundary has been prepared
  //
  Eint AmIPrepared() { return (BoundaryRank > 0) ? TRUE : FALSE; };
  //
  // Set one face of external boundaries to a constant value
  //  (Note: this is not suitable for setting inflow conditions as
  //         BoundaryValue is not set).
  //  Returns SUCCESS or FAIL.
  //
  Eint InitializeExternalBoundaryFace(Eint Dimension, boundary_type LeftBoundaryType,
                                      boundary_type RightBoundaryType, Real LeftBoundaryValue[],
                                      Real RightBoundaryValue[]);
  //
  //  Initialize particle boundary conditions
  //
  void InitializeExternalBoundaryParticles(boundary_type ParticleBoundary) {
    ParticleBoundaryType = ParticleBoundary;
  };
  //
  // Read an external boundary
  //
  Eint ReadExternalBoundary(FILE *fptr, Eint ReadText = TRUE, Eint ReadData = TRUE);
  //
  // Read an external boundary for hdf4
  //
  Eint ReadExternalBoundaryHDF4(FILE *fptr);
  //
  // Write an external boundary
  //
  Eint WriteExternalBoundary(FILE *fptr, const char *hdfname);
  //
  // Given a pointer to a field and its field type, find the equivalent
  //   field type in the list of boundary's and apply that boundary value/type.
  //   Returns: 0 on failure
  //
  Eint SetExternalBoundary(Eint FieldRank, Eint GridDims[], Eint GridOffset[], Eint StartIndex[],
                           Eint EndIndex[], Real *Field, Eint FieldType);
  Eint SetMagneticBoundary(Eint FieldRank, Eint GridDims[], Eint GridOffset[], Eint StartIndex[],
                           Eint EndIndex[], Real *Field, Eint FieldType);
  //
  // This routine handle the boundary conditions for particles.  The conditions
  //   are assumed to be the same as the mass field.
  //
  Eint SetExternalBoundaryParticles(Eint FieldRank, Eint NumberOfParticles, FLOAT *Position[],
                                    Real *Velocity[]);
  //
  // Finds and returns the indexes to commonly used physical quantities.
  //
  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum);
  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &CRNum);
  Eint IdentifyPhysicalQuantities(Eint &DensNum, Eint &GENum, Eint &Vel1Num, Eint &Vel2Num,
                                  Eint &Vel3Num, Eint &TENum, Eint &B1Num, Eint &B2Num, Eint &B3Num,
                                  Eint &PhiNum);

  Eint ReturnFieldNum(Eint field_type) {
    Eint FieldNum = FindField(field_type, BoundaryFieldType, NumberOfBaryonFields);
    return FieldNum;
  }

  //
  /************************************************************************/
  //
  // WavePool test problem:
  //  This routine sets up the inflow boundary conditions to model an inflowing
  //   linear wave (from the left boundary).  See also WavePoolGlobalData.h.
  //
  Eint SetWavePoolBoundary(FLOAT time);
  //
  // ShockPool test problem:
  //  This routine sets up the inflow boundary conditions to model an inflowing
  //   shock wave (from the left boundary).
  //
  Eint SetShockPoolBoundary(FLOAT time);

  //
  // Galaxy Simulation RPS Wind boundary
  //   Sets up the inflow boundary conditions to model an
  //   ICM wind bombarding a galaxy from an arbitrary angle
  Eint SetGalaxySimulationBoundary(FLOAT time);

  //
  // DoubleMach problem:
  //  This routine sets up the necessary inflow boundary conditions.
  //
  Eint SetDoubleMachBoundary(FLOAT time, FLOAT CellLeftEdge[], FLOAT CellWidth[]);

  // Wengen colliding flow with pseudo cooling has  a particular shape.
  Eint SetWengenCollidingFlowBoundary(FLOAT time, FLOAT CellLeftEdge[], FLOAT CellWidth[]);

  /*  RandomForcing tricks. */

  Eint AppendForcingToBaryonFields();
  Eint DetachForcingFromBaryonFields();

  Eint AddField(Eint FieldType);
  Eint DeleteObsoleteFields(Eint *ObsoleteFields, Eint NumberOfObsoleteFields);
};

Eint InitializeGalaxySimulationRPSWindTable();

#endif
