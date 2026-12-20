
/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE MHD BLAST GRID)
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:  See MHDBlastInitialize.C for parameters
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "DebugTools.h"
#include "phys_constants.h"

Real blaststyle(int i, int j, int k, int InitStyle, FLOAT BlastCenterLocal[], Real Radius) {
  int which;
  Real iF, jF, kF;
  iF = (Real)i + 0.5;
  jF = (Real)j + 0.5;
  kF = (Real)k + 0.5;
  switch (InitStyle) {
    case 0:

      if ((iF - BlastCenterLocal[0]) * (iF - BlastCenterLocal[0]) +
              (jF - BlastCenterLocal[1]) * (jF - BlastCenterLocal[1]) +
              (kF - BlastCenterLocal[2]) * (kF - BlastCenterLocal[2]) >=
          Radius * Radius) {
        which = 0;

      } else {
        which = 1;
      }

      break;

    case 1:

      if (fabs(iF - BlastCenterLocal[0]) >= Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 2:

      if (fabs(jF - BlastCenterLocal[1]) >= Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 3:

      if (fabs(kF - BlastCenterLocal[2]) >= Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 40:

      if ((kF - BlastCenterLocal[2]) * (kF - BlastCenterLocal[2]) +
              (jF - BlastCenterLocal[1]) * (jF - BlastCenterLocal[1]) >=
          Radius * Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 41:

      if ((kF - BlastCenterLocal[2]) * (kF - BlastCenterLocal[2]) +
              (iF - BlastCenterLocal[0]) * (iF - BlastCenterLocal[0]) >=
          Radius * Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 42:

      if ((iF - BlastCenterLocal[0]) * (iF - BlastCenterLocal[0]) +
              (jF - BlastCenterLocal[1]) * (jF - BlastCenterLocal[1]) >=
          Radius * Radius) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    case 9:
      //A region below Center in x
      if (iF < BlastCenterLocal[0]) {
        which = 0;
      } else {
        which = 1;
      }
      break;
    case 10:
      //A region below Center in x
      if (jF < BlastCenterLocal[1]) {
        which = 0;
      } else {
        which = 1;
      }
      break;
    case 11:
      //A region below Center in x
      if (kF < BlastCenterLocal[2]) {
        which = 0;
      } else {
        which = 1;
      }
      break;

    default:
      which = -1;
      enzo::print(stderr, "MHDBlast: Invalid Init Style {}\n", InitStyle);
      break;

  }  //switch

  return which;
}  //blaststyle

void eigen(Real d, Real vx, Real vy, Real vz, Real bx, Real by, Real bz, Real eng, Real right[][7])
//, float Speeds[])
{
  //Eigen vectors taken from Ryu & Jones, ApJ 442:228-258, 1995
  //Normalization starting on p. 231.
  Real p;
  Real bp = 0.5 * (bx * bx + by * by + bz * bz);
  Real sqrt2 = sqrt(2.0);
  Real sqrt2i = 1.0 / sqrt2;
  Real sqrtD = sqrt(d);
  Real sqrtDi = 1.0 / sqrtD;
  Real sbx = enzo::sign(bx);
  Real og1 = 1.0 / (Gamma - 1);

  if (!(HydroMethod == MHD_Li && EOSType == 3)) {
    p = (Gamma - 1) *
        (eng - 0.5 * d * (vx * vx + vy * vy + vz * vz) - 0.5 * (bx * bx + by * by + bz * bz));
  } else {
    p = IsothermalSoundSpeed * IsothermalSoundSpeed * d;
  }

  //compute wave speeds
  Real aa;
  if (!(HydroMethod == MHD_Li && EOSType == 3)) {
    aa = sqrt(Gamma * p / d);
  } else {
    aa = IsothermalSoundSpeed;
  }
  Real cs = sqrt(0.5 * (aa * aa + 2 * bp / d -
                        sqrt(pow((aa * aa + 2 * bp / d), 2) - 4 * aa * aa * bx * bx / d)));
  Real ca = sqrt(bx * bx / d);
  Real cf = sqrt(0.5 * (aa * aa + 2 * bp / d +
                        sqrt(pow((aa * aa + 2 * bp / d), 2) - 4 * aa * aa * bx * bx / d)));

  //compute ancilary values
  //The normalization of alph_f may change. This normalization uses Ryu
  //& Jones, but Balsara may be more robust.
  Real betay, betaz, alph_f, alph_s, bt;

  if ((by == 0.0) && (bz == 0.0)) {
    betay = sqrt2i;
    betaz = sqrt2i;
    alph_f = 1;
    alph_s = 1;
  } else {
    bt = sqrt(by * by + bz * bz);
    betay = by / bt;
    betaz = bz / bt;
    alph_f = sqrt((cf * cf - ca * ca) / (cf * cf - cs * cs));
    alph_s = sqrt((cf * cf - aa * aa) / (cf * cf - cs * cs));
  }

  //the vectors

  //fast, left
  right[0][0] = alph_f;
  right[1][0] = ((HydroMethod == MHD_Li && EOSType == 3))
                    ? 0
                    : alph_f * 0.5 * (vx * vx + vy * vy + vz * vz) + alph_f * cf * cf * og1 -
                          alph_f * cf * vx + alph_s * ca * sbx * (betay * vy + betaz * vz) +
                          (Gamma - 2) * og1 * alph_f * (cf * cf - aa * aa);
  right[2][0] = alph_f * (vx - cf);
  right[3][0] = alph_f * vy + alph_s * betay * ca * sbx;
  right[4][0] = alph_f * vz + alph_s * betaz * ca * sbx;
  right[5][0] = alph_s * betay * cf * sqrtDi;
  right[6][0] = alph_s * betaz * cf * sqrtDi;

  //alfven][left
  right[0][1] = 0;
  right[1][1] = ((HydroMethod == MHD_Li && EOSType == 3)) ? 0 : 1 * (betaz * vy - betay * vz) * sbx;
  right[2][1] = 0;
  right[3][1] = 1 * betaz * sbx;
  right[4][1] = -1 * betay * sbx;
  right[5][1] = betaz * sqrtDi;
  right[6][1] = -betay * sqrtDi;

  //slow,left
  right[0][2] = alph_s;
  right[1][2] = ((HydroMethod == MHD_Li && EOSType == 3))
                    ? 0
                    : alph_s * 0.5 * (vx * vx + vy * vy + vz * vz) + alph_s * cs * cs * og1 -
                          alph_s * cs * vx - alph_f * aa * sbx * (betay * vy + betaz * vz) +
                          (Gamma - 2) * og1 * alph_s * (cs * cs - aa * aa);
  right[2][2] = alph_s * (vx - cs);
  right[3][2] = alph_s * vy - alph_f * betay * aa * sbx;
  right[4][2] = alph_s * vz - alph_f * betaz * aa * sbx;
  right[5][2] = -alph_f * betay * aa * aa * sqrtDi / cf;
  right[6][2] = -alph_f * betaz * aa * aa * sqrtDi / cf;

  //entropy (no entropy wave in isothermal MHD.)(Or hydro,for that matter)
  if ((HydroMethod == MHD_Li && EOSType == 3)) {
    right[0][3] = 1;
    right[1][3] = 0.5 * (vx * vx + vy * vy + vz * vz);
    right[2][3] = vx;
    right[3][3] = vy;
    right[4][3] = vz;
    right[5][3] = 0;
    right[6][3] = 0;
  } else {
    right[0][3] = 0;
    right[1][3] = 0;
    right[2][3] = 0;
    right[3][3] = 0;
    right[4][3] = 0;
    right[5][3] = 0;
    right[6][3] = 0;
  }

  //slow,right
  right[0][4] = alph_s;
  right[1][4] = ((HydroMethod == MHD_Li && EOSType == 3))
                    ? 0
                    : alph_s * 0.5 * (vx * vx + vy * vy + vz * vz) + alph_s * cs * cs * og1 +
                          alph_s * cs * vx + alph_f * aa * sbx * (betay * vy + betaz * vz) +
                          (Gamma - 2) * og1 * alph_s * (cs * cs - aa * aa);
  right[2][4] = alph_s * (vx + cs);
  right[3][4] = alph_s * vy + alph_f * betay * aa * sbx;
  right[4][4] = alph_s * vz + alph_f * betaz * aa * sbx;
  right[5][4] = -alph_f * betay * aa * aa * sqrtDi / cf;
  right[6][4] = -alph_f * betaz * aa * aa * sqrtDi / cf;

  //alfven,right
  right[0][5] = 0;
  right[1][5] =
      ((HydroMethod == MHD_Li && EOSType == 3)) ? 0 : -1 * (betaz * vy - betay * vz) * sbx;
  right[2][5] = 0;
  right[3][5] = -1 * betaz * sbx;
  right[4][5] = +1 * betay * sbx;
  right[5][5] = betaz * sqrtDi;
  right[6][5] = -betay * sqrtDi;

  //fast, right
  right[0][6] = alph_f;
  right[1][6] = ((HydroMethod == MHD_Li && EOSType == 3))
                    ? 0
                    : alph_f * 0.5 * (vx * vx + vy * vy + vz * vz) + alph_f * cf * cf * og1 +
                          alph_f * cf * vx - alph_s * ca * sbx * (betay * vy + betaz * vz) +
                          (Gamma - 2) * og1 * alph_f * (cf * cf - aa * aa);
  right[2][6] = alph_f * (vx + cf);
  right[3][6] = alph_f * vy - alph_s * betay * ca * sbx;
  right[4][6] = alph_f * vz - alph_s * betaz * ca * sbx;
  right[5][6] = alph_s * betay * cf * sqrtDi;
  right[6][6] = alph_s * betaz * cf * sqrtDi;
}

int grid::MHDBlastInitializeGrid(Real DensityA, Real DensityB, Real EnergyA, Real EnergyB,
                                 Real VelocityA[], Real VelocityB[], Real BA[], Real BB[],
                                 Real MetalDensityA, Real MetalDensityB, int UseMetal,
                                 Real MetalOffsetInX, Real Radius, Real MHDBlastCenter[],
                                 int LongDimension, Real PerturbAmplitude, int PerturbMethod,
                                 Real PerturbWavelength[], int InitStyle)

{
  //Every processor needs to know this for every grid,
  //WHETHER OR NOT IT HAS THE DATA.

  Real zscale;

  if (PerturbMethod == 100)
    srand(3449653);  //please don't change this number.

  enzo::print(stderr, "GridDim {} {} {}\n", GridDimension[0], GridDimension[1], GridDimension[2]);
  const enzo::init::FieldSchema schema =
      enzo::init::BuildMHDBlastLoopFieldSchema(WritePotential != 0, UseMetal != 0);
  this->ApplyFieldSchema(schema);
  const int MetalNum = schema.find(Metallicity);

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  //Parameters

  int i, j, k, field, size = 1, index, index2, dim, which = 0;
  Real value = 0.0, Xp = 0.0;

  // Declare and initialize all fields.
  int InitStartIndex[3] = {0, 0, 0};
  int InitEndIndex[3] = {GridDimension[0] - 1, GridDimension[1] - 1, GridDimension[2] - 1};
  Real fraction = 0.0;  //Linear combination fraction of FieldA and FieldB
  FLOAT BlastCenterLocal[3];

  this->AllocateGrids();

  //
  // Hack for tests of random forcing.
  //
  for (dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  if (RandomForcing == TRUE) {
    for (dim = 0; dim < GridRank; dim++) {
      RandomForcingField[dim] = new Real[size];
      for (i = 0; i < size; i++)
        RandomForcingField[dim][i] = 1.0;
    }
  }

  //
  //  Center Definition.  BlastCenterLocal  is in DataStructure units
  //  MHDBlastCenter is in Physical Units.
  //
  //

  for (i = 0; i < GridRank; i++) {
    BlastCenterLocal[i] = MHDBlastCenter[i];
    BlastCenterLocal[i] -= CellLeftEdge[i][0];
    BlastCenterLocal[i] /= CellWidth[i][0];
  }
  for (i = GridRank; i < 3; i++)
    BlastCenterLocal[i] = 0;

  Radius /= CellWidth[LongDimension][0];

  enzo::print(stderr, "Center {:f} {:f} {:f}, Radius, {:f}\n", BlastCenterLocal[0],
              BlastCenterLocal[1], BlastCenterLocal[2], Radius);

  //Variable names.
  int Eeng, Eden, Ev[3], Egas, BxNum = 0, ByNum = 1, BzNum = 2;
  int max_velocity_index = 3;  //( (UseMHD || UseMHDCT ) ) ? 3 : GridRank;
  this->IdentifyPhysicalQuantities(Eden, Egas, Ev[0], Ev[1], Ev[2], Eeng, BxNum, ByNum, BzNum);

  //For characteristic advection.  Right[field][wave]
  //8x = Square Wave.
  //7x = Sine Wave.
  //x:
  //0 left fast
  //1 left Alfven
  //2 left Slow
  //3 contact
  //4 right slow
  //5 right alfven
  //6 right fast
  Real Right[7][7], Pos = 0.0, Amp = 0.0;

  int B2num = 1, B3num = 2, wave = 1, Map[8];
  for (i = 0; i < 7; i++)
    for (j = 0; j < 7; j++)
      Right[i][j] = 10 * i + j;

  if (PerturbMethod >= 70 && PerturbMethod <= 90) {
    switch (PerturbMethod) {
      case 80:
      case 70:
        wave = 0;
        break;
      case 81:
      case 71:
        wave = 1;
        break;
      case 82:
      case 72:
        wave = 2;
        break;
      case 83:
      case 73:
        wave = 3;
        break;
      case 84:
      case 74:
        wave = 4;
        break;
      case 85:
      case 75:
        wave = 5;
        break;
      case 86:
      case 76:
        wave = 6;
        break;
    }

    B2num = (InitStyle == 1) ? 1 : (InitStyle == 2) ? 2 : (InitStyle == 3) ? 0 : -2;
    B3num = (InitStyle == 1) ? 2 : (InitStyle == 2) ? 0 : (InitStyle == 3) ? 1 : -2;

    //Assuming cyclic permutation
    switch (InitStyle) {
        //Map[ baryon field index ] = EigenVector index
        //Long axis get's the "x" component of the eigen vector.
      case 1:
        B2num = 1;
        B3num = 2;
        Map[Ev[0]] = 2;
        Map[Ev[1]] = 3;
        Map[Ev[2]] = 4;
        break;
      case 2:
        B2num = 2;
        B3num = 0;
        Map[Ev[0]] = 4;
        Map[Ev[1]] = 2;
        Map[Ev[2]] = 3;
        break;
      case 3:
        B2num = 0;
        B3num = 1;
        Map[Ev[0]] = 3;
        Map[Ev[1]] = 4;
        Map[Ev[2]] = 2;
        break;
    }
    Map[Eden] = 0;
    if (!(HydroMethod == MHD_Li && EOSType == 3))
      Map[Eeng] = 1;
    if (B2num == -2)
      ENZO_FAIL("please choose InitStyle = 1,2,3 for perturbations along x,y,z.");

    //Eigen value order is {rho, eng, vx,vy,vz,by,bz}
    //or the proper permutation for the current problem.
    eigen(DensityA, VelocityA[0], VelocityA[1], VelocityA[2], BA[InitStyle - 1], BA[B2num],
          BA[B3num], EnergyA, Right);

    for (field = 0; field < 7; field++)
      enzo::print(stderr, "EigenVector[{}][{}] {:f} \n", field, wave, Right[field][wave]);
    enzo::print(stderr, "EigenVector: B2 {} B3 {} \n", B2num, B3num);
  }

  //
  //Set up BaryonField and Centered Magnetic fields.
  //Add perturbation if necessary.
  //

  for (k = InitStartIndex[2]; k <= InitEndIndex[2]; k++)
    for (j = InitStartIndex[1]; j <= InitEndIndex[1]; j++)
      for (i = InitStartIndex[0]; i <= InitEndIndex[0]; i++) {
        index = i + GridDimension[0] * (j + GridDimension[1] * k);

        switch (InitStyle) {
            //most cases dealt with in the 'default' value, by the blaststyle() routine.
          case 5:
          case 6:
          case 7:
          case 8:
            // Misc tests

            which = 2;
            if (InitStyle == 5)
              value = 10 * (i - NumberOfGhostZones) + 100 * (j - NumberOfGhostZones) +
                      1000 * (k - NumberOfGhostZones);
            if (InitStyle == 6)
              value = i;
            if (InitStyle == 7)
              value = j;
            if (InitStyle == 8)
              value = k;

            BaryonField[0][index] = value + 0;
            BaryonField[1][index] = value + 1;
            BaryonField[2][index] = value + 2;
            BaryonField[3][index] = value + 3;
            if (!(HydroMethod == MHD_Li && EOSType == 3))
              BaryonField[4][index] = value + 4;
            if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE ||
                enzo::hydro::is_mhd(HydroMethod) == TRUE) {
              BaryonField[BxNum][index] = value + 5;
              BaryonField[ByNum][index] = value + 6;
              BaryonField[BzNum][index] = value + 7;
            }

            break;
          case 9:
            which = 2;
            BaryonField[Eden][index] = 0;
            BaryonField[Ev[0]][index] = i - NumberOfGhostZones;
            BaryonField[Ev[1]][index] = j - NumberOfGhostZones;
            BaryonField[Ev[2]][index] = k - NumberOfGhostZones;
            ;
            break;

          default:
            which = 0;
            fraction = blaststyle(i, j, k, InitStyle, BlastCenterLocal, Radius);
            if (fraction == -1)
              ENZO_FAIL("MHDBlastInitializeGrid: problem with cell centered blast style.");
            break;

        }  //switch Init Style

        if (which == 0) {
          BaryonField[Eden][index] = (1 - fraction) * DensityA + fraction * DensityB;
          if (!(HydroMethod == MHD_Li && EOSType == 3))
            BaryonField[Eeng][index] = (1 - fraction) * EnergyA + fraction * EnergyB;
          BaryonField[Ev[0]][index] = (1 - fraction) * VelocityA[0] + fraction * VelocityB[0];
          if (GridRank > 1 || enzo::hydro::is_mhd_ct(HydroMethod) == TRUE)
            BaryonField[Ev[1]][index] = (1 - fraction) * VelocityA[1] + fraction * VelocityB[1];
          if (GridRank > 2 || enzo::hydro::is_mhd_ct(HydroMethod) == TRUE)
            BaryonField[Ev[2]][index] = (1 - fraction) * VelocityA[2] + fraction * VelocityB[2];
          if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE ||
              enzo::hydro::is_mhd(HydroMethod) == TRUE) {
            BaryonField[BxNum][index] = (1 - fraction) * BA[0] + fraction * BB[0];
            BaryonField[ByNum][index] = (1 - fraction) * BA[1] + fraction * BB[1];
            BaryonField[BzNum][index] = (1 - fraction) * BA[2] + fraction * BB[2];
          }
          if (UseMetal) {
            int metal_index = index - (GridDimension[0] + 2 * NumberOfGhostZones) * MetalOffsetInX;
            if (metal_index < 0)
              metal_index += GridDimension[0];
            BaryonField[MetalNum][metal_index] =
                (1 - fraction) * MetalDensityA + fraction * MetalDensityB;
          }

        } else {
          continue;
        }

        switch (PerturbMethod) {
          case 1:
            BaryonField[Ev[0]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);

            BaryonField[Ev[1]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
            break;

            //Plane Symmetric
          case 2:

            if (k == InitStartIndex[2]) {
              BaryonField[Ev[0]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
              BaryonField[Ev[1]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
            } else {
              index2 = i + GridDimension[0] * (j + GridDimension[1] * InitStartIndex[2]);
              BaryonField[Ev[0]][index] = BaryonField[Ev[0]][index2];
              BaryonField[Ev[1]][index] = BaryonField[Ev[1]][index2];
            }

            break;

          case 3:

            if (k == InitStartIndex[2]) {
              int modi = i % (int)PerturbWavelength[0];
              int modj = j % (int)PerturbWavelength[1];

              if (modi == 0 && modj == 0) {
                BaryonField[Ev[0]][index] +=
                    PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
                BaryonField[Ev[1]][index] +=
                    PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
              } else {
                index2 = i - modi + GridDimension[0] * (j - modj + GridDimension[1] * k);
                BaryonField[Ev[0]][index] = BaryonField[Ev[0]][index2];
                BaryonField[Ev[1]][index] = BaryonField[Ev[1]][index2];
              }

            } else {
              index2 = i + GridDimension[0] * (j + GridDimension[1] * InitStartIndex[2]);
              BaryonField[Ev[0]][index] = BaryonField[Ev[0]][index2];
              BaryonField[Ev[1]][index] = BaryonField[Ev[1]][index2];
            }
            break;

            //Plane Symmetric, energy preserving
          case 7:
            if (!(HydroMethod == MHD_Li && EOSType == 3)) {
              BaryonField[Eeng][index] -=
                  0.5 * (BaryonField[Ev[0]][index] * BaryonField[Ev[0]][index] +
                         BaryonField[Ev[1]][index] * BaryonField[Ev[1]][index]);
            }
            if (k == InitStartIndex[2]) {
              BaryonField[Ev[0]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
              BaryonField[Ev[1]][index] += PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
            } else {
              index2 = i + GridDimension[0] * (j + GridDimension[1] * InitStartIndex[2]);
              BaryonField[Ev[0]][index] = BaryonField[Ev[0]][index2];
              BaryonField[Ev[1]][index] = BaryonField[Ev[1]][index2];
            }

            if (!(HydroMethod == MHD_Li && EOSType == 3)) {
              BaryonField[Eeng][index] +=
                  0.5 * (BaryonField[Ev[0]][index] * BaryonField[Ev[0]][index] +
                         BaryonField[Ev[1]][index] * BaryonField[Ev[1]][index]);
            }
            break;

          case 4:
          case 5:
          case 6:

            Xp = (Real)(i - GridStartIndex[0]) / GridDimension[0] *
                     (GridRightEdge[0] - GridLeftEdge[0]) +
                 GridLeftEdge[0] + 0.5 * CellWidth[0][i];

            BaryonField[Ev[1]][index] += PerturbAmplitude * sin(2 * pi * Xp / PerturbWavelength[1]);
            break;

          case 8:
            //Z velocity perturbation, as in Stone & Gardiner 2007 Rayleigh Taylor
            index2 = i + GridDimension[0] * (j + GridDimension[1] * k);
            BaryonField[Ev[2]][index] = PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX)-.5);
            zscale = (1.0 * k - BlastCenterLocal[2]) / (InitEndIndex[2] - InitStartIndex[2]);
            BaryonField[Ev[2]][index] *= 1 + cos(2 * pi * zscale);
            break;

          case 9:
            index2 = i + GridDimension[0] * (j + GridDimension[1] * k);
            BaryonField[Ev[2]][index] = PerturbAmplitude * (j % 3 - 1);
            break;

            //Characteristics.  Sine wave
          case 70:
          case 71:
          case 72:
          case 73:
          case 74:
          case 75:
          case 76:

            //characteristic advection

            if (InitStyle == 1) {
              Pos = (Real)(i - GridStartIndex[0]) / (GridDimension[0] - 2 * NumberOfGhostZones) *
                        (GridRightEdge[0] - GridLeftEdge[0]) +
                    GridLeftEdge[0] + 0.5 * CellWidth[0][i];
            } else if (InitStyle == 2 && GridRank > 1) {
              Pos = (Real)(j - GridStartIndex[1]) / (GridDimension[1] - 2 * NumberOfGhostZones) *
                        (GridRightEdge[1] - GridLeftEdge[1]) +
                    GridLeftEdge[1] + 0.5 * CellWidth[1][j];
            } else if (InitStyle == 3 && GridRank > 2) {
              Pos = (Real)(k - GridStartIndex[2]) / (GridDimension[2] - 2 * NumberOfGhostZones) *
                        (GridRightEdge[2] - GridLeftEdge[2]) +
                    GridLeftEdge[2] + 0.5 * CellWidth[2][k];
            }
            Amp = sin(2 * pi * Pos);

            //Make the velocity into momentum
            for (field = 0; field < 3; field++)
              BaryonField[Ev[field]][index] *= BaryonField[Eden][index];
            BaryonField[Eeng][index] *= BaryonField[Eden][index];

            for (field = 0; field < NumberOfBaryonFields; field++) {
              BaryonField[field][index] += PerturbAmplitude * Right[Map[field]][wave] * Amp;
            }

            if (enzo::hydro::is_mhd(HydroMethod) || enzo::hydro::is_mhd_ct(HydroMethod)) {
              BaryonField[B2num + BxNum][index] += PerturbAmplitude * Right[5][wave] * Amp;
              BaryonField[B3num + BxNum][index] += PerturbAmplitude * Right[6][wave] * Amp;
            }

            //Make the momentum into velocity
            for (field = 0; field < 3; field++)
              BaryonField[Ev[field]][index] /= BaryonField[Eden][index];
            BaryonField[Eeng][index] /= BaryonField[Eden][index];

            break;

          //Characteristics: Step Function
          case 80:
          case 81:
          case 82:
          case 83:
          case 84:
          case 85:
          case 86:
            Amp = 1 - fraction * 2;

            //Make the velocity into momentum
            for (field = 0; field < max_velocity_index; field++)
              BaryonField[Ev[field]][index] *= BaryonField[Eden][index];
            BaryonField[Eeng][index] *= BaryonField[Eden][index];

            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldType[field] > Velocity3 || FieldType[field] == InternalEnergy)
                continue;
              BaryonField[field][index] += Amp * PerturbAmplitude * Right[Map[field]][wave];
            }
            if (enzo::hydro::is_mhd(HydroMethod) || enzo::hydro::is_mhd_ct(HydroMethod)) {
              BaryonField[B2num + BxNum][index] += Amp * PerturbAmplitude * Right[5][wave];
              BaryonField[B3num + BxNum][index] += Amp * PerturbAmplitude * Right[6][wave];
            }

            //Make the momentum  into velocity
            for (field = 0; field < max_velocity_index; field++)
              BaryonField[Ev[field]][index] /= BaryonField[Eden][index];
            BaryonField[Eeng][index] /= BaryonField[Eden][index];

            break;

          case 100:
            for (field = 0; field < 3; field++)
              BaryonField[Ev[field]][index] *= PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX));
            BaryonField[Eden][index] *= PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX));
            break;

          default:
            break;
        }

      }  //end baryonfield initialize

  //
  // MagneticField Initialize.
  //

  if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE)
    for (field = 0; field < 3; field++) {
      for (k = 0; k < MagneticDims[field][2]; k++)
        for (j = 0; j < MagneticDims[field][1]; j++)
          for (i = 0; i < MagneticDims[field][0]; i++) {
            index = i + MagneticDims[field][0] * (j + MagneticDims[field][1] * k);

            switch (InitStyle) {
              case 5:
              case 6:
              case 7:
              case 8:

                which = 2;

                if (InitStyle == 5)
                  value = 10 * i + 100 * j + 1000 * k;
                if (InitStyle == 6)
                  value = i;
                if (InitStyle == 7)
                  value = j;
                if (InitStyle == 8)
                  value =
                      ((field == 0) ? 1.0 : ((field == 1) ? i * j : ((field == 2) ? 0.0 : 3000)));
                MagneticField[field][index] = value + 0 * field;

                break;

              case 9:
                //nothing to be done for this.
                break;

              default:
                which = 0;
                fraction = blaststyle(i, j, k, InitStyle, BlastCenterLocal, Radius);

                if (fraction == -1)
                  ENZO_FAIL("MHDBlastInitializeGrid: problem with Face Centered blast style.");
                break;

            }  //Init Style switch

            if (which == 0) {
              MagneticField[field][index] = (1 - fraction) * BA[field] + fraction * BB[field];
            } else
              continue;

            switch (PerturbMethod) {
              case 1:
              case 2:
              case 3:
              case 4:
              case 5:
              case 6:
                //These only modify the velocity.
                break;

                //Characteristics.  Sine wave
              case 70:
              case 71:
              case 72:
              case 73:
              case 74:
              case 75:
              case 76:

                //characteristic advection

                if (InitStyle == 1) {
                  Pos = (Real)(i - GridStartIndex[0]) /
                            (GridDimension[0] - 2 * NumberOfGhostZones) *
                            (GridRightEdge[0] - GridLeftEdge[0]) +
                        GridLeftEdge[0] + 0.5 * CellWidth[0][i];
                } else if (InitStyle == 2 && GridRank > 1) {
                  Pos = (Real)(j - GridStartIndex[1]) /
                            (GridDimension[1] - 2 * NumberOfGhostZones) *
                            (GridRightEdge[1] - GridLeftEdge[1]) +
                        GridLeftEdge[1] + 0.5 * CellWidth[1][j];
                } else if (InitStyle == 3 && GridRank > 2) {
                  Pos = (Real)(k - GridStartIndex[2]) /
                            (GridDimension[2] - 2 * NumberOfGhostZones) *
                            (GridRightEdge[2] - GridLeftEdge[2]) +
                        GridLeftEdge[2] + 0.5 * CellWidth[2][k];
                }
                Amp = sin(2 * pi * Pos);
                //Amp = (which == 0)?-1:1;

                if (field == B2num)
                  MagneticField[B2num][index] += PerturbAmplitude * Right[5][wave] * Amp;
                if (field == B3num)
                  MagneticField[B3num][index] += PerturbAmplitude * Right[6][wave] * Amp;
                break;

                //Characteristics: Step Function
              case 80:
              case 81:
              case 82:
              case 83:
              case 84:
              case 85:
              case 86:

                Amp = 1 - 2 * fraction;

                if (field == B2num)
                  MagneticField[B2num][index] += Amp * PerturbAmplitude * Right[5][wave];
                if (field == B3num)
                  MagneticField[B3num][index] += Amp * PerturbAmplitude * Right[6][wave];

                break;

              default:
                break;
            }

          }  //i,j,k
    }  //field

  int index_periodic, k1, j1, i1, do_periodic;
  if (enzo::hydro::is_mhd_ct(HydroMethod))
    for (field = 0; field < 3; field++)
      for (k = 0; k < ElectricDims[field][2]; k++)
        for (j = 0; j < ElectricDims[field][1]; j++)
          for (i = 0; i < ElectricDims[field][0]; i++) {
            index = i + ElectricDims[field][0] * (j + ElectricDims[field][1] * k);
            switch (PerturbMethod) {
              case 100:
                do_periodic = FALSE;
                ElectricField[field][index] = PerturbAmplitude * ((Real)rand() / (Real)(RAND_MAX));
                k1 = k;
                j1 = j;
                i1 = i;

                if (k >= GridEndIndex[2] && field != 2) {
                  k1 = k - (GridEndIndex[2] - GridStartIndex[2]);
                  do_periodic = TRUE;
                }
                if (j >= GridEndIndex[1] && field != 1) {
                  j1 = j - (GridEndIndex[1] - GridStartIndex[1]);
                  do_periodic = TRUE;
                }
                if (i >= GridEndIndex[0] && field != 0) {
                  i1 = i - (GridEndIndex[0] - GridStartIndex[0]);
                  do_periodic = TRUE;
                }
                if (do_periodic == TRUE) {
                  index_periodic = i1 + ElectricDims[field][0] * (j1 + ElectricDims[field][1] * k1);
                  ElectricField[field][index] = ElectricField[field][index_periodic];
                }
                break;

            }  //switch
          }

  if (PerturbMethod == 100 && enzo::hydro::is_mhd_ct(HydroMethod)) {
    this->MHD_Curl(GridStartIndex, GridEndIndex, 0);
    CenterMagneticField();
  }
  Real *DivB = NULL;
  MHD_Diagnose("Post Initialize Grid", DivB);

  if (DualEnergyFormalism)
    for (index = 0; index < size; index++)
      BaryonField[Egas][index] = BaryonField[Eeng][index] -
                                 0.5 * (BaryonField[Ev[0]][index] * BaryonField[Ev[0]][index] +
                                        BaryonField[Ev[1]][index] * BaryonField[Ev[1]][index] +
                                        BaryonField[Ev[2]][index] * BaryonField[Ev[2]][index]) -
                                 0.5 *
                                     (BaryonField[BxNum][index] * BaryonField[BxNum][index] +
                                      BaryonField[ByNum][index] * BaryonField[ByNum][index] +
                                      BaryonField[BzNum][index] * BaryonField[BzNum][index]) /
                                     BaryonField[Eden][index];

  return SUCCESS;
}
