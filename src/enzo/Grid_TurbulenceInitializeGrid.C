/***********************************************************************
/
/  GRID CLASS (INITIALIZE HYDRO/MHD/RADHYDRO TURBULENCE SIMULATION)
/
/  written by: Peng Wang
/  date:       September, 2007
/  modified1: Tom Abel, allow for parallel generations of ICs (Sept 2009)
/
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
#include "PhotonPackage.h"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

void Turbulence_Generator(Real **vel, int dim0, int dim1, int dim2, int ind, Real kmin, Real kmax,
                          Real dk, FLOAT **LeftEdge, FLOAT **CellWidth, int seed);

// Purpose:
//   Initialize a hydro, MHD (MHD_RK / MHD_CT), or radiative-transfer
//   turbulent molecular-cloud grid, including optional initial velocity
//   turbulence, zero-mean driving force field, primordial MultiSpecies
//   chemistry, and level-0 must-refine sink/dummy particles.
//
// Physics, Discretization & Units:
//   - Computes code-unit conversions via GetUnits (when UsePhysicalUnit is
//     set) and GravitationalConstant = 4*pi*G*MassUnits*TimeUnits^2 /
//     LengthUnits^3. Assumes an isothermal initial pressure
//     P = CloudDensity * CloudSoundSpeed^2 and queries EOS(..., EOSType, 1)
//     for CloudInternalEnergy.
//   - Inside CloudRadius (centered at (0.5, 0.5, 0.5)), CloudType 0..7
//     select uniform, Nakamura & Li (ApJ 662, 395), rotating uniform, or
//     flattened 1/r^2 density profiles with distinct exterior contrasts.
//   - For MHD, sets a uniform z-field InitialBField and adds
//     0.5 * InitialBField^2 / Density to TotalEnergy (preserving the
//     existing file convention) while zeroing PhiField for MHD_RK and
//     setting MagneticField[0] = 0 for MHD_CT.
//   - Turbulence_Generator builds a spectral-index-4.0 velocity field
//     added inside CloudRadius with TotalEnergy updated by (new_ke - old_ke);
//     for level > 0, CloudMachNumber acts as the velocity normalization
//     factor. The driving field (k in [3, 4], dk = 1) is shifted to zero
//     mean over active zones.
//   - PutSink 1..3 allocates PARTICLE_TYPE_MUST_REFINE particles on
//     level == 0 (3.415 M_sun single/64-lattice or 1.989e13 g dummy grid).
//
// Algorithm Steps:
//   Step 1: Validate RT/MultiSpecies, apply HydroRK field schema, resolve
//           field indices, and compute code units and GravitationalConstant.
//   Step 2: Early-return for non-owning ranks or schema-only pass; allocate
//           grid/RT fields, zeroed work arrays, and isothermal EOS state.
//   Step 3: Populate cloud/ambient density, velocity, energy, MHD, driving,
//           and primordial MultiSpecies fields cell by cell.
//   Step 4: Generate, normalize, and add the turbulent velocity field
//           inside CloudRadius with conservative kinetic-energy update.
//   Step 5: Generate the zero-mean driving force field on active zones,
//           copy to DrivingField1..3, and release temporary buffers.
//   Step 6: Create optional level-0 must-refine sink/dummy particles.
//
// MPI / OpenMP / GPU & Preconditions:
//   Step 1 executes on all MPI ranks before the ProcessorNumber check so
//   the global field schema stays consistent; Steps 2-6 run host-serial on
//   the owning rank. Temporary velocity/driving buffers are freed via
//   delete[] before Step 6.
int grid::TurbulenceInitializeGrid(Real CloudDensity, Real CloudSoundSpeed, FLOAT CloudRadius,
                                   Real CloudMachNumber, Real CloudAngularVelocity,
                                   Real InitialBField, int SetTurbulence, int CloudType,
                                   int TurbulenceSeed, int PutSink, int level,
                                   int SetBaryonFields) {
  // Step 1: Validate RT/MultiSpecies, register HydroRK field schema, and
  // resolve field indices (runs on all ranks before ownership return).

  int dim, i, j, k, l, n, size, igrid, activesize;
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0;

  if (RadiativeTransfer && (MultiSpecies < 1)) {
    enzo::print(stderr, "Grid_PhotonTestInitialize: Radiative Transfer but not MultiSpecies set");
    return FAIL;
  }

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.mhd_when_use_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  schema_opts.include_driving = true;
  schema_opts.include_grav_potential = true;
  schema_opts.include_accel_fields = true;
  // Map schema field slots; [[maybe_unused]] handles hydro-only configs.
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ivx = schema.find_or_zero(Velocity1);
  [[maybe_unused]] const int ivy = schema.find_or_zero(Velocity2);
  [[maybe_unused]] const int ivz = schema.find_or_zero(Velocity3);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);
  [[maybe_unused]] const int iBy = schema.find_or_zero(Bfield2);
  [[maybe_unused]] const int iBz = schema.find_or_zero(Bfield3);
  [[maybe_unused]] const int iPhi = schema.find_or_zero(PhiField);
  DeNum = schema.find_or_zero(ElectronDensity);
  HINum = schema.find_or_zero(HIDensity);
  HIINum = schema.find_or_zero(HIIDensity);
  HeINum = schema.find_or_zero(HeIDensity);
  HeIINum = schema.find_or_zero(HeIIDensity);
  HeIIINum = schema.find_or_zero(HeIIIDensity);
#ifdef TRANSFER
  if (RadiativeTransfer) {
    NumberOfPhotonPackages = 0;
    PhotonPackages.clear();
  }
#endif
  const int idrivex = schema.find_or_zero(DrivingField1);
  const int idrivey = schema.find_or_zero(DrivingField2);
  const int idrivez = schema.find_or_zero(DrivingField3);

  // Evaluate code-unit factors at Time and set 4*pi*G in code units.
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  double MassUnits = DensityUnits * pow(LengthUnits, 3);
  enzo::print("Mass Units = {:g} \n", MassUnits);
  enzo::print("Time Units = {:g} \n", TimeUnits);
  enzo::print("Density Units = {:g} \n", DensityUnits);

  GravitationalConstant =
      4.0 * pi * GravConst * MassUnits * pow(TimeUnits, 2) / pow(LengthUnits, 3);

  // Step 2: Return on non-owning ranks or schema-only pass; then allocate
  // grids, RT fields, scratch arrays, and the initial isothermal EOS state.

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (SetBaryonFields == 0)
    return SUCCESS;

  size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  AllocateGrids();

  /* Initialize radiation fields */
#ifdef TRANSFER
  if (this->InitializeRadiativeTransferFields() == FAIL) {
    enzo::print(stderr, "\nError in InitializeRadiativeTransferFields.\n");
    return FAIL;
  }
#endif

  Real *TurbulenceVelocity[3] = {NULL, NULL, NULL}, *DrivingField[3] = {NULL, NULL, NULL};
  Real CloudInternalEnergy = 0.0, CloudPressure = 0.0;
  activesize = 1;
  for (dim = 0; dim < GridRank; dim++) {
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);
  }

  for (dim = 0; dim < GridRank; dim++) {
    TurbulenceVelocity[dim] = new Real[size];
    DrivingField[dim] = new Real[size];
    for (n = 0; n < size; n++) {
      TurbulenceVelocity[dim][n] = 0.0;
      DrivingField[dim][n] = 0.0;
    }
  }

  /* Set density, rotational speed, internal energy and chemical species. */

  /* assume isothermal initially */

  CloudPressure = CloudDensity * pow(CloudSoundSpeed, 2);
  //  CloudInternalEnergy = pow(CloudSoundSpeed,2) / (Gamma - 1.0);
  Real h, cs, dpdrho, dpde;
  EOS(CloudPressure, CloudDensity, CloudInternalEnergy, h, cs, dpdrho, dpde, EOSType, 1);

  Real InitialFractionHII = 1.2e-5;
  Real InitialFractionHeII = 1.0e-14;
  Real InitialFractionHeIII = 1.0e-17;

  /* if (CloudType == 3) {
    CloudRadius = 10.0;
    } */

  // Step 3: Populate cloud/ambient hydro, MHD, driving, and MultiSpecies
  // fields with the cloud centered at (0.5, 0.5, 0.5).
  FLOAT xc = 0.5, yc = 0.5, zc = 0.5, xpos, ypos, x, y, z, r;
  Real Density, eint, Velx, Vely, Velz;
  n = 0;
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++, n++) {
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
        r = sqrt(pow(x - xc, 2) + pow(y - yc, 2) + pow(z - zc, 2));
        r = enzo::max(r, CellWidth[0][0]);

        xpos = x - xc;
        ypos = y - yc;

        /* compute the azimuthal angle */

        Velx = Vely = Velz = 0.0;

        // default values:
        Density = CloudDensity;
        eint = CloudInternalEnergy;

        if (r < CloudRadius) {
          /* Type 0: uniform cloud, 7: uniform cloud (only turb k=1-2) */

          if (CloudType == 0 || CloudType == 7) {
            Density = CloudDensity;
            eint = CloudInternalEnergy;
          }

          /* Type 1: cloud density profile is the same as that of Nakamura & Li, ApJ, 662, 395 */

          if (CloudType == 1) {
            Density = CloudDensity / (1.0 + pow(3.0 * r / CloudRadius, 2));
            eint = CloudInternalEnergy;
            Velx = -CloudAngularVelocity * ypos;
            Vely = CloudAngularVelocity * xpos;
            /*else {
	      Velx = -CloudAngularVelocity * (CloudRadius-r) * 1.5 / CloudRadius * ypos;
	      Vely =  CloudAngularVelocity * (CloudRadius-r) * 1.5 / CloudRadius * xpos;
	      }*/
          }

          /* Type 2: cloud density is uniform sphere embeded in low density medium */

          if (CloudType == 2) {
            Density = CloudDensity;
            eint = CloudInternalEnergy;
            Velx = -CloudAngularVelocity * ypos;
            Vely = CloudAngularVelocity * xpos;
          }

          /* Type 3: flattened 1/r^2 profile without ambient medium. */

          if (CloudType == 3) {
            Density = CloudDensity / (1.0 + pow(6.0 * r / CloudRadius, 2));
            eint = CloudInternalEnergy;
          }

          /* Type 4: 1/r^2 profile with a smaller core.
	     This is a model for massive star formation with a seed
	     protostar in the center */

          if (CloudType == 4) {
            Density = 4.2508525 * CloudDensity / (1.0 + pow(9.0 * r / CloudRadius, 2));
            eint = CloudInternalEnergy;
            Velx = -CloudAngularVelocity * ypos;
            Vely = CloudAngularVelocity * xpos;
          }

          if (CloudType == 5) {
            Real drho = rand();
            drho = 0.0;  //drho/RAND_MAX;
            if (r < 5) {
              Density = CloudDensity * (1.0 + 0.1 * drho);
            } else {
              Density = CloudDensity / pow(r / 0.05, 2) * (1.0 + 0.1 * drho);
            }
            eint = CloudInternalEnergy / (1.0 + 0.1 * drho);
          }

          /* Type 6: flattened 1/r^2 profile with large core and with ambient medium. */

          if (CloudType == 6) {
            Density = 1.0522054 * CloudDensity / (1.0 + pow(4.0 * r / CloudRadius, 2));
            eint = CloudInternalEnergy;
          }

        } else {
          if (CloudType == 0 || CloudType == 7) {
            Density = CloudDensity / 100.0;
            eint = CloudInternalEnergy * 100.;
          }

          if (CloudType == 1) {
            Density = CloudDensity / 20.0;
            eint = CloudInternalEnergy;
          }

          if (CloudType == 2) {
            Density = CloudDensity / 10.0;
            eint = CloudInternalEnergy * 10.0;
          }

          if (CloudType == 3) {
            Density = enzo::max(DensityUnits, CloudDensity / (1.0 + pow(6.0 * r / CloudRadius, 2)));
            eint = CloudInternalEnergy;
          }

          if (CloudType == 4) {
            Density = enzo::max(DensityUnits,
                                0.5 * 4.25 * CloudDensity / (1.0 + pow(9.0 * r / CloudRadius, 2)));
            eint = CloudInternalEnergy * 200.0;  //400.0;
          }

          if (CloudType == 6) {
            //Density = max(DensityUnits, 0.5*CloudDensity/(1.0 + pow(4.0*r/CloudRadius,2)));
            Density = 0.1 * CloudDensity / (1.0 + pow(4.0, 2));
            eint = CloudInternalEnergy * 100.0;  //400.0;
          }
        }

        BaryonField[iden][n] = Density;
        //	BaryonField[ColourNum][n] = Density*0.018477;
        BaryonField[ivx][n] = Velx;
        BaryonField[ivy][n] = Vely;
        BaryonField[ivz][n] = Velz;
        BaryonField[ietot][n] = eint;
        if (HydroMethod != Zeus_Hydro)
          BaryonField[ietot][n] += 0.5 * (Velx * Velx + Vely * Vely + Velz * Velz);
        if (DualEnergyFormalism) {
          BaryonField[ieint][n] = eint;
        }

        if (Velx != 0.0)
          enzo::print("    PROBLEM!!!! eint = {:g}, Velx = {:g}, Vely = {:g}, Velz = {:g} \n", eint,
                      Velx, Vely, Velz);

        if (enzo::hydro::is_mhd(HydroMethod)) {
          BaryonField[iBx][n] = 0.0;  //-InitialBField*sinphi;
          BaryonField[iBy][n] = 0.0;  //InitialBField*sintheta;
          BaryonField[iBz][n] = InitialBField;
          BaryonField[ietot][n] += 0.5 * pow(InitialBField, 2) / Density;
        }
        if (HydroMethod == MHD_RK) {
          BaryonField[iPhi][n] = 0.0;
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          MagneticField[0][n] = 0.0;
          BaryonField[iBy][n] = 0.0;
          BaryonField[iBz][n] = InitialBField;
        }

        if (UseDrivingField) {
          BaryonField[idrivex][n] = 0.0;
          BaryonField[idrivey][n] = 0.0;
          BaryonField[idrivez][n] = 0.0;
        }

        if (MultiSpecies > 0) {
          BaryonField[HIINum][n] =
              InitialFractionHII * CoolData.HydrogenFractionByMass * BaryonField[iden][n];
          BaryonField[HeIINum][n] = InitialFractionHeII * BaryonField[iden][n] * 4.0 *
                                    (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeIIINum][n] = InitialFractionHeIII * BaryonField[iden][n] * 4.0 *
                                     (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeINum][n] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[iden][n] -
                                   BaryonField[HeIINum][n] - BaryonField[HeIIINum][n];

          /*if (MultiSpecies > 1) {
            BaryonField[HMNum][n] = InitialFractionHM*
              BaryonField[HIINum][n]* pow(temperature,float(0.88));
            BaryonField[H2IINum][n] = InitialFractionH2II*
              2.0*BaryonField[HIINum][n]* pow(temperature,float(1.8));
            BaryonField[H2INum][n] = InitialFractionH2I*
              BaryonField[0][n]*CoolData.HydrogenFractionByMass*pow(301.0,5.1);
	      }*/

          BaryonField[HINum][n] =
              CoolData.HydrogenFractionByMass * BaryonField[iden][n] - BaryonField[HIINum][n];

          //if (MultiSpecies > 1)
          // BaryonField[HINum][n] -= BaryonField[HMNum][n]
          //  + BaryonField[H2IINum][n]
          //  + BaryonField[H2INum][n];

          /* electron "density": n_e * m_p */

          BaryonField[DeNum][n] = BaryonField[HIINum][n] + 0.25 * BaryonField[HeIINum][n] +
                                  0.5 * BaryonField[HeIIINum][n];

          //if (MultiSpecies > 1)
          //BaryonField[DeNum][n] += 0.5*BaryonField[H2IINum][n] -
          //  BaryonField[HMNum][n];
        }
      }
    }
  }

  // Step 4: Generate, normalize, and add the turbulent velocity spectrum
  // inside CloudRadius, updating TotalEnergy by (new_ke - old_ke).

  if (SetTurbulence) {
    Real k1 = 0.0, k2 = 0.0, dk = 0.0;
    if (CloudType == 0) {
      k1 = 2.0;
      k2 = 10.0;
      dk = 1.0;
    }
    if (CloudType == 1) {
      k1 = 2, k2 = 4, dk = 1;
      k1 = int(1.0 / CloudRadius);
      dk = int(0.5 / CloudRadius);
      k2 = k1 + 8.0 * dk;
    }
    if (CloudType == 2) {
      k1 = 2.;
      k2 = 37;
      dk = 5;
    }
    if (CloudType == 3) {
      k1 = 2.0;
      k2 = 10.0;
      dk = 1.0;
    }
    if (CloudType == 4 || CloudType == 6) {
      k1 = 2.0;
      k2 = enzo::min(34.0, int(GridDimension[0] / 10));
      enzo::print("                GridDimension[0] = {}\n", GridDimension[0]);
      dk = enzo::max(1.0, int((k2 - k1) / 10));
    }
    if (CloudType == 7) {
      k1 = 1.0;
      k2 = 2.0;
      dk = 0.5;
    }

    enzo::print("Begin generating turbulent velocity spectrum...\n");
    Turbulence_Generator(TurbulenceVelocity, GridDimension[0], GridDimension[1], GridDimension[2],
                         4.0, k1, k2, dk, CellLeftEdge, CellWidth, TurbulenceSeed);
    /*Turbulence_Generator(TurbulenceVelocity, GridDimension[0]-2*NumberOfGhostZones, 
			 GridDimension[1]-2*NumberOfGhostZones,
			 GridDimension[2]-2*NumberOfGhostZones,
			 4.0, k1, k2, dk,
			 CellLeftEdge, CellWidth, TurbulenceSeed);    */

    enzo::print("Turbulent spectrum generated\n");

    Real VelocityNormalization = 1;
    // for level > 0 grids the CloudMachNumber passed in is actuall the Velocity normalization factor
    if (level > 0)
      VelocityNormalization = CloudMachNumber;
    enzo::print("Cloud Mach Number = {:g} \n", CloudMachNumber);
    for (i = 0; i < GridRank; i++) {
      for (n = 0; n < size; n++) {
        TurbulenceVelocity[i][n] *= VelocityNormalization;
      }
    }

    /* Set turbulent velocity field */

    n = 0;
    for (k = 0; k < GridDimension[2]; k++) {
      for (j = 0; j < GridDimension[1]; j++) {
        for (i = 0; i < GridDimension[0]; i++, n++) {
          /*for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {*/
          igrid = i + GridDimension[0] * (j + k * GridDimension[1]);
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

          r = sqrt(pow(fabs(x - xc), 2) + pow(fabs(y - yc), 2) + pow(fabs(z - zc), 2));
          r = enzo::max(r, 0.1 * CellWidth[0][0]);

          if (r < CloudRadius) {
            const Real old_ke = 0.5 * (BaryonField[ivx][igrid] * BaryonField[ivx][igrid] +
                                       BaryonField[ivy][igrid] * BaryonField[ivy][igrid] +
                                       BaryonField[ivz][igrid] * BaryonField[ivz][igrid]);
            BaryonField[ivx][igrid] += TurbulenceVelocity[0][n];
            BaryonField[ivy][igrid] += TurbulenceVelocity[1][n];
            BaryonField[ivz][igrid] += TurbulenceVelocity[2][n];
            const Real new_ke = 0.5 * (BaryonField[ivx][igrid] * BaryonField[ivx][igrid] +
                                       BaryonField[ivy][igrid] * BaryonField[ivy][igrid] +
                                       BaryonField[ivz][igrid] * BaryonField[ivz][igrid]);
            BaryonField[ietot][igrid] += (new_ke - old_ke);
          }
        }
      }
    }
  }

  // Step 5: Generate the zero-mean driving force field (k = 3..4, dk = 1)
  // over active zones, store in DrivingField1..3, and free scratch arrays.

  if (UseDrivingField) {
    Real k1, k2, dk;
    k1 = 3.0;
    k2 = 4.0;
    dk = 1.0;
    enzo::print("Begin generating driving force field ...\n");
    Turbulence_Generator(DrivingField, GridDimension[0] - 2 * NumberOfGhostZones,
                         GridDimension[1] - 2 * NumberOfGhostZones,
                         GridDimension[2] - 2 * NumberOfGhostZones, 4.0, k1, k2, dk, CellLeftEdge,
                         CellWidth, TurbulenceSeed);
    enzo::print("Driving force field generated\n");

    /* Renormalize to ensure <F>=0 */

    double Fx = 0.0, Fy = 0.0, Fz = 0.0;
    for (n = 0; n < activesize; n++) {
      Fx += DrivingField[0][n];
      Fy += DrivingField[1][n];
      Fz += DrivingField[2][n];
    }

    Fx /= activesize;
    Fy /= activesize;
    Fz /= activesize;

    for (n = 0; n < activesize; n++) {
      DrivingField[0][n] -= Fx;
      DrivingField[1][n] -= Fy;
      DrivingField[2][n] -= Fz;
    }

    /* Renormalize the mass-weighted 3D rms velocity inside the cloud */
    /*
    double VelRMS = 0.0, Mass = 0.0;
    n = 0;
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
	for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
	  igrid = i + GridDimension[0]*(j+k*GridDimension[1]);
	  x = CellLeftEdge[0][i] + 0.5*CellWidth[0][i];
	  y = CellLeftEdge[1][j] + 0.5*CellWidth[1][j];
	  z = CellLeftEdge[2][k] + 0.5*CellWidth[2][k];
	  
	  r = sqrt(pow(fabs(x-xc),2)+pow(fabs(y-yc),2)+pow(fabs(z-zc),2));
	  r = max(r, 0.1*CellWidth[0][0]);
	  
	  if (r <= CloudRadius) {
	    VelRMS += BaryonField[iden][igrid] * 
	      sqrt(pow(DrivingField[0][n],2) + pow(DrivingField[1][n],2) + pow(DrivingField[2][n],2));
	    Mass += BaryonField[iden][igrid];
	  }
	  
	}
      }
    }
    */
    //printf("Grid_TubInit: Mass = %" FSYM"\n",Mass);
    /* VelRMS /= Mass;
    double t_ff = sqrt(32.0/(3.0*M_PI*CloudDensity));
    double NormFactor = CloudMachNumber * CloudSoundSpeed / VelRMS / t_ff;
    for (dim = 0; i < GridRank; dim++) {
      for (n = 0; n < activesize; n++) {
	DrivingField[dim][n] *= NormFactor;
      }
      }*/

    n = 0;
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + GridDimension[0] * (j + k * GridDimension[1]);
          BaryonField[idrivex][igrid] = DrivingField[0][n];
          BaryonField[idrivey][igrid] = DrivingField[1][n];
          BaryonField[idrivez][igrid] = DrivingField[2][n];
        }
      }
    }
  }

  for (dim = 0; dim < GridRank; dim++) {
    delete[] TurbulenceVelocity[dim];
    delete[] DrivingField[dim];
  }

  // Step 6: Optionally place level-0 PARTICLE_TYPE_MUST_REFINE sink or
  // dummy particles (TestMerge below is currently disabled at 0).

  //  if (PutSink == 1 && level == MaximumRefinementLevel) {
  if (PutSink == 1 && level == 0) {  // set it up on level zero and make it mustrefine

    //    double mass_p = 20.0*1.989e33;
    double mass_p = 3.415 * enzo::phys::SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);
    double t_dyn = sqrt(3 * enzo::phys::pi / (enzo::phys::GravConst * den_p * DensityUnits));
    t_dyn /= TimeUnits;

    double dxm = dx / pow(RefineBy, MaximumRefinementLevel);

    enzo::print("Adding a Sink Particle. \n");

    NumberOfParticles = 1;
    NumberOfStars = 1;
    NumberOfParticleAttributes = 3;
    //    MaximumParticleNumber = 1;
#ifdef WINDS
    if (StellarWindFeedback)
      NumberOfParticleAttributes = 6;
#endif
    this->AllocateNewParticles(NumberOfParticles);

    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_MUST_REFINE;
    ParticlePosition[0][0] = 0.35 + 0.5 * dxm;
    ParticlePosition[1][0] = 0.45 + 0.5 * dxm;
    ParticlePosition[2][0] = 0.70 + 0.5 * dxm;
    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = 0.0;
    ParticleVelocity[2][0] = 0.0;

    ParticleAttribute[0][0] = 0.0;  // creation time
    ParticleAttribute[1][0] = t_dyn;
    ParticleAttribute[2][0] = mass_p;

#ifdef WINDS
    if (StellarWindFeedback) {
      ParticleAttribute[3][0] = 1.0;
      ParticleAttribute[4][0] = 0.0;
      ParticleAttribute[5][0] = 0.0;
    }
#endif

    for (i = 0; i < MAX_DIMENSION + 1; i++) {
      ParticleAcceleration[i] = NULL;
    }
    this->ClearParticleAccelerations();
  }

  if (PutSink == 2 && level == 0) {  // set it up on level zero and make it mustrefine

    NumberOfParticles = 64;
    NumberOfStars = 64;

    enzo::print("Adding Sink Particles. \n");
    NumberOfParticleAttributes = 3;
#ifdef WINDS
    if (StellarWindFeedback)
      NumberOfParticleAttributes = 6;
#endif
    this->AllocateNewParticles(NumberOfParticles);

    //    double mass_p = 20.0*1.989e33;
    double mass_m = 3.415 * enzo::phys::SolarMass;  // Mass of massive stars
    mass_m /= MassUnits;
    double dx = CellWidth[0][0];
    double den_m = mass_m / pow(dx, 3);
    double t_dyn_m = sqrt(3 * enzo::phys::pi / (enzo::phys::GravConst * den_m * DensityUnits));
    t_dyn_m /= TimeUnits;
    double dxm = dx / pow(RefineBy, MaximumRefinementLevel);

    //    MaximumParticleNumber = 1;

    for (k = 0; k < 4; k++) {
      for (j = 0; j < 4; j++) {
        for (i = 0; i < 4; i++) {
          l = i + 4 * j + 16 * k;
          enzo::print("Creating particle {} \n", l);
          ParticleMass[l] = den_m;
          ParticleNumber[l] = l;
          ParticleType[l] = PARTICLE_TYPE_MUST_REFINE;
          ParticlePosition[0][l] = 0.125 + 0.25 * i + 0.5 * dxm;
          ParticlePosition[1][l] = 0.125 + 0.25 * j + 0.5 * dxm;
          ParticlePosition[2][l] = 0.125 + 0.25 * k + 0.5 * dxm;
          ParticleVelocity[0][l] = 0.0;
          ParticleVelocity[1][l] = 0.0;
          ParticleVelocity[2][l] = 0.0;
          ParticleAcceleration[0] = NULL;
          ParticleAcceleration[1] = NULL;
          ParticleAcceleration[2] = NULL;

          ParticleAttribute[0][l] = 0.001;    // creation time
          ParticleAttribute[1][l] = t_dyn_m;  // t_dyn
          ParticleAttribute[2][l] = mass_m;

#ifdef WINDS
          if (StellarWindFeedback) {
            ParticleAttribute[3][l] = 1.0;
            ParticleAttribute[4][l] = 0.0;
            ParticleAttribute[5][l] = 0.0;
          }
#endif
          /*for (m = 0; m< MAX_DIMENSION+1; m++){
	    ParticleAcceleration[m][l] = NULL;
	    }*/

          this->ClearParticleAccelerations();
          enzo::print("Completed particle {}, position {},{},{} \n", l,
                      enzo::full_prec(ParticlePosition[0][l]),
                      enzo::full_prec(ParticlePosition[1][l]),
                      enzo::full_prec(ParticlePosition[2][l]));
          //printf("Domain Right Edge = %g %g %g, dx = %g\n",DomainRightEdge[0],DomainRightEdge[1],DomainRightEdge[2],dx);
        }
      }
    }
  }

  if (PutSink == 3 && level == 0) {  // set it up on level zero and make it mustrefine

    NumberOfParticles = 64;
    NumberOfStars = 64;

    enzo::print("Adding Dummy Sink Particles. \n");
    NumberOfParticleAttributes = 3;
#ifdef WINDS
    if (StellarWindFeedback)
      NumberOfParticleAttributes = 6;
#endif
    this->AllocateNewParticles(NumberOfParticles);

    //    double mass_p = 20.0*1.989e33;
    double mass_m = 1.989e13;  //Mass of massive stars
    mass_m /= MassUnits;
    double dx = CellWidth[0][0];
    double den_m = mass_m / pow(dx, 3);

    for (k = 0; k < 4; k++) {
      for (j = 0; j < 4; j++) {
        for (i = 0; i < 4; i++) {
          l = i + 4 * j + 16 * k;
          enzo::print("Creating particle {} \n", l);
          ParticleMass[l] = den_m;
          ParticleNumber[l] = l;
          ParticleType[l] = PARTICLE_TYPE_MUST_REFINE;
          ParticlePosition[0][l] = 1.125 + 0.25 * i;  //+0.5*dx;
          ParticlePosition[1][l] = 1.125 + 0.25 * j;  //+0.5*dx;
          ParticlePosition[2][l] = 1.125 + 0.25 * k;  //+0.5*dx;
          ParticleVelocity[0][l] = 0.0;
          ParticleVelocity[1][l] = 0.0;
          ParticleVelocity[2][l] = 0.0;
          ParticleAcceleration[0] = NULL;
          ParticleAcceleration[1] = NULL;
          ParticleAcceleration[2] = NULL;

          ParticleAttribute[0][l] = 0.0;  // creation time
          ParticleAttribute[1][l] = 0.0;  //t_dyn_m; // t_dyn
          ParticleAttribute[2][l] = mass_m;

#ifdef WINDS
          if (StellarWindFeedback) {
            ParticleAttribute[3][l] = 1.0;
            ParticleAttribute[4][l] = 0.0;
            ParticleAttribute[5][l] = 0.0;
          }
#endif
          /*for (m = 0; m< MAX_DIMENSION+1; m++){
	    ParticleAcceleration[m][l] = NULL;
	    }*/

          this->ClearParticleAccelerations();
          enzo::print("Completed particle {}, position {},{},{} \n", l,
                      enzo::full_prec(ParticlePosition[0][l]),
                      enzo::full_prec(ParticlePosition[1][l]),
                      enzo::full_prec(ParticlePosition[2][l]));
          //printf("Domain Right Edge = %g %g %g, dx = %g\n",DomainRightEdge[0],DomainRightEdge[1],DomainRightEdge[2],dx);
        }
      }
    }
  }

  /*  printf("XXX PutSinkParticle = %" ISYM"\n", PutSinkParticle);
  int PutSinkParticle = 0;
  printf("XXX PutSinkParticle = %" ISYM"\n", PutSinkParticle);
  if (PutSinkParticle == 1 && level == 0) {
    NumberOfParticleAttributes = 6;
    double mass_p = 1.1 * enzo::phys::SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx,3);
    double t_dyn = sqrt(3 * enzo::phys::pi / (enzo::phys::GravConst * den_p * DensityUnits));
    t_dyn /= TimeUnits;

    NumberOfParticles = 1;
    NumberOfStarParticles = 1;
    MaximumParticleNumber = 1;
    this->AllocateNewParticles(NumberOfParticles);
    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_MUST_REFINE;
    ParticlePosition[0][0] = 0.50;                         
    ParticlePosition[1][0] = 0.50;
    ParticlePosition[2][0] = 0.50;

    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = 0.0;
    ParticleVelocity[2][0] = 0.0;
    LibbyTouched = 1;
    for (i = 0; i< MAX_DIMENSION+1; i++){
      ParticleAcceleration[i] = NULL;
    }
    this->ClearParticleAccelerations();

    ParticleAttribute[0][0] = 0.0; // creation time    
    ParticleAttribute[1][0] = t_dyn; // dynamical time                                                                
    ParticleAttribute[2][0] = mass_p; //                                                                                 
    printf("XXX Sink Particle in, NumberOfParticles = %" ISYM" \n",NumberOfParticles);
    }*/

  int TestMerge = 0;
  if (TestMerge == 1 && level == 0) {
    double mass_p = 0.05 * enzo::phys::SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);

    NumberOfParticles = 4;
    NumberOfStars = 4;
    //    MaximumParticleNumber = 4;
    this->AllocateNewParticles(NumberOfParticles);
    for (int i = 0; i < 4; i++) {
      ParticleMass[i] = den_p;
      ParticleNumber[i] = i;
      ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
      for (int dim = 0; dim < 3; dim++)
        ParticleVelocity[dim][i] = 0.0;
      ParticleAttribute[0][i] = 0.0;
      ParticleAttribute[1][i] = 0.0;
      ParticleAttribute[2][0] = mass_p;
    }

    //ParticleMass[0] = 10.0*den_p;

    ParticlePosition[0][0] = 0.501;
    ParticlePosition[1][0] = 0.501;
    ParticlePosition[2][0] = 0.49;

    ParticlePosition[0][1] = 0.501;
    ParticlePosition[1][1] = 0.501;
    ParticlePosition[2][1] = 0.51;

    ParticlePosition[0][2] = 0.501;
    ParticlePosition[1][2] = 0.501;
    ParticlePosition[2][2] = 0.92;

    ParticlePosition[0][3] = 0.501;
    ParticlePosition[1][3] = 0.501;
    ParticlePosition[2][3] = 0.53;
  }

  return SUCCESS;
}
