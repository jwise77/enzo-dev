#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber
/***********************************************************************
/
/  GRID CLASS (WALK PHOTON PACKAGES ACROSS GRID)
/
/  written by: Tom Abel
/  date:       August, 2003
/  modified1:
/
/  PURPOSE: This is the heart of the radiative transfer algorithm.
/    All the work is done here. Trace particles, split them, compute
/    photo and heating rates, communicate PhotonPackages if they are on
/    the same processor
/
/  RETURNS: FAIL or SUCCESS
/
/
/ N.B.
/ In the following file the convention for radiation is as follows:
/ 0 = HI ionising radiation
/ 1 = HeI ionising radiation
/ 2 = HeII ionising radiation
/ 3 = H2I ionising radiation (LW)
/ 4 = HM photodetachment radiation (IR)
************************************************************************/
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "PhotonPackage.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "RadiativeTransferHealpixRoutines64.h"
#define MAX_HEALPIX_LEVEL 29
#define MAX_COLUMN_DENSITY 1e25
#define MIN_TAU_IFRONT 0.1
#define TAU_DELETE_PHOTON 10.0
#define GEO_CORRECTION
#define H_SPECIES 3   //Includes HI, HeI, HeII
#define ALLSPECIES 6  //includes HI, HeI, HeII, H2I, H2II and HM
#define HIField 0
#define HeIField 1
#define HeIIField 2
#define H2IField 3
#define HIIField 4
#define HMField 5
#define H2IIField 6

Eint SplitPhotonPackage(PhotonPackageEntry *PP);
FLOAT FindCrossSection(Eint type, Real energy);
Real ReturnValuesFromSpectrumTable(Real ColumnDensity, Real dColumnDensity, Eint mode);
static void CalculateCrossSection(PhotonPackageEntry **PP, FLOAT *sigma, Real LengthUnits,
                                  Real &nSecondaryHII, Real &nSecondaryHeII);
static void ResetdPi(FLOAT *dPi);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::WalkPhotonPackage(PhotonPackageEntry **PP, grid **MoveToGrid, grid *ParentGrid,
                             grid *CurrentGrid, grid **Grids0, Eint nGrids0, Eint &DeleteMe,
                             Eint &PauseMe, Eint &DeltaLevel, Real LightCrossingTime,
                             Real LightSpeed, Eint level, Real MinimumPhotonFlux) {
  const Real EnergyThresholds[] = {13.6, 24.6, 54.4, 11.2, 0.755, 100.0};
  const Real PopulationFractions[] = {1.0, 0.25, 0.25, 1.0, 1.0, 1.0, 1.0};  //Matches Fields
  const Real EscapeRadiusFractions[] = {0.5, 1.0, 2.0};
  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  Eint i, index, dim, splitMe, direction;
  Eint keep_walking, TemperatureField = 0;
  Eint type = (*PP)->Type;
  Eint g[3], u_dir[3], u_sign[3];
  Eint cindex;
  Real m[3], slice_factor, slice_factor2, sangle_inv;
  Real MinTauIfront, PhotonEscapeRadius[3], c, c_inv, tau = 0.0, taua;
  Real DomainWidth[3], dx, dx2, dxhalf, fraction, dColumnDensity;
  Real solid_angle, midpoint, nearest_edge;
  Real tau_delete, flux_floor = 0.0;
  double dN;
  FLOAT radius, oldr, cdt, dr;
  FLOAT CellVolume = 1, Volume_inv, Area_inv, SplitCriteron, SplitWithinRadius;
  FLOAT PauseRadius, r_merge, d_ss, d2_ss, u_dot_d, sqrt_term;
  FLOAT sigma[H2II + 1];  //Accounts for all of the cross sections needed
  FLOAT ddr, dP, dP1, EndTime;
  FLOAT dPi[H_SPECIES + 1], dPXray[H_SPECIES + 1];  //+ 1 is to account for Compton
  FLOAT thisDensity, min_dr;
  FLOAT ce[3], nce[3];
  FLOAT s[3], f[3], u_inv[3], r[3], dri[3];
  double dir_vec[3], u[3];
  static Eint secondary_flag = 1, compton_flag = 1;

  /* Check for early termination */

  if ((*PP)->Photons <= 0) {
    DeleteMe = TRUE;
    return SUCCESS;
  }

  if ((*PP) == NULL || (*PP)->PreviousPackage == NULL ||
      (*PP)->PreviousPackage->NextPackage != (*PP)) {
    ENZO_VFAIL("Called grid::WalkPhotonPackage with an invalid pointer.\n\t {:p} {:p} {:p}\n",
               static_cast<const void *>((*PP)), static_cast<const void *>((*PP)->PreviousPackage),
               static_cast<const void *>(PhotonPackages))
  }
  /* Get units. */
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  // Convert from #/s to RT units
  /* This controls the splitting condition, where this many rays must
     exist in each cell */

  Real RaysPerCell = RadiativeTransferRaysPerCell;
  Real ConvertToProperNumberDensity = DensityUnits / mh;
  // Only split photons within this radius if specified
  SplitWithinRadius = (RadiativeTransferSplitPhotonRadius > 0)
                          ? RadiativeTransferSplitPhotonRadius * (kpc_cm / LengthUnits)
                          : 2.0;

  /* Convert escape fraction radius into code units */

  for (i = 0; i < 3; i++)
    PhotonEscapeRadius[i] =
        EscapeRadiusFractions[i] * RadiativeTransferPhotonEscapeRadius * (kpc_cm / LengthUnits);

  // speed of light in code units. note this one is independent of a(t)
  c = LightSpeed;
  c_inv = 1.0 / LightSpeed;

  /* Calculate the normal direction (HEALPix) */
  pix2vec_nest64((int64_t)(1 << (*PP)->level), (*PP)->ipix, dir_vec);

  if (DEBUG)
    enzo::print(stderr, "grid::WalkPhotonPackage: {:g} {:g} {:g}. \n", dir_vec[0], dir_vec[1],
                dir_vec[2]);

  /***********************************************************************/
  /* Quantities that help finding the cell index and ray characteristics */
  /***********************************************************************/

  for (dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    CellVolume *= CellWidth[dim][0];
    s[dim] = (*PP)->SourcePosition[dim];
    u[dim] = dir_vec[dim];
    u_sign[dim] = enzo::sign(u[dim]);
    u_dir[dim] = (u_sign[dim] + 1) / 2;  // Ray direction

    // Zeros in y&z directions possible
    if (dim > 0)
      if (fabs(u[dim]) < enzo::coord_epsilon)
        u[dim] = u_sign[dim] * enzo::coord_epsilon;

    u_inv[dim] = 1.0 / u[dim];

    r[dim] = s[dim] + (*PP)->Radius * u[dim];  // Ray position

    // Current cell in integer and floating point
    g[dim] =
        GridStartIndex[dim] + enzo::nint(floor((r[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]));

    /* Check whether photon is inside the ghost zones.  They can exist
       outside after splitting in tightly packed grids, close to the
       source.  Automatically move to the parent grid. */

    if (g[dim] < 0 || g[dim] >= GridDimension[dim]) {
      DeltaLevel = -1;
      *MoveToGrid = ParentGrid;
      return SUCCESS;
    }

    f[dim] = CellLeftEdge[dim][g[dim]];

    // On cell boundaries, the index will change in negative directions
    if (r[dim] == f[dim])
      g[dim] += (u_sign[dim] - 1) / 2;
  }

  /* Before we do anything else, check if the photon belongs in this
     grid, or needs to be moved */

  cindex = GRIDINDEX_NOGHOST(g[0], g[1], g[2]);
  if (SubgridMarker[cindex] != this) {
    FindPhotonNewGrid(cindex, r, u, g, *PP, *MoveToGrid, DeltaLevel, DomainWidth, DeleteMe,
                      ParentGrid);
    return SUCCESS;
  }

  /* Compute the photon distance that corresponds to a distance =
     R_merge away from the super source. 
     | (PauseRadius * dir_vec) + (vector_between_source_and_super) | = R_merge
     solve for PauseRadius, which results in a quadratic equation.

     PauseRadius = -u1 +/- sqrt(u1^2 - d^2 + R_merge^2), where
     u1 = dir_vec \dot d
     d := vector between current and super source
  */

  if (RadiativeTransferSourceClustering && (*PP)->CurrentSource != NULL) {
    r_merge = RadiativeTransferPhotonMergeRadius * (*PP)->CurrentSource->ClusteringRadius;
    d2_ss = 0.0;
    u_dot_d = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      d_ss = (*PP)->SourcePosition[dim] - (*PP)->CurrentSource->Position[dim];
      d2_ss += d_ss * d_ss;
      u_dot_d += dir_vec[dim] * d_ss;
    }
    sqrt_term = sqrt(u_dot_d * u_dot_d - d2_ss + r_merge * r_merge);
    if (sqrt_term > u_dot_d)
      PauseRadius = -u_dot_d + sqrt_term;
    else
      PauseRadius = -u_dot_d - sqrt_term;
    if (PauseRadius < 0)
      PauseRadius = huge_number;
  } else
    PauseRadius = huge_number;

  /* find relevant cross-section and number of secondary ionizations
     for X-rays */

  Real nSecondaryHII = 1, nSecondaryHeII = 1;
  Real xx, heat_factor = 1.0;
  Real ion2_factor[] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};

  CalculateCrossSection(PP, sigma, LengthUnits, nSecondaryHII,
                        nSecondaryHeII);  //sigma in cm^2 * LengthUnits

  MinTauIfront = MIN_TAU_IFRONT / (sigma[type] / LengthUnits);   // absorb sigma
  tau_delete = TAU_DELETE_PHOTON / (sigma[type] / LengthUnits);  // and make dimensions cm^-2

  // solid angle associated with package (= 4 Pi/N_package[on this level])
  uint64_t Hlevel = (*PP)->level, res = 2L, BRP = 12L;
  uint64_t Nlevel = BRP * (1L << (res * Hlevel));
  double n_on_this_level = Nlevel;
  double omega_package = 4 * pi / (n_on_this_level);
  double dtheta = sqrt(omega_package);
  if (n_on_this_level <= 0.0 || omega_package == INFINITY) {
    enzo::print(stdout, "{}: level = {}\n", __FUNCTION__, level);
    enzo::print(stdout, "{}: 2*(*PP)->level-1 = {}\n", __FUNCTION__, res * (*PP)->level - 1);
    enzo::print(stdout, "{}: 12 * (1 << (2*(*PP)->level)) = {}\n", __FUNCTION__,
                BRP * (1L << (res * (*PP)->level)));
    enzo::print(stdout, "{}: Hlevel = {}\n", __FUNCTION__, Hlevel);
    enzo::print(stdout, "{}: Nlevel = {}\n", __FUNCTION__, Nlevel);
    enzo::print(stdout, "{}: n_on_this_level = {:f}\n", __FUNCTION__, n_on_this_level);
    ENZO_VFAIL("Computation of the number of pixels failed.\n\t level = {}\n", (long)(*PP)->level);
  }

  if (RadiativeTransferAdaptiveTimestep)
    EndTime = PhotonTime + LightCrossingTime;
  else
    EndTime = PhotonTime + dtPhoton;

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }
  /* Find the species fields */
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                        DINum, DIINum, HDINum);

  /* Find radiative transfer fields. */
  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);
  const Eint kphNum[] = {kphHINum, kphHeINum, kphHeIINum};  //MultiSpecies = 1
  /* Find the pressure fields */
  Eint RPresNum1, RPresNum2, RPresNum3;
  if (RadiationPressure)
    IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
  /* Get the correct baryon fields (make it pretty) */

  type = (*PP)->Type;
  Real *density = BaryonField[DensNum];
  Real *fields[7] = {BaryonField[HINum],                                 //HI   = 0
                     BaryonField[HeINum],                                //HeI  = 1
                     BaryonField[HeIINum],                               //HeII = 2
                     (MultiSpecies > 1) ? BaryonField[H2INum] : NULL,    //H2I  = 3
                     BaryonField[HIINum],                                //HII  = 4
                     (MultiSpecies > 1) ? BaryonField[HMNum] : NULL,     //HM   = 5
                     (MultiSpecies > 1) ? BaryonField[H2IINum] : NULL};  //H2II = 6

  /* Pre-compute some quantities to speed things up */

  /* Pre-compute some quantities to speed things up */
  if (RadiativeTransferH2ShieldType == 1) {
    TemperatureField = this->GetTemperatureFieldNumberForH2Shield();
  }

  dx = CellWidth[0][0];
  dx2 = dx * dx;
  dxhalf = 0.5f * dx;
  SplitCriteron = dx2 / RaysPerCell;
  Volume_inv = 1.0 / CellVolume;
  Area_inv = 1.0 / dx2;

  FLOAT emission_dt_inv = 1.0 / (*PP)->EmissionTimeInterval;
  FLOAT factor1 = emission_dt_inv;
  FLOAT ExcessEnergyfactor[5];  //Includes iHI, iHeI, iHeII, LW & IR

  /* For X-ray photons, we do heating and ionization for HI/HeI/HeII
     in one shot; see Table 2 of Shull & van Steenberg (1985) */
  if ((*PP)->Type == XRAYS) {
    for (i = 0; i < 3; i++)  //Loop over IONISING_HI -> IONISING_HeII
      if (RadiationXRaySecondaryIon)
        ExcessEnergyfactor[i] = factor1 * (*PP)->Energy;
      else
        ExcessEnergyfactor[i] = factor1 * ((*PP)->Energy - EnergyThresholds[i]);
    if (RadiationXRayComptonHeating)
      TemperatureField = this->GetTemperatureFieldNumberForComptonHeating();
  } else if ((*PP)->Type != TRACINGSPECTRUM) {
    for (i = 0; i <= (*PP)->Type; i++) {
      if ((*PP)->Type == LW)
        ExcessEnergyfactor[LW] = 0.0;
      else
        ExcessEnergyfactor[i] = factor1 * ((*PP)->Energy - EnergyThresholds[i]);
    }
  }

  /* Calculate minimum photo-ionization rate (*dOmega) before ray
     termination with a radiation background.  Probably only accurate
     with ray merging. */

  if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0) {
    flux_floor = dtPhoton * RadiativeTransferFluxBackgroundLimit / sigma[type];
    switch (type) {
      case iHI:
        flux_floor *= RateData.k24;
        break;
      case iHeI:
        flux_floor *= RateData.k25;
        break;
      case iHeII:
        flux_floor *= RateData.k26;
        break;
      default:
        flux_floor = 0;
    }  // ENDSWITCH
  }  // ENDIF

  /* Calculate conversion factor for radiation pressure.  In cgs, we
     actually calculate acceleration due to radiation pressure, (all
     unit conversions are in []),

     dA = dMomentum * emission_dt_inv / Mass 
        = (N_absorbed * Energy / c) * emission_dt_inv / (CellVolume * Density) * r_hat
     ---  N_absorbed = dP * [L^3] / [t]
     dA = (dP * [L^3] / [t] * Energy / c) * emission_dt_inv / (CellVolume * Density) * r_hat

     LHS = [~] * [v] / [t]
     RHS = [L^3] / [t] * (erg_eV) / (c_cgs) * emission_dt_inv / [L^3] / [rho]

     (unit conversion for acceleration will be [~])
     [~] = RHS / ([v] / [t])
         = (erg_eV / c_cgs) * emission_dt_inv / ([t] * [rho]) / ([v] / [t])
         = (erg_eV / c_cgs) * emission_dt_inv / [rho] / [v]

     Therefore,
     dA = [~] * dP * Energy / (CellVolume * Density) * r_hat

     Since CellVolume is constant for the grid, incorporate it into [~].
     dA = [~] * dP * Energy / Density * r_hat
  */

  double RadiationPressureConversion = 0.0;
  if (RadiationPressure)
    RadiationPressureConversion =
        erg_eV * emission_dt_inv * Volume_inv / (DensityUnits * VelocityUnits * clight);

  // Mark that this grid has radiation (mainly for the coupled rate solver)
  HasRadiation = TRUE;
  RTFieldsDirty = TRUE;
  if (type == LW)
    kdissH2IDirty = TRUE;

  DeltaLevel = 0;

  /************************************************************************/
  /*                       MAIN RAY TRACING LOOP                          */
  /************************************************************************/

  keep_walking = 1;
  //cindex = GRIDINDEX_NOGHOST(g[0],g[1],g[2]);
  while (keep_walking) {
    /* If the photon has left the grid, determine MoveToGrid,
       DeltaLevel, and DeleteMe, and exit the loop. */

    if (SubgridMarker[cindex] != this) {
      FindPhotonNewGrid(cindex, r, u, g, *PP, *MoveToGrid, DeltaLevel, DomainWidth, DeleteMe,
                        ParentGrid);
      break;
    }

    /* Check for photons that have left the domain (only for root
       grids without periodic radiation boundaries).  We also adjust
       the photon coordinates if it needs wrapping around the periodic
       boundary.  Only for root grids that are not split because the
       ray will just be wrapped around the grid, and not moved to
       another grid.  */

    if (GravityBoundaryType != SubGridIsolated && nGrids0 == 1)
      if (this->PhotonPeriodicBoundary(cindex, r, g, s, *PP, *MoveToGrid, DomainWidth, DeleteMe) ==
          FALSE)
        break;

    oldr = (*PP)->Radius;
    min_dr = 1e20;

    /****** next cell edge crossing radii ******/

    // This and the next cell edge
    for (dim = 0; dim < 3; dim++) {
      ce[dim] = CellLeftEdge[dim][g[dim]];
      nce[dim] = CellLeftEdge[dim][g[dim] + u_dir[dim]];
    }

    // Radius of the next edge crossing in each dimension
    for (dim = 0; dim < 3; dim++)
      dri[dim] = u_inv[dim] * (nce[dim] - s[dim]);

    // the closest one is the one we want
    for (dim = 1, direction = 0, min_dr = dri[0]; dim < 3; dim++)
      if (dri[dim] < min_dr) {
        direction = dim;
        min_dr = dri[dim];
      }

    radius = min_dr + enzo::coord_epsilon;
    dr = radius - oldr;

    if (dr < 0) {
      enzo::print("dr < 0:   {} {} {}\n", enzo::full_prec(dr), enzo::full_prec(min_dr),
                  enzo::full_prec(oldr));
      (*PP)->Photons = -1;
      DeleteMe = TRUE;
      return SUCCESS;
    }

    // My Position in coordinates [0..1]
    for (dim = 0; dim < 3; dim++)
      r[dim] = s[dim] + radius * u[dim];

    // splitting condition split package if its associated area is
    // larger than dx^2/RaysPerCell but only as long as the radius is
    // less than one box length.  Don't split beyond SplitWithinRadius
    // if the radiation is optically thin (Xray, LW)

    // One ray per cell in ionized cells
    //    if (HII[cindex] > 0.5*fH*density[cindex])
    //      splitMe = omega_package*r*r > SplitCriteronIonized;
    //    else
    //float total_r = r + (*PP)->SourcePositionDiff;
    solid_angle = radius * radius * omega_package;
    splitMe = (solid_angle > SplitCriteron);

    if (splitMe && radius < SplitWithinRadius && (*PP)->level < MAX_HEALPIX_LEVEL) {
      // split the package
      Eint return_value = SplitPhotonPackage((*PP));

      // discontinue parent ray
      (*PP)->Photons = -1;

      DeleteMe = TRUE;
#ifdef _OPENMP
#pragma omp atomic
#endif
      NumberOfPhotonPackages += 4;
      return return_value;

    }  // if (splitting condition)

    if (DEBUG > 1)
      enzo::print(stdout, "{:p} {} {} {} {} {}\t|\n", static_cast<const void *>((*PP)), g[0], g[1],
                  g[2], enzo::full_prec((*PP)->Radius), enzo::full_prec(dr));

    index = cindex;
    ddr = dr;

    // nor do we want transport longer than the grid timestep
    ddr = enzo::min(ddr, c * (EndTime - (*PP)->CurrentTime));
    cdt = ddr * c_inv;

    // Check for ray merging, only consider a fraction of the ray to
    // make r=PauseRadius and return.
    if ((*PP)->Radius + ddr > PauseRadius) {
      fraction = (PauseRadius - (*PP)->Radius) / ddr;
      fraction = enzo::max(fraction, enzo::coord_epsilon);
      //fraction = min(fraction,0.1);
      //fraction = 1.0;
      ddr *= fraction;
      cdt *= fraction;
      if (DEBUG > 1)
        enzo::print(stderr, "PAUSE: PP->Photons: {:g}  PP->Radius: {}\n", (*PP)->Photons,
                    enzo::full_prec((*PP)->Radius));
      PauseMe = TRUE;
    }

    /* If requested, keep track of hydrogen ionizing photons passing
       certain radii (for photon escape fractions) */

    if (RadiativeTransferPhotonEscapeRadius > 0 && (*PP)->Type == iHI) {
      for (i = 0; i < 3; i++) {
        if (radius > PhotonEscapeRadius[i] && oldr < PhotonEscapeRadius[i]) {
          const Real escaped_photons = (*PP)->Photons;
#ifdef _OPENMP
#pragma omp atomic
#endif
          EscapedPhotonCount[i + 1] += escaped_photons;
        }
      }  // ENDFOR i
    }  // ENDIF PhotonEscapeRadius > 0

    /* Geometric correction factor because the ray's solid angle could
       not completely cover the cell */

#ifdef GEO_CORRECTION
    midpoint = oldr + 0.5f * ddr - enzo::coord_epsilon;
    for (dim = 0; dim < 3; dim++)
      m[dim] = fabs(s[dim] + midpoint * u[dim] - (ce[dim] + dxhalf));
    for (dim = 1, nearest_edge = m[0]; dim < 3; dim++)
      if (m[dim] > nearest_edge)
        nearest_edge = m[dim];
    sangle_inv = 1.0 / (dtheta * radius);
    slice_factor = enzo::min(0.5f + (dxhalf - nearest_edge) * sangle_inv, 1.0f);
    slice_factor2 = slice_factor * slice_factor;
#else
    slice_factor2 = 1.0;
#endif

    // Adjust length and energy due to cosmological expansion
    // assumes that da/a=dl/l=2/3 dt/t which is strictly only true for OmegaM=1
    // note that we only uses this locally though.

    /*
    if (ComovingCoordinates) {
      FLOAT daovera = 2/3*cdt/(*PP)->CurrentTime ;
      LengthUnits  = (LengthUnits + (1+daovera) * LengthUnits)/2;
      (*PP)->Energy  -= daovera * (*PP)->Energy;
    }
      
    */

    /* Calculate the absorption.  There are three different cases:
       single ionizations, H2 dissociation, and X-rays. */
/* Calculate the absorption. The different cases (currently) are:
     *
     * 0/1/2. Single ionizations (HI, HeI and HeII)
     * 3. H2 dissociation in the Lyman Werner band
     * 4. Infrared Radiation
     * 5. X-rays. 
     * 6. A Tracing Spectrum
     * 7. A Full Spectrum including IR, LW, UV Ionising radiation and XRAYS
     *
     */
#if DEBUG
    enzo::print("{}: Radiation Type = {}\t PhotonEnergy = {:f}\n", __FUNCTION__, type,
                (*PP)->Energy);
#endif
    switch (type) {
        /************************************************************/
        /* HI or HeI or HeII */
        /************************************************************/
      case iHI:
      case iHeI:
      case iHeII:
        dP = dN = tau = taua = 0.0;
        ResetdPi(dPi);
        /* Loop over absorbers - type = 0 or 1 or 2 */
        for (i = 0; i <= type; i++) {
          thisDensity = PopulationFractions[i] * fields[i][index] *
                        ConvertToProperNumberDensity;  //[cm^-3] for species i
          taua = thisDensity * ddr * sigma[i];         //in cgs
          if (FAIL == RadiativeTransferIonization(PP, dPi, index, i, taua, factor1,
                                                  ExcessEnergyfactor, slice_factor2, kphNum,
                                                  gammaNum)) {
            enzo::print(stderr, "Failed to calculate the ionizing radiation");
            return FAIL;
          }
          // Exit the loop if everything's been absorbed
          if (taua > 20.0)
            break;
        }

        for (i = 0; i <= type; i++)
          dP += dPi[i];
        (*PP)->ColumnDensity += thisDensity * ddr * LengthUnits;  //in cgs
        break;

        /************************************************************/
        /* Lyman-Werner radiation  - Type 3 */
        /************************************************************/

      case LW:
        if (MultiSpecies < 2)
          break;
        dP = 0;
        thisDensity =
            PopulationFractions[H2IField] * fields[H2IField][index] * ConvertToProperNumberDensity;
        //Use either shielding due to Draine & Bertoldi (1996) or Wolcott-Green et al. (2011)
        if (RadiativeTransferUseH2Shielding) {
          if (FAIL == RadiativeTransferLWShielding(PP, dP, thisDensity, ddr, index, LengthUnits,
                                                   kdissH2INum, TemperatureField, slice_factor2)) {
            enzo::print(stderr, "Failed to calculate the LW radiation");
            return FAIL;
          }
        } else {  //Calculate the dissociation rate based on the cross section
          dN = thisDensity * ddr;
          tau = dN * sigma[LW];  //[dimensionless]

          if (FAIL ==
              RadiativeTransferLW(PP, dP, index, tau, factor1, slice_factor2, kdissH2INum)) {
            enzo::print(stderr, "Failed to calculate the LW radiation");
            return FAIL;
          }

          (*PP)->ColumnDensity += dN * LengthUnits;  //update Column Density
        }

        if (RadiativeTransferH2IIDiss == TRUE) {
          /* 
	 * A further consideration in this waveband is the dissociation of H2II.
	 */
          thisDensity = PopulationFractions[H2IIField] * fields[H2IIField][index] *
                        ConvertToProperNumberDensity;
          dN = thisDensity * ddr;

          tau = dN * sigma[H2II];  //[dimensionless]

          if (FAIL == RadiativeTransferH2II(PP, index, tau, factor1, slice_factor2, kdissH2IINum)) {
            enzo::print(stderr, "Failed to calculate the LW radiation");
            return FAIL;
          }
        }

        break;

        /************************************************************/
        /* IR radiation  Type 4 */
        /************************************************************/
      case IR:
        if (MultiSpecies < 2)
          break;
        thisDensity =
            PopulationFractions[HMField] * fields[HMField][index] * ConvertToProperNumberDensity;
        dN = thisDensity * ddr;
        tau = dN * sigma[IR];  //[dimensionless]

        if (FAIL == RadiativeTransferIR(PP, dP, index, tau, factor1, ExcessEnergyfactor,
                                        slice_factor2, kphHMNum, gammaNum)) {
          enzo::print(stderr, "Failed to calculate the IR radiation");
          return FAIL;
        }

        if (RadiativeTransferH2IIDiss == TRUE) {
          /* 
	 * A further consideration in this waveband is the dissociation of H2II.
	 */
          thisDensity = PopulationFractions[H2IIField] * fields[H2IIField][index] *
                        ConvertToProperNumberDensity;
          dN = thisDensity * ddr;

          tau = dN * sigma[H2II];  //[dimensionless]
          if (FAIL == RadiativeTransferH2II(PP, index, tau, factor1, slice_factor2, kdissH2IINum)) {
            enzo::print(stderr, "Failed to calculate the IR radiation");
            return FAIL;
          }
        }
        break;

        /************************************************************/
        /* X-rays (HI/HeI/HeII all in one!) - Type 5*/
        /************************************************************/
      case XRAYS:

        // Shull & van Steenberg (1985)
        if (RadiationXRaySecondaryIon) {
          xx = enzo::max(
              fields[HIIField][index] / (fields[HIIField][index] + fields[HIIField][index]), 1e-4);
          heat_factor = 0.9971 * (1 - powf(1 - powf(xx, 0.2663f), 1.3163));

          ion2_factor[HIField] = 0.3908 * nSecondaryHII * powf(1 - powf(xx, 0.4092f), 1.7592f);
          ion2_factor[HeIField] = 0.0554 * nSecondaryHeII * powf(1 - powf(xx, 0.4614f), 1.6660f);
        } else {
          if (secondary_flag) {
            enzo::print(stderr, "{}: WARNING - Secondary ionisations NOT turned on\n",
                        __FUNCTION__);
            secondary_flag = 0;
          }
        }
        dP = 0.0;
        ResetdPi(dPi);

        /* Loop over absorbers */
        for (i = 0; i < 3; i++) {  //##### for TraceSpectrum test 3 -> 1

          thisDensity = PopulationFractions[i] * fields[i][index] * ConvertToProperNumberDensity;

          // optical depth of ray segment
          dN = thisDensity * ddr;
          tau = dN * sigma[i];

          if (FAIL == RadiativeTransferXRays(PP, dPi, index, i, ddr, tau, slice_factor2, factor1,
                                             ExcessEnergyfactor, ion2_factor, heat_factor, kphNum,
                                             gammaNum)) {
            enzo::print(stderr, "Failed to calculate the LW radiation\n");
            return FAIL;
          }
        }  // ENDFOR absorber
        /* Update Column Densities from all species */
        (*PP)->ColumnDensity += dN * LengthUnits;

        if (RadiationXRayComptonHeating) {
          thisDensity = BaryonField[DeNum][index] * ConvertToProperNumberDensity;
          dN = thisDensity * ddr;
          if (FAIL == RadiativeTransferComptonHeating(PP, dPi, index, LengthUnits, factor1,
                                                      TemperatureField, ddr, dN, slice_factor2,
                                                      gammaNum)) {
            enzo::print(stderr, "Failed to calculate the Compton Heating\n");
            return FAIL;
          }
        } else {
          if (compton_flag) {
            enzo::print(stderr, "{}: WARNING - Compton Heating NOT turned on\n", __FUNCTION__);
            compton_flag = 0;
          }
        }

        // find the total absorbed number of photons including Compton heating
        for (i = 0; i < H_SPECIES + 1; i++)
          dP += dPi[i] * slice_factor2;

        break;

        /************************************************************/
        /* tracing spectrum (HI/HeI/HeII all in one!) - Type 6 */
        /************************************************************/
        // instead of calculating the optical depth (tau), ColumnDensity will
        // give all the necessary information of the photon spectrum: dP, min E
        // at the moment, secondary ionization is ignored (Alvarez & Kim 2010)
      case TRACINGSPECTRUM:

        dP = dN = 0.0;
        for (i = 0; i < 4; i++)
          dPXray[i] = 0.0;

        // calculate dColumnDensity of this ray segment (only for the main absorber, HI)
        thisDensity =
            PopulationFractions[HIField] * fields[HIField][index] * ConvertToProperNumberDensity;
        dColumnDensity = thisDensity * ddr * LengthUnits;

        /* Loop over absorbers */
        for (i = 0; i < 3; i++) {  //##### for TraceSpectrum test 3 -> 1

          // the spectrum table returns the fraction of photons absorbed at this column density
          dPXray[i] = (*PP)->Photons *
                      ReturnValuesFromSpectrumTable((*PP)->ColumnDensity, dColumnDensity, i);
          dP1 = dPXray[i] * slice_factor2;

          // units are 1/s *TimeUnits
          const Real dkph = dP1 * factor1;
#ifdef _OPENMP
#pragma omp atomic
#endif
          BaryonField[kphNum[i]][index] += dkph;

          // units are eV/s *TimeUnits;
          // the spectrum table returns the mean energy of the spectrum at this column density
          const Real dgamma =
              dkph * (ReturnValuesFromSpectrumTable((*PP)->ColumnDensity, dColumnDensity, 3) -
                      EnergyThresholds[i]);
#ifdef _OPENMP
#pragma omp atomic
#endif
          BaryonField[gammaNum][index] += dgamma;
        }

        // update column density
        (*PP)->ColumnDensity += dColumnDensity;

        // find the total absorbed number of photons
        for (i = 0; i < 4; i++)
          dP += dPXray[i] * slice_factor2;

        break;
      default:
        enzo::print("Photon type = {}, radius = {}, pos = {:f} {:f} {:f}\n", type,
                    enzo::full_prec(radius), r[0], r[1], r[2]);
        ENZO_FAIL("Bad photon type.");

    }  // ENDSWITCH type

    /* Keep track of the maximum hydrogen photo-ionization rate in the
       I-front, so we can calculate the maximum ionization timescale
       for timestepping purposes. */

    if (RadiativeTransferHIIRestrictedTimestep)
      if (type == iHI || type == XRAYS) {
        if ((*PP)->ColumnDensity > MinTauIfront) {
          if (BaryonField[kphNum[iHI]][index] > this->MaximumkphIfront) {
#ifdef _OPENMP
#pragma omp critical(moray_max_kph)
#endif
            {
              if (BaryonField[kphNum[iHI]][index] > this->MaximumkphIfront) {
                this->MaximumkphIfront = BaryonField[kphNum[iHI]][index];
                this->IndexOfMaximumkph = index;
              }
            }
          }  // ENDIF max
        }  // ENDIF tau > min_tau (I-front)
      }  // ENDIF type==iHI || Xrays

    /* Acceleration due to radiation pressure */

    // Remember:  dA = [~] * dP * Energy / Density * r_hat
    if (RadiationPressure && (*PP)->Radius >= (*PP)->SourcePositionDiff)
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        const Real drpres = RadiationPressureConversion * RadiationPressureScale * dP *
                            (*PP)->Energy / density[index] * dir_vec[dim];
#ifdef _OPENMP
#pragma omp atomic
#endif
        BaryonField[RPresNum1 + dim][index] += drpres;
      }

    (*PP)->CurrentTime += cdt;
    (*PP)->Photons -= dP;
    (*PP)->Radius += ddr;

    if (RadiativeTransferLoadBalance) {
      Eint RaySegNum = FindField(RaySegments, FieldType, NumberOfBaryonFields);
#ifdef _OPENMP
#pragma omp atomic
#endif
      BaryonField[RaySegNum][index] += 1.0;
    }

    // return in case we're pausing to merge
    if (PauseMe)
      return SUCCESS;

    // return in case we're out of photons
    if ((*PP)->Photons < MinimumPhotonFlux * (solid_angle * Area_inv) ||
        (*PP)->ColumnDensity > tau_delete) {
      if (DEBUG > 1) {
        enzo::print(stderr, "PP-Photons: {:g} ({}), PP->Radius: {}PP->CurrentTime: {:f}\n",
                    (*PP)->Photons, enzo::full_prec(MinimumPhotonFlux * solid_angle * Area_inv),
                    enzo::full_prec((*PP)->Radius), (*PP)->CurrentTime);
        enzo::print(stderr, "\tdP: {}\tddr: {}\t cdt: {}\t tau: {:g}\n", enzo::full_prec(dP),
                    enzo::full_prec(ddr), enzo::full_prec(cdt), tau);
      }
      (*PP)->Photons = -1;
      DeleteMe = TRUE;
      return SUCCESS;
    }

    // If we are using a radiation background, check if the
    // optically-thin flux has dropped below 1% of the background.
    // Only can be used accurately with ray merging.
    // Ray photon flux < dOmega * 0.01 * photo-ionization(background)
    //   dOmega = 4*pi*r^2/N_pixels
    //   flux_floor = 0.01 * photon-ionization(background) / cross-section
    if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0)
      if ((*PP)->Photons < flux_floor * solid_angle) {
        if (DEBUG)
          enzo::print("Deleting photon {:p}: r={}, P={:g}, limit={:g}\n",
                      static_cast<const void *>(*PP), enzo::full_prec(radius), (*PP)->Photons,
                      flux_floor * solid_angle);
        (*PP)->Photons = -1;
        DeleteMe = TRUE;
        return SUCCESS;
      }

    // are we done ?
    if (((*PP)->CurrentTime) >= EndTime) {
      if (RadiativeTransferAdaptiveTimestep) {
        (*PP)->Photons = -1;
        DeleteMe = TRUE;
      }
      return SUCCESS;
    }

    g[direction] += u_sign[direction];
    cindex += u_sign[direction] * offset[direction];

  }  // while keep walking

  return SUCCESS;
}
/*
 * Set cross sections for the photo rates. 
 * The H2I cross section is taken from a fit to the 
 * Stancil et al. (1994) data. The data is a function of both 
 * temperature and frequency and so I fit the data to a 
 * temperature close to 5000K. The fit is shown below.
 * A significantly more accurate treatment of the cross section 
 * can be obtained by using a look-up table (provided) by setting USE_H2II_LOOKUP 
 * to be true in RadiativeTransferH2IILoopUpTable.h
 * This comes with a (substantial) computational cost. Currently Disabled.
 */
static void CalculateCrossSection(PhotonPackageEntry **PP, FLOAT *sigma, Real LengthUnits,
                                  Real &nSecondaryHII, Real &nSecondaryHeII) {
  Eint i = 0;
  Real X = 0.0;
  Real A = 3.486e-16;
  Real a = 3.35485518, b = 0.93891875, c = -0.01176537;
  /* If Radiation is ionising radiation (type = 0 or 1 or 2)*/
  if ((*PP)->Type == iHI || (*PP)->Type == iHeI || (*PP)->Type == iHeII) {
    for (i = 0; i <= (*PP)->Type; i++)
      if (i == (*PP)->Type)
        sigma[i] = (*PP)->CrossSection * LengthUnits;
      else
        sigma[i] = FindCrossSection(i, (*PP)->Energy) * LengthUnits;  //fits from Verner et al. 1996
  } /* If Radiation is H2 dissociating radiation (type = 3)*/
  else if ((*PP)->Type == LW) {
    sigma[LW] = 3.71e-18 * LengthUnits;  // H2I average cross-section
                                         /* Fit created from Stancil et al. 1994 */
    X = log((*PP)->Energy / 8.0);
    sigma[H2II] = a * enzo::pow(10.0, -b * X * X) * exp(-c * X) * 1e-18 * LengthUnits;
    //sigma[H2II] = 1.495509e-18 * LengthUnits; // H2II average cross-section
  } /* If Radiation is in XRays (type = 5) plus ionising radiation */
  else if ((*PP)->Type == XRAYS) {
    for (i = 0; i < 3; i++)
      sigma[i] = FindCrossSection(i, (*PP)->Energy) * LengthUnits;  //fits from Verner et al. 1996
    nSecondaryHII = (*PP)->Energy / 13.6;
    nSecondaryHeII = (*PP)->Energy / 24.6;
  } /* If radiation is in the IR (type = 4) */
  else if (((*PP)->Type == IR)) {
    /* Fit taken from Tegmark et al. (1997) */
    X = (*PP)->Energy / 0.74;
    sigma[IR] = (A * enzo::pow((X - 1), 1.5) / enzo::pow(X, 3.11)) * LengthUnits;
    /* Fit created from Stancil et al. 1994 */
    X = log((*PP)->Energy / 8.0);
    sigma[H2II] = a * enzo::pow(10.0, -b * X * X) * exp(-c * X) * 1e-18 * LengthUnits;
  }
  return;
}

static void ResetdPi(FLOAT *dPi) {
  Eint i = 0;
  for (i = 0; i < H_SPECIES + 1; i++) {
    dPi[i] = 0.0;
  }
  return;
}

void InsertPhotonAfter(PhotonPackageEntry *&Node, PhotonPackageEntry *&NewNode);

namespace {

constexpr std::size_t kRTNoSlot = static_cast<std::size_t>(-1);
constexpr std::size_t kRTMaxFreePool = 32768;

struct RTGridCtx {
  grid *g;
  grid *parent;
  Eint level;
  Eint size;
  Eint offset[3];
  Real dx;
  Real dx2;
  Real dxhalf;
  FLOAT CellVolume;
  FLOAT Volume_inv;
  FLOAT Area_inv;
  FLOAT SplitCriteron;
  Real MinimumPhotonFlux;
  Real *density;
  Real *fields[7];
  Real *kph[3];
  Real *gamma;
  Real *rpres[3];
  Eint kphNum[3];
  Eint gammaNum;
  Eint kdissH2INum;
  Eint kphHMNum;
  Eint kdissH2IINum;
  Eint DeNum;
  bool use_thr_buf;
  bool valid;
};

struct ThrRTState {
  std::vector<std::size_t> buf_off;
  std::vector<std::size_t> ifront_off;
  std::vector<Eint> touched_fids;
  std::vector<Eint> direct_touched_fids;
  std::vector<uint8_t> direct_touched_flag;
  std::vector<Real> arena;
  std::vector<uint8_t> ifront_arena;
  std::size_t arena_used = 0;
  std::size_t ifront_used = 0;
  std::vector<std::pair<PhotonPackageEntry *, Eint>> stack;
  std::vector<std::pair<PhotonPackageEntry *, Eint>> paused_out;
  std::vector<std::pair<PhotonPackageEntry *, Eint>> finished_out;
  std::vector<PhotonPackageEntry *> free_pool;
  double escaped[4] = {0.0, 0.0, 0.0, 0.0};
  Eint err_flag = 0;

  void prepare(Eint ngrids) {
    if (static_cast<Eint>(buf_off.size()) < ngrids) {
      buf_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      ifront_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      direct_touched_flag.assign(static_cast<std::size_t>(ngrids), 0);
    }
    touched_fids.clear();
    direct_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
    stack.clear();
    paused_out.clear();
    finished_out.clear();
    escaped[0] = escaped[1] = escaped[2] = escaped[3] = 0.0;
    err_flag = 0;
  }

  void reset_slots() {
    for (Eint fid : touched_fids) {
      buf_off[fid] = kRTNoSlot;
      ifront_off[fid] = kRTNoSlot;
    }
    for (Eint fid : direct_touched_fids) {
      direct_touched_flag[fid] = 0;
    }
    touched_fids.clear();
    direct_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
  }

  PhotonPackageEntry *alloc_pkg() {
#ifndef MEMORY_POOL
    if (!free_pool.empty()) {
      PhotonPackageEntry *p = free_pool.back();
      free_pool.pop_back();
      p->NextPackage = NULL;
      p->PreviousPackage = NULL;
      return p;
    }
#endif
    return new PhotonPackageEntry;
  }

  void free_pkg(PhotonPackageEntry *p) {
    if (p == NULL)
      return;
#ifndef MEMORY_POOL
    if (free_pool.size() < kRTMaxFreePool) {
      p->NextPackage = NULL;
      p->PreviousPackage = NULL;
      free_pool.push_back(p);
      return;
    }
#endif
    delete p;
  }

  std::size_t ensure_buf(Eint fid, Eint sz, int n_acc, bool need_ifront) {
    std::size_t off = buf_off[fid];
    if (off != kRTNoSlot)
      return off;
    off = arena_used;
    const std::size_t need = static_cast<std::size_t>(n_acc) * static_cast<std::size_t>(sz);
    if (off + need > arena.size()) {
      arena.resize(std::max(off + need, arena.size() * 2 + need));
    }
    memset(arena.data() + off, 0, need * sizeof(Real));
    arena_used = off + need;
    buf_off[fid] = off;
    if (need_ifront) {
      const std::size_t ioff = ifront_used;
      const std::size_t isz = static_cast<std::size_t>(sz);
      if (ioff + isz > ifront_arena.size()) {
        ifront_arena.resize(std::max(ioff + isz, ifront_arena.size() * 2 + isz));
      }
      memset(ifront_arena.data() + ioff, 0, isz);
      ifront_used = ioff + isz;
      ifront_off[fid] = ioff;
    }
    touched_fids.push_back(fid);
    return off;
  }

  void mark_direct_touch(Eint fid) {
    if (direct_touched_flag[fid] == 0) {
      direct_touched_flag[fid] = 1;
      direct_touched_fids.push_back(fid);
    }
  }
};

struct ReduceChunk {
  Eint fid;
  Eint c0;
  Eint c1;
  Eint contrib_begin;
  Eint contrib_count;
  Real max_kph;
  Eint max_idx;
};

}  // namespace

Eint grid::EvolvePhotonsUnifiedLocal(HierarchyEntry **Grids[], Eint *nGrids, grid **Grids0,
                                     Eint nGrids0, Eint &nmerges_out) {
  nmerges_out = 0;

  /* Step-invariant physical units and transport limits */
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  const double MassUnits = static_cast<double>(DensityUnits) * enzo::pow(LengthUnits, 3.0);
  const double RT_Units = static_cast<double>(TimeUnits) * enzo::pow(LengthUnits, -3.0);
  const Real LightSpeed = RadiativeTransferPropagationSpeedFraction * (clight / VelocityUnits);
  const Real c_inv = Real(1.0) / LightSpeed;
  const Real LightCrossingTime = RadiativeTransferRayMaximumLength * (VelocityUnits) /
                                 (clight * RadiativeTransferPropagationSpeedFraction);
  const FLOAT TransportEndTime = RadiativeTransferAdaptiveTimestep
                                     ? (PhotonTime + LightCrossingTime)
                                     : (PhotonTime + dtPhoton - enzo::coord_epsilon);
  const FLOAT WalkEndTime = RadiativeTransferAdaptiveTimestep ? (PhotonTime + LightCrossingTime)
                                                              : (PhotonTime + dtPhoton);
  const Real RaysPerCell = RadiativeTransferRaysPerCell;
  const Real ConvertToProperNumberDensity = DensityUnits / mh;
  const FLOAT SplitWithinRadius = (RadiativeTransferSplitPhotonRadius > 0)
                                      ? RadiativeTransferSplitPhotonRadius * (kpc_cm / LengthUnits)
                                      : FLOAT(2.0);
  const Real EscapeRadiusFractions[3] = {0.5, 1.0, 2.0};
  Real PhotonEscapeRadius[3];
  for (Eint i = 0; i < 3; i++)
    PhotonEscapeRadius[i] =
        EscapeRadiusFractions[i] * RadiativeTransferPhotonEscapeRadius * (kpc_cm / LengthUnits);
  Real DomainWidth[MAX_DIMENSION];
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  /* Precompute MinimumPhotonFlux per level */
  const double alphaB = 2.6e-13;
  Eint gmethod = INT_UNDEFINED;
  for (Eint i = 0; i < MAX_FLAGGING_METHODS; i++)
    if (CellFlaggingMethod[i] == 2)
      gmethod = i;
  Real flux_scale;
  if (ComovingCoordinates) {
    flux_scale = static_cast<Real>((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton /
                                   (PhotonTime * RadiativeTransferHubbleTimeFraction));
  } else {
    const Real RecombinationTime = 1.0 / (alphaB * DensityUnits / mh) / TimeUnits;
    flux_scale = static_cast<Real>((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton /
                                   (10.0 * RecombinationTime));
  }
  Real level_min_flux[MAX_DEPTH_OF_HIERARCHY];
  for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    Real mf = (gmethod == INT_UNDEFINED)
                  ? enzo::pow(TopGridDx[0], 3) * enzo::pow(RefineBy, lvl)
                  : MinimumMassForRefinement[gmethod] *
                        enzo::pow(RefineBy, lvl * MinimumMassForRefinementLevelExponent[gmethod]);
    level_min_flux[lvl] = mf * flux_scale;
  }

  /* Flatten all grids and precompute RTGridCtx once for the entire photon step */
  Eint total_grids = 0;
  for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    total_grids += nGrids[lvl];
  if (total_grids == 0)
    return SUCCESS;

  const int rt_max_t = enzo_omp::max_threads();
  const int n_acc = RadiationPressure ? 7 : 4;
  const bool track_ifront = (RadiativeTransferHIIRestrictedTimestep != FALSE);

  std::vector<RTGridCtx> grid_ctx(static_cast<std::size_t>(total_grids));
  {
    Eint fid = 0;
    for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
      for (Eint gi = 0; gi < nGrids[lvl]; gi++, fid++) {
        HierarchyEntry *he = Grids[lvl][gi];
        grid *g = he->GridData;
        g->RTGridFlatID = fid;
        RTGridCtx &ctx = grid_ctx[fid];
        ctx.g = g;
        ctx.parent = (he->ParentGrid != NULL) ? he->ParentGrid->GridData : NULL;
        ctx.level = lvl;
        ctx.valid = false;
        if (g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields == 0 ||
            MultiSpecies < 1 || g->GridRank != 3) {
          continue;
        }
        ctx.size = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
        ctx.offset[0] = 1;
        ctx.offset[1] = g->GridDimension[0];
        ctx.offset[2] = g->GridDimension[0] * g->GridDimension[1];
        ctx.dx = g->CellWidth[0][0];
        ctx.dx2 = ctx.dx * ctx.dx;
        ctx.dxhalf = Real(0.5) * ctx.dx;
        ctx.CellVolume = static_cast<FLOAT>(g->CellWidth[0][0]) *
                         static_cast<FLOAT>(g->CellWidth[1][0]) *
                         static_cast<FLOAT>(g->CellWidth[2][0]);
        ctx.Volume_inv = FLOAT(1.0) / ctx.CellVolume;
        ctx.Area_inv = FLOAT(1.0) / static_cast<FLOAT>(ctx.dx2);
        ctx.SplitCriteron = static_cast<FLOAT>(ctx.dx2) / static_cast<FLOAT>(RaysPerCell);
        ctx.MinimumPhotonFlux = level_min_flux[lvl];
        ctx.use_thr_buf = (rt_max_t > 1 && ctx.size <= 65536);

        Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
        if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
            FAIL) {
          ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
        }
        Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
             H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
        g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                 H2IINum, DINum, DIINum, HDINum);
        Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0,
             kphHMNum = 0, kdissH2IINum = 0;
        g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                           kphHMNum, kdissH2IINum);

        ctx.density = g->BaryonField[DensNum];
        ctx.fields[0] = g->BaryonField[HINum];
        ctx.fields[1] = g->BaryonField[HeINum];
        ctx.fields[2] = g->BaryonField[HeIINum];
        ctx.fields[3] = (MultiSpecies > 1) ? g->BaryonField[H2INum] : NULL;
        ctx.fields[4] = g->BaryonField[HIINum];
        ctx.fields[5] = (MultiSpecies > 1) ? g->BaryonField[HMNum] : NULL;
        ctx.fields[6] = (MultiSpecies > 1) ? g->BaryonField[H2IINum] : NULL;

        ctx.kphNum[0] = kphHINum;
        ctx.kphNum[1] = kphHeINum;
        ctx.kphNum[2] = kphHeIINum;
        ctx.gammaNum = gammaNum;
        ctx.kdissH2INum = kdissH2INum;
        ctx.kphHMNum = kphHMNum;
        ctx.kdissH2IINum = kdissH2IINum;
        ctx.DeNum = DeNum;

        ctx.kph[0] = g->BaryonField[kphHINum];
        ctx.kph[1] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeINum] : NULL;
        ctx.kph[2] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeIINum] : NULL;
        ctx.gamma = g->BaryonField[gammaNum];

        if (RadiationPressure) {
          Eint RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
          g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
          ctx.rpres[0] = g->BaryonField[RPresNum1];
          ctx.rpres[1] = g->BaryonField[RPresNum2];
          ctx.rpres[2] = g->BaryonField[RPresNum3];
        } else {
          ctx.rpres[0] = ctx.rpres[1] = ctx.rpres[2] = NULL;
        }
        ctx.valid = true;
      }
    }
  }

  static std::vector<ThrRTState> g_thr_states;
  if (static_cast<int>(g_thr_states.size()) < rt_max_t) {
    g_thr_states.resize(static_cast<std::size_t>(rt_max_t));
  }

  const Real EnergyThresholds[6] = {13.6, 24.6, 54.4, 11.2, 0.755, 100.0};
  const Real PopulationFractions[7] = {1.0, 0.25, 0.25, 1.0, 1.0, 1.0, 1.0};
  const double rp_unit_denom =
      static_cast<double>(DensityUnits) * static_cast<double>(VelocityUnits) * clight;

  std::vector<std::pair<PhotonPackageEntry *, Eint>> ray_roots;
  ray_roots.reserve(4096);
  std::vector<Eint> all_touched_fids;
  std::vector<uint8_t> touched_seen(static_cast<std::size_t>(total_grids), 0);
  std::vector<int> contrib_threads;
  std::vector<ReduceChunk> red_chunks;
  std::vector<Eint> grids_with_paused;

  for (;;) {
    /* Collect all active photon packages across all grids */
    ray_roots.clear();
    for (Eint fid = 0; fid < total_grids; fid++) {
      grid *g = grid_ctx[fid].g;
      if (g == NULL || g->PhotonPackages == NULL)
        continue;
      PhotonPackageEntry *pp = g->PhotonPackages->NextPackage;
      if (pp == NULL)
        continue;
      while (pp != NULL) {
        PhotonPackageEntry *nxt = pp->NextPackage;
        pp->PreviousPackage = NULL;
        pp->NextPackage = NULL;
        ray_roots.emplace_back(pp, fid);
        pp = nxt;
      }
      g->PhotonPackages->NextPackage = NULL;
      g->NumberOfPhotonPackages = 0;
    }

    const Eint nroots = static_cast<Eint>(ray_roots.size());
    if (nroots == 0)
      break;

    const int nthr = (rt_max_t > 1 && nroots >= 8) ? rt_max_t : 1;
    all_touched_fids.clear();
    contrib_threads.clear();
    red_chunks.clear();
    grids_with_paused.clear();
    Eint any_err = 0;

#ifdef _OPENMP
#pragma omp parallel num_threads(nthr)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      ThrRTState &thr = g_thr_states[tid];
      thr.prepare(total_grids);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 2)
#endif
      for (Eint ri = 0; ri < nroots; ri++) {
        thr.stack.push_back(ray_roots[ri]);

        while (!thr.stack.empty()) {
          PhotonPackageEntry *PP = thr.stack.back().first;
          Eint cur_fid = thr.stack.back().second;
          thr.stack.pop_back();

          if (PP == NULL)
            continue;
          if (PP->Photons <= 0) {
            thr.free_pkg(PP);
            continue;
          }
          if (PP->CurrentTime >= TransportEndTime) {
            if (!RadiativeTransferAdaptiveTimestep) {
              thr.finished_out.emplace_back(PP, cur_fid);
            } else {
              thr.free_pkg(PP);
            }
            continue;
          }

          /* Ray-invariant properties computed ONCE per ray across all grid crossings */
          const Eint type = PP->Type;
          double dir_vec[3], u[3];
          Eint u_sign[3], u_dir[3];
          FLOAT s[3], u_inv[3];
          pix2vec_nest64(static_cast<int64_t>(1LL << PP->level), PP->ipix, dir_vec);
          for (Eint dim = 0; dim < 3; dim++) {
            s[dim] = PP->SourcePosition[dim];
            u[dim] = dir_vec[dim];
            u_sign[dim] = enzo::sign(u[dim]);
            u_dir[dim] = (u_sign[dim] + 1) / 2;
            if (dim > 0 && fabs(u[dim]) < enzo::coord_epsilon)
              u[dim] = u_sign[dim] * enzo::coord_epsilon;
            u_inv[dim] = 1.0 / u[dim];
          }

          FLOAT PauseRadius = huge_number;
          if (RadiativeTransferSourceClustering && PP->CurrentSource != NULL) {
            const FLOAT r_merge =
                RadiativeTransferPhotonMergeRadius * PP->CurrentSource->ClusteringRadius;
            FLOAT d2_ss = 0.0;
            FLOAT u_dot_d = 0.0;
            for (Eint dim = 0; dim < 3; dim++) {
              const FLOAT d_ss = PP->SourcePosition[dim] - PP->CurrentSource->Position[dim];
              d2_ss += d_ss * d_ss;
              u_dot_d += dir_vec[dim] * d_ss;
            }
            const FLOAT sqrt_term = sqrt(u_dot_d * u_dot_d - d2_ss + r_merge * r_merge);
            if (sqrt_term > u_dot_d)
              PauseRadius = -u_dot_d + sqrt_term;
            else
              PauseRadius = -u_dot_d - sqrt_term;
            if (PauseRadius < 0)
              PauseRadius = huge_number;
          }

          FLOAT sigma[H2II + 1];
          Real nSecondaryHII = 1, nSecondaryHeII = 1;
          CalculateCrossSection(&PP, sigma, LengthUnits, nSecondaryHII, nSecondaryHeII);
          const Real MinTauIfront = MIN_TAU_IFRONT / (sigma[type] / LengthUnits);
          const Real tau_delete = TAU_DELETE_PHOTON / (sigma[type] / LengthUnits);

          const uint64_t Hlevel = PP->level;
          const uint64_t Nlevel = 12ULL << (2ULL * Hlevel);
          const double omega_package = 4.0 * pi / static_cast<double>(Nlevel);
          const double dtheta = sqrt(omega_package);

          const FLOAT emission_dt_inv = FLOAT(1.0) / PP->EmissionTimeInterval;
          const FLOAT factor1 = emission_dt_inv;
          FLOAT ExcessEnergyfactor[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
          if (type == XRAYS) {
            for (Eint sp = 0; sp < 3; sp++) {
              ExcessEnergyfactor[sp] = RadiationXRaySecondaryIon
                                           ? (factor1 * PP->Energy)
                                           : (factor1 * (PP->Energy - EnergyThresholds[sp]));
            }
          } else if (type != TRACINGSPECTRUM) {
            for (Eint sp = 0; sp <= type; sp++) {
              if (type == LW)
                ExcessEnergyfactor[LW] = 0.0;
              else
                ExcessEnergyfactor[sp] = factor1 * (PP->Energy - EnergyThresholds[sp]);
            }
          }

          Real flux_floor = 0.0;
          if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0) {
            flux_floor = dtPhoton * RadiativeTransferFluxBackgroundLimit / sigma[type];
            switch (type) {
              case iHI:
                flux_floor *= RateData.k24;
                break;
              case iHeI:
                flux_floor *= RateData.k25;
                break;
              case iHeII:
                flux_floor *= RateData.k26;
                break;
              default:
                flux_floor = 0.0;
            }
          }

          /* Continuous cross-grid walk for this ray package */
          bool ray_alive = true;
          while (ray_alive) {
            if (cur_fid < 0 || cur_fid >= total_grids || !grid_ctx[cur_fid].valid) {
              thr.free_pkg(PP);
              break;
            }
            const RTGridCtx &ctx = grid_ctx[cur_fid];
            grid *cur_grid = ctx.g;
            Eint gidx[3];
            FLOAT r[3], f[3];
            bool out_of_ghost = false;
            for (Eint dim = 0; dim < 3; dim++) {
              r[dim] = s[dim] + PP->Radius * u[dim];
              gidx[dim] = cur_grid->GridStartIndex[dim] +
                          enzo::nint(floor((r[dim] - cur_grid->GridLeftEdge[dim]) /
                                           cur_grid->CellWidth[dim][0]));
              if (gidx[dim] < 0 || gidx[dim] >= cur_grid->GridDimension[dim]) {
                out_of_ghost = true;
                break;
              }
              f[dim] = cur_grid->CellLeftEdge[dim][gidx[dim]];
              if (r[dim] == f[dim])
                gidx[dim] += (u_sign[dim] - 1) / 2;
            }

            if (out_of_ghost) {
              if (ctx.parent != NULL) {
                cur_fid = ctx.parent->RTGridFlatID;
                continue;
              }
              thr.free_pkg(PP);
              break;
            }

            Eint cindex =
                (gidx[2] * cur_grid->GridDimension[1] + gidx[1]) * cur_grid->GridDimension[0] +
                gidx[0];
            if (cur_grid->SubgridMarker[cindex] != cur_grid) {
              grid *MoveToGrid = NULL;
              Eint DeltaLevel = 0;
              Eint DeleteMe = FALSE;
              cur_grid->FindPhotonNewGrid(cindex, r, u, gidx, PP, MoveToGrid, DeltaLevel,
                                          DomainWidth, DeleteMe, ctx.parent);
              if (DeleteMe == TRUE || MoveToGrid == NULL) {
                thr.free_pkg(PP);
                break;
              }
              for (Eint dim = 0; dim < 3; dim++)
                s[dim] = PP->SourcePosition[dim];
              cur_fid = MoveToGrid->RTGridFlatID;
              continue;
            }

            /* Prepare per-thread tile buffer or direct grid pointers */
            const bool use_buf = (ctx.use_thr_buf && nthr > 1 &&
                                  (type == iHI || type == iHeI || type == iHeII || type == XRAYS ||
                                   type == TRACINGSPECTRUM));
            Real *acc_kph[3] = {ctx.kph[0], ctx.kph[1], ctx.kph[2]};
            Real *acc_gamma = ctx.gamma;
            Real *acc_rpres[3] = {ctx.rpres[0], ctx.rpres[1], ctx.rpres[2]};
            uint8_t *acc_ifront = NULL;
            if (use_buf) {
              const std::size_t off = thr.ensure_buf(cur_fid, ctx.size, n_acc, track_ifront);
              Real *base = thr.arena.data() + off;
              const std::size_t szu = static_cast<std::size_t>(ctx.size);
              acc_kph[0] = base;
              acc_kph[1] = base + szu;
              acc_kph[2] = base + 2 * szu;
              acc_gamma = base + 3 * szu;
              if (RadiationPressure) {
                acc_rpres[0] = base + 4 * szu;
                acc_rpres[1] = base + 5 * szu;
                acc_rpres[2] = base + 6 * szu;
              }
              if (track_ifront) {
                acc_ifront = thr.ifront_arena.data() + thr.ifront_off[cur_fid];
              }
            } else {
              thr.mark_direct_touch(cur_fid);
            }

            const double RadiationPressureConversion =
                RadiationPressure ? (erg_eV * static_cast<double>(emission_dt_inv) *
                                     static_cast<double>(ctx.Volume_inv) / rp_unit_denom)
                                  : 0.0;

            const Real *const density = ctx.density;
            const Real *const *fields = ctx.fields;
            const Eint *const offset = ctx.offset;
            const Real dxhalf = ctx.dxhalf;
            const FLOAT SplitCriteron = ctx.SplitCriteron;
            const FLOAT Area_inv = ctx.Area_inv;
            const Real MinimumPhotonFlux = ctx.MinimumPhotonFlux;
            grid *const *const SubgridMarker = cur_grid->SubgridMarker;
            FLOAT *const *const CellLeftEdge = cur_grid->CellLeftEdge;

            for (;;) {
              if (SubgridMarker[cindex] != cur_grid) {
                grid *MoveToGrid = NULL;
                Eint DeltaLevel = 0;
                Eint DeleteMe = FALSE;
                cur_grid->FindPhotonNewGrid(cindex, r, u, gidx, PP, MoveToGrid, DeltaLevel,
                                            DomainWidth, DeleteMe, ctx.parent);
                if (DeleteMe == TRUE || MoveToGrid == NULL) {
                  thr.free_pkg(PP);
                  ray_alive = false;
                } else {
                  for (Eint dim = 0; dim < 3; dim++)
                    s[dim] = PP->SourcePosition[dim];
                  cur_fid = MoveToGrid->RTGridFlatID;
                }
                break;
              }

              if (cur_grid->GravityBoundaryType != SubGridIsolated && nGrids0 == 1) {
                grid *MoveToGrid = NULL;
                Eint DeleteMe = FALSE;
                if (cur_grid->PhotonPeriodicBoundary(cindex, r, gidx, s, PP, MoveToGrid,
                                                     DomainWidth, DeleteMe) == FALSE) {
                  if (DeleteMe == TRUE) {
                    thr.free_pkg(PP);
                    ray_alive = false;
                  } else if (MoveToGrid != NULL) {
                    cur_fid = MoveToGrid->RTGridFlatID;
                  } else {
                    if (!RadiativeTransferAdaptiveTimestep)
                      thr.finished_out.emplace_back(PP, cur_fid);
                    else
                      thr.free_pkg(PP);
                    ray_alive = false;
                  }
                  break;
                }
              }

              const FLOAT oldr = PP->Radius;
              FLOAT ce[3], nce[3], dri[3];
              for (Eint dim = 0; dim < 3; dim++) {
                ce[dim] = CellLeftEdge[dim][gidx[dim]];
                nce[dim] = CellLeftEdge[dim][gidx[dim] + u_dir[dim]];
                dri[dim] = u_inv[dim] * (nce[dim] - s[dim]);
              }
              Eint direction = 0;
              FLOAT min_dr = dri[0];
              if (dri[1] < min_dr) {
                direction = 1;
                min_dr = dri[1];
              }
              if (dri[2] < min_dr) {
                direction = 2;
                min_dr = dri[2];
              }

              const FLOAT radius = min_dr + enzo::coord_epsilon;
              const FLOAT dr = radius - oldr;
              if (dr < 0) {
                thr.free_pkg(PP);
                ray_alive = false;
                break;
              }

              for (Eint dim = 0; dim < 3; dim++)
                r[dim] = s[dim] + radius * u[dim];

              const Real solid_angle = static_cast<Real>(radius * radius * omega_package);
              if (solid_angle > SplitCriteron && radius < SplitWithinRadius &&
                  PP->level < MAX_HEALPIX_LEVEL) {
                const long long nipix = PP->ipix * 4;
                const Real child_photons = Real(0.25) * PP->Photons;
                const Eint child_level = PP->level + 1;
                for (Eint cr = 0; cr < 4; cr++) {
                  PhotonPackageEntry *np = thr.alloc_pkg();
                  np->Photons = child_photons;
                  np->Type = PP->Type;
                  np->EmissionTimeInterval = PP->EmissionTimeInterval;
                  np->EmissionTime = PP->EmissionTime;
                  np->CurrentTime = PP->CurrentTime;
                  np->ColumnDensity = PP->ColumnDensity;
                  np->Radius = PP->Radius;
                  np->ipix = nipix + cr;
                  np->level = child_level;
                  np->Energy = PP->Energy;
                  np->CrossSection = PP->CrossSection;
                  np->SourcePosition[0] = PP->SourcePosition[0];
                  np->SourcePosition[1] = PP->SourcePosition[1];
                  np->SourcePosition[2] = PP->SourcePosition[2];
                  np->SourcePositionDiff = PP->SourcePositionDiff;
                  np->CurrentSource = PP->CurrentSource;
                  thr.stack.emplace_back(np, cur_fid);
                }
                thr.free_pkg(PP);
                ray_alive = false;
                break;
              }

              const Eint index = cindex;
              FLOAT ddr = enzo::min(dr, LightSpeed * (WalkEndTime - PP->CurrentTime));
              FLOAT cdt = ddr * c_inv;
              bool PauseMe = false;

              if (PP->Radius + ddr > PauseRadius) {
                Real fraction = static_cast<Real>((PauseRadius - PP->Radius) / ddr);
                fraction = enzo::max(fraction, static_cast<Real>(enzo::coord_epsilon));
                ddr *= fraction;
                cdt *= fraction;
                PauseMe = true;
              }

              if (RadiativeTransferPhotonEscapeRadius > 0 && type == iHI) {
                for (Eint ei = 0; ei < 3; ei++) {
                  if (radius > PhotonEscapeRadius[ei] && oldr < PhotonEscapeRadius[ei]) {
                    thr.escaped[ei + 1] += PP->Photons;
                  }
                }
              }

#ifdef GEO_CORRECTION
              const Real midpoint = static_cast<Real>(oldr + Real(0.5) * ddr - enzo::coord_epsilon);
              const Real m0 = fabs(static_cast<Real>(s[0] + midpoint * u[0] - (ce[0] + dxhalf)));
              const Real m1 = fabs(static_cast<Real>(s[1] + midpoint * u[1] - (ce[1] + dxhalf)));
              const Real m2 = fabs(static_cast<Real>(s[2] + midpoint * u[2] - (ce[2] + dxhalf)));
              const Real nearest_edge = enzo::max(m0, enzo::max(m1, m2));
              const Real sangle_inv = Real(1.0) / static_cast<Real>(dtheta * radius);
              const Real slice_factor =
                  enzo::min(Real(0.5) + (dxhalf - nearest_edge) * sangle_inv, Real(1.0));
              const Real slice_factor2 = slice_factor * slice_factor;
#else
              const Real slice_factor2 = Real(1.0);
#endif

              FLOAT dP = 0.0;
              if (type == iHI || type == iHeI || type == iHeII) {
                FLOAT thisDensity = 0.0;
                for (Eint sp = 0; sp <= type; sp++) {
                  thisDensity =
                      PopulationFractions[sp] * fields[sp][index] * ConvertToProperNumberDensity;
                  const Real taua = static_cast<Real>(thisDensity * ddr * sigma[sp]);
                  const FLOAT dPi_sp = PP->Photons * (Real(1.0) - expf(-taua));
                  const FLOAT dP1_loc = dPi_sp * slice_factor2;
                  const Real dkph = static_cast<Real>(dP1_loc * factor1);
                  const Real dgamma = static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp]);
                  if (use_buf) {
                    acc_kph[sp][index] += dkph;
                    acc_gamma[index] += dgamma;
                  } else if (nthr == 1) {
                    acc_kph[sp][index] += dkph;
                    acc_gamma[index] += dgamma;
                  } else {
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_kph[sp][index] += dkph;
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_gamma[index] += dgamma;
                  }
                  dP += dPi_sp;
                  if (taua > Real(20.0))
                    break;
                }
                PP->ColumnDensity += thisDensity * ddr * LengthUnits;
              } else if (type == LW) {
                if (MultiSpecies >= 2) {
                  const FLOAT thisDensity = PopulationFractions[H2IField] *
                                            fields[H2IField][index] * ConvertToProperNumberDensity;
                  if (RadiativeTransferUseH2Shielding) {
                    cur_grid->RadiativeTransferLWShielding(&PP, dP, thisDensity, ddr, index,
                                                           LengthUnits, ctx.kdissH2INum, 0,
                                                           slice_factor2);
                  } else {
                    const double dN = thisDensity * ddr;
                    const Real tau_lw = static_cast<Real>(dN * sigma[LW]);
                    cur_grid->RadiativeTransferLW(&PP, dP, index, tau_lw, factor1, slice_factor2,
                                                  ctx.kdissH2INum);
                    PP->ColumnDensity += dN * LengthUnits;
                  }
                  cur_grid->MarkKdissH2IDirty();
                  if (RadiativeTransferH2IIDiss == TRUE) {
                    const FLOAT dens2 = PopulationFractions[H2IIField] * fields[H2IIField][index] *
                                        ConvertToProperNumberDensity;
                    const Real tau2 = static_cast<Real>(dens2 * ddr * sigma[H2II]);
                    cur_grid->RadiativeTransferH2II(&PP, index, tau2, factor1, slice_factor2,
                                                    ctx.kdissH2IINum);
                  }
                }
              } else if (type == IR) {
                if (MultiSpecies >= 2) {
                  const FLOAT thisDensity = PopulationFractions[HMField] * fields[HMField][index] *
                                            ConvertToProperNumberDensity;
                  const Real tau_ir = static_cast<Real>(thisDensity * ddr * sigma[IR]);
                  cur_grid->RadiativeTransferIR(&PP, dP, index, tau_ir, factor1, ExcessEnergyfactor,
                                                slice_factor2, ctx.kphHMNum, ctx.gammaNum);
                  if (RadiativeTransferH2IIDiss == TRUE) {
                    const FLOAT dens2 = PopulationFractions[H2IIField] * fields[H2IIField][index] *
                                        ConvertToProperNumberDensity;
                    const Real tau2 = static_cast<Real>(dens2 * ddr * sigma[H2II]);
                    cur_grid->RadiativeTransferH2II(&PP, index, tau2, factor1, slice_factor2,
                                                    ctx.kdissH2IINum);
                  }
                }
              } else if (type == XRAYS) {
                Real heat_factor = Real(1.0);
                Real ion2_factor[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
                if (RadiationXRaySecondaryIon) {
                  const Real xx = enzo::max(
                      fields[HIIField][index] / (fields[HIIField][index] + fields[HIIField][index]),
                      Real(1e-4));
                  heat_factor =
                      Real(0.9971) * (Real(1.0) - powf(1.0f - powf(xx, 0.2663f), 1.3163f));
                  ion2_factor[HIField] =
                      Real(0.3908) * nSecondaryHII * powf(1.0f - powf(xx, 0.4092f), 1.7592f);
                  ion2_factor[HeIField] =
                      Real(0.0554) * nSecondaryHeII * powf(1.0f - powf(xx, 0.4614f), 1.6660f);
                }
                double last_dN = 0.0;
                for (Eint sp = 0; sp < 3; sp++) {
                  const FLOAT thisDensity =
                      PopulationFractions[sp] * fields[sp][index] * ConvertToProperNumberDensity;
                  last_dN = thisDensity * ddr;
                  const Real tau_x = static_cast<Real>(last_dN * sigma[sp]);
                  FLOAT dPX_sp = 0.0;
                  if (tau_x > Real(20.0))
                    dPX_sp = (Real(1.0) + enzo::real_epsilon) * PP->Photons;
                  else if (tau_x > Real(1e-4))
                    dPX_sp = enzo::min(PP->Photons * (Real(1.0) - expf(-tau_x)), PP->Photons);
                  else
                    dPX_sp = enzo::min(PP->Photons * tau_x, PP->Photons);
                  const Real dP1_loc = static_cast<Real>(dPX_sp * slice_factor2);
                  const Real dkph = static_cast<Real>(dP1_loc * factor1 * ion2_factor[sp]);
                  const Real dgamma =
                      static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp] * heat_factor);
                  if (use_buf || nthr == 1) {
                    acc_kph[sp][index] += dkph;
                    acc_gamma[index] += dgamma;
                  } else {
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_kph[sp][index] += dkph;
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_gamma[index] += dgamma;
                  }
                  dP += dP1_loc;
                }
                PP->ColumnDensity += last_dN * LengthUnits;
              } else if (type == TRACINGSPECTRUM) {
                const FLOAT thisDensity = PopulationFractions[HIField] * fields[HIField][index] *
                                          ConvertToProperNumberDensity;
                const Real dColumnDensity = static_cast<Real>(thisDensity * ddr * LengthUnits);
                for (Eint sp = 0; sp < 3; sp++) {
                  const FLOAT dPX_sp = PP->Photons * ReturnValuesFromSpectrumTable(
                                                         PP->ColumnDensity, dColumnDensity, sp);
                  const FLOAT dP1_loc = dPX_sp * slice_factor2;
                  const Real dkph = static_cast<Real>(dP1_loc * factor1);
                  const Real dgamma = static_cast<Real>(
                      dkph * (ReturnValuesFromSpectrumTable(PP->ColumnDensity, dColumnDensity, 3) -
                              EnergyThresholds[sp]));
                  if (use_buf || nthr == 1) {
                    acc_kph[sp][index] += dkph;
                    acc_gamma[index] += dgamma;
                  } else {
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_kph[sp][index] += dkph;
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_gamma[index] += dgamma;
                  }
                  dP += dP1_loc;
                }
                PP->ColumnDensity += dColumnDensity;
              } else {
                thr.err_flag = 1;
                thr.free_pkg(PP);
                ray_alive = false;
                break;
              }

              if (track_ifront && (type == iHI || type == XRAYS) &&
                  PP->ColumnDensity > MinTauIfront) {
                if (use_buf) {
                  acc_ifront[index] = 1;
                } else if (nthr == 1) {
                  if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
                    cur_grid->MaximumkphIfront = acc_kph[0][index];
                    cur_grid->IndexOfMaximumkph = index;
                  }
                } else {
                  if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
#ifdef _OPENMP
#pragma omp critical(moray_max_kph)
#endif
                    {
                      if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
                        cur_grid->MaximumkphIfront = acc_kph[0][index];
                        cur_grid->IndexOfMaximumkph = index;
                      }
                    }
                  }
                }
              }

              if (RadiationPressure && PP->Radius >= PP->SourcePositionDiff) {
                const double rp_base = RadiationPressureConversion * RadiationPressureScale * dP *
                                       PP->Energy / static_cast<double>(density[index]);
                if (use_buf || nthr == 1) {
                  acc_rpres[0][index] += static_cast<Real>(rp_base * dir_vec[0]);
                  acc_rpres[1][index] += static_cast<Real>(rp_base * dir_vec[1]);
                  acc_rpres[2][index] += static_cast<Real>(rp_base * dir_vec[2]);
                } else {
                  for (Eint dim = 0; dim < 3; dim++) {
                    const Real drpres = static_cast<Real>(rp_base * dir_vec[dim]);
#ifdef _OPENMP
#pragma omp atomic
#endif
                    acc_rpres[dim][index] += drpres;
                  }
                }
              }

              PP->CurrentTime += cdt;
              PP->Photons -= dP;
              PP->Radius += ddr;

              if (PauseMe) {
                grid *MoveToGrid = NULL;
                Eint DeltaLevel = 0;
                Eint DeleteMe = FALSE;
                cur_grid->RegridPausedPhotonPackage(&PP, ctx.parent, &MoveToGrid, DeltaLevel,
                                                    DeleteMe, DomainWidth, LightSpeed);
                if (DeleteMe == TRUE) {
                  thr.free_pkg(PP);
                } else {
                  const Eint dst_fid = (MoveToGrid != NULL) ? MoveToGrid->RTGridFlatID : cur_fid;
                  thr.paused_out.emplace_back(PP, dst_fid);
                }
                ray_alive = false;
                break;
              }

              if (PP->Photons < MinimumPhotonFlux * (solid_angle * Area_inv) ||
                  PP->ColumnDensity > tau_delete) {
                thr.free_pkg(PP);
                ray_alive = false;
                break;
              }

              if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0 &&
                  PP->Photons < flux_floor * solid_angle) {
                thr.free_pkg(PP);
                ray_alive = false;
                break;
              }

              if (PP->CurrentTime >= WalkEndTime) {
                if (RadiativeTransferAdaptiveTimestep) {
                  thr.free_pkg(PP);
                } else {
                  thr.finished_out.emplace_back(PP, cur_fid);
                }
                ray_alive = false;
                break;
              }

              gidx[direction] += u_sign[direction];
              cindex += u_sign[direction] * offset[direction];
            }  // inner cell walk loop
          }  // cross-grid while(ray_alive)
        }  // ray-tree LIFO stack
      }  // omp for over ray_roots

      /* Build reduction plan and splice paused/finished lists on one thread */
#ifdef _OPENMP
#pragma omp single
#endif
      {
        for (int t = 0; t < nthr; t++) {
          ThrRTState &ts = g_thr_states[t];
          if (ts.err_flag)
            any_err = 1;
          for (Eint ei = 1; ei < 4; ei++)
            EscapedPhotonCount[ei] += ts.escaped[ei];
          for (Eint fid : ts.direct_touched_fids) {
            grid_ctx[fid].g->HasRadiation = TRUE;
            grid_ctx[fid].g->RTFieldsDirty = TRUE;
          }
          for (Eint fid : ts.touched_fids) {
            if (touched_seen[fid] == 0) {
              touched_seen[fid] = 1;
              all_touched_fids.push_back(fid);
            }
          }
          for (const auto &pr : ts.paused_out) {
            grid *dst = grid_ctx[pr.second].g;
            if (dst->PausedPhotonPackages->NextPackage == NULL)
              grids_with_paused.push_back(pr.second);
            PhotonPackageEntry *p = pr.first;
            InsertPhotonAfter(dst->PausedPhotonPackages, p);
            dst->NumberOfPhotonPackages++;
          }
          for (const auto &fr : ts.finished_out) {
            grid *dst = grid_ctx[fr.second].g;
            PhotonPackageEntry *p = fr.first;
            InsertPhotonAfter(dst->FinishedPhotonPackages, p);
            dst->NumberOfPhotonPackages++;
          }
        }

        const Eint chunk_cells = 2048;
        for (Eint fid : all_touched_fids) {
          touched_seen[fid] = 0;
          grid_ctx[fid].g->HasRadiation = TRUE;
          grid_ctx[fid].g->RTFieldsDirty = TRUE;
          const Eint c_begin = static_cast<Eint>(contrib_threads.size());
          for (int t = 0; t < nthr; t++) {
            if (g_thr_states[t].buf_off[fid] != kRTNoSlot)
              contrib_threads.push_back(t);
          }
          const Eint c_cnt = static_cast<Eint>(contrib_threads.size()) - c_begin;
          const Eint sz = grid_ctx[fid].size;
          for (Eint c0 = 0; c0 < sz; c0 += chunk_cells) {
            const Eint c1 = enzo::min(c0 + chunk_cells, sz);
            red_chunks.push_back({fid, c0, c1, c_begin, c_cnt, Real(0.0), INT_UNDEFINED});
          }
        }
      }  // omp single (implicit barrier)

      /* Parallel lock-free reduction of per-thread tile buffers into BaryonField */
      const Eint nchunks = static_cast<Eint>(red_chunks.size());
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (Eint ci = 0; ci < nchunks; ci++) {
        ReduceChunk &rc = red_chunks[ci];
        const RTGridCtx &ctx = grid_ctx[rc.fid];
        const std::size_t szu = static_cast<std::size_t>(ctx.size);
        const Eint c0 = rc.c0;
        const Eint c1 = rc.c1;

        Real *dst_kph0 = ctx.kph[0];
        Real *dst_kph1 = ctx.kph[1];
        Real *dst_kph2 = ctx.kph[2];
        Real *dst_gamma = ctx.gamma;
        Real *dst_rp0 = ctx.rpres[0];
        Real *dst_rp1 = ctx.rpres[1];
        Real *dst_rp2 = ctx.rpres[2];

        for (Eint k = 0; k < rc.contrib_count; k++) {
          const int t = contrib_threads[rc.contrib_begin + k];
          const Real *src_base = g_thr_states[t].arena.data() + g_thr_states[t].buf_off[rc.fid];
          const Real *src_k0 = src_base;
          const Real *src_g = src_base + 3 * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (Eint c = c0; c < c1; c++) {
            dst_kph0[c] += src_k0[c];
            dst_gamma[c] += src_g[c];
          }
          if (RadiativeTransferHydrogenOnly == FALSE) {
            const Real *src_k1 = src_base + szu;
            const Real *src_k2 = src_base + 2 * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (Eint c = c0; c < c1; c++) {
              dst_kph1[c] += src_k1[c];
              dst_kph2[c] += src_k2[c];
            }
          }
          if (RadiationPressure) {
            const Real *src_rp0 = src_base + 4 * szu;
            const Real *src_rp1 = src_base + 5 * szu;
            const Real *src_rp2 = src_base + 6 * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (Eint c = c0; c < c1; c++) {
              dst_rp0[c] += src_rp0[c];
              dst_rp1[c] += src_rp1[c];
              dst_rp2[c] += src_rp2[c];
            }
          }
        }

        if (track_ifront) {
          Real local_max = Real(0.0);
          Eint local_idx = INT_UNDEFINED;
          for (Eint k = 0; k < rc.contrib_count; k++) {
            const int t = contrib_threads[rc.contrib_begin + k];
            const uint8_t *imask =
                g_thr_states[t].ifront_arena.data() + g_thr_states[t].ifront_off[rc.fid];
            for (Eint c = c0; c < c1; c++) {
              if (imask[c] != 0 && dst_kph0[c] > local_max) {
                local_max = dst_kph0[c];
                local_idx = c;
              }
            }
          }
          rc.max_kph = local_max;
          rc.max_idx = local_idx;
        }
      }  // omp for over red_chunks (implicit barrier)

      /* Reset per-thread sparse slot map */
      thr.reset_slots();
    }  // omp parallel

    if (any_err) {
      ENZO_FAIL("Bad photon type in EvolvePhotonsUnifiedLocal.");
    }

    if (track_ifront) {
      for (const ReduceChunk &rc : red_chunks) {
        if (rc.max_idx != INT_UNDEFINED) {
          grid *g = grid_ctx[rc.fid].g;
          if (rc.max_kph > g->MaximumkphIfront) {
            g->MaximumkphIfront = rc.max_kph;
            g->IndexOfMaximumkph = rc.max_idx;
          }
        }
      }
    }

    /* Merge paused photons if source clustering paused any rays */
    Eint round_merges = 0;
    if (RadiativeTransferSourceClustering && !grids_with_paused.empty()) {
      for (Eint fid : grids_with_paused) {
        round_merges += grid_ctx[fid].g->MergePausedPhotonPackages();
      }
    }
    nmerges_out += round_merges;
    if (round_merges == 0)
      break;
  }  // end unified transport + clustering merge rounds

  return SUCCESS;
}
