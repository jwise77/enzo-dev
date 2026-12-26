
/***********************************************************************
/
/  AN EXAMPLE ACTIVE PARTICLE TYPE
/
/  written by: Matthew Turk
/  date:       May, 2011
/
/  PURPOSE:
/
************************************************************************/

#include "ActiveParticle_PopIII.h"
#include "ActiveParticle.h"

Real CalculatePopIIILifetime(Real Mass);

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class PopIIIGrid : private grid {
  friend class ActiveParticleType_PopIII;
};

Real ActiveParticleType_PopIII::OverDensityThreshold = FLOAT_UNDEFINED;
Real ActiveParticleType_PopIII::MetalCriticalFraction = FLOAT_UNDEFINED;
Real ActiveParticleType_PopIII::H2CriticalFraction = FLOAT_UNDEFINED;
Real ActiveParticleType_PopIII::StarMass = FLOAT_UNDEFINED;

// get some parameters from the Param object
int ActiveParticleType_PopIII::InitializeParticleType() {
  OverDensityThreshold = PopIIIOverDensityThreshold;
  MetalCriticalFraction = PopIIIMetalCriticalFraction;
  H2CriticalFraction = PopIIIH2CriticalFraction;
  StarMass = PopIIIStarMass;

  ActiveParticleType::SetupBaseParticleAttributes(ActiveParticleType_PopIII::AttributeHandlers);

  return SUCCESS;
}

// Evaluates Population III star formation criteria on finest-level cells of thisgrid_orig
// and inserts new ActiveParticleType_PopIII particles into supp_data.NewParticles.
//
// Physics & units:
//   - Requires code density >= OverDensityThreshold, converging velocity divergence
//     (forward difference for face-centered Zeus_Hydro, centered otherwise),
//     CoolingTime <= tdyn when Temperature > 1.1e4 K (tdyn from gas + dark matter
//     density in CGS converted via TimeUnits), metallicity <= MetalCriticalFraction when
//     present, and H2Fraction >= H2CriticalFraction.
//   - Under RadiativeTransfer particles spawn with Mass = 0 for subsequent accretion;
//     otherwise mass is min(0.5 * bmass, StarMass) in solar masses converted to code
//     density via MassUnits * CellVolume. Lifetime is converted from yr to code time.
//
// Residency: calls RequireOnHost (kBaryons | kParticles, kReadOnly) on thisgrid_orig;
// local per-grid execution with no MPI collectives or gas-mass draining here.
int ActiveParticleType_PopIII::EvaluateFormation(grid *thisgrid_orig,
                                                 ActiveParticleFormationData &supp_data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadOnly);
  }
  PopIIIGrid *tg = static_cast<PopIIIGrid *>(thisgrid_orig);

  Real bmass, div, dtot, tdyn, LifetimeInYears;
  int i, j, k, index, offset_y, offset_z;

  /* Make it pretty */

  Real *density = tg->BaryonField[supp_data.DensNum];
  Real *velx = tg->BaryonField[supp_data.Vel1Num];
  Real *vely = tg->BaryonField[supp_data.Vel2Num];
  Real *velz = tg->BaryonField[supp_data.Vel3Num];

  bool HasMetalField = (supp_data.MetalNum != -1 || supp_data.ColourNum != -1);

  int GridDimension[3] = {tg->GridDimension[0], tg->GridDimension[1], tg->GridDimension[2]};

  // Pre-calculate serialized offsets for the 3D data field.  Used for
  // the divergence.
  offset_y = tg->GridDimension[0];
  offset_z = tg->GridDimension[0] * tg->GridDimension[1];
  Real CellVolume = Real(1);
  for (int d = 0; d < tg->GridRank; d++)
    CellVolume *= tg->CellWidth[d][0];

  for (k = tg->GridStartIndex[2]; k <= tg->GridEndIndex[2]; k++) {
    for (j = tg->GridStartIndex[1]; j <= tg->GridEndIndex[1]; j++) {
      index = GRIDINDEX_NOGHOST(tg->GridStartIndex[0], j, k);
      for (i = tg->GridStartIndex[0]; i <= tg->GridEndIndex[0]; i++, index++) {
        // 0. If no more room for particles, quit.
        if (supp_data.NumberOfNewParticles >= supp_data.MaxNumberOfNewParticles)
          continue;

        // 1. Finest level of refinement
        if (tg->BaryonField[tg->NumberOfBaryonFields][index] != 0.0)
          continue;

        // 2. Density greater than threshold
        if (density[index] < OverDensityThreshold)
          continue;

        /* 3. Negative divergence: For ZEUS, the velocities are
	   face-centered, and all of the other routines have
	   cell-centered velocities. */

        if (HydroMethod == Zeus_Hydro) {
          div = velx[index + 1] - velx[index] + vely[index + offset_y] - vely[index] +
                velz[index + offset_z] - velz[index];
        } else {
          div = velx[index + 1] - velx[index - 1] + vely[index + offset_y] -
                vely[index - offset_y] + velz[index + offset_z] - velz[index - offset_z];
        }

        if (div > 0.0)
          continue;

        // 4. t_cool < t_freefall (skip if T > 11000 K)
        dtot = (density[index] + supp_data.DarkMatterDensity[index]) * supp_data.DensityUnits;
        tdyn = sqrt(3.0 * M_PI / 32.0 / GravConst / dtot) / supp_data.TimeUnits;
        if (tdyn < supp_data.CoolingTime[index] && supp_data.Temperature[index] > 1.1e4)
          continue;

        // 5. If metallicity is greater than the critical metallicity
        if (HasMetalField && supp_data.TotalMetals[index] > MetalCriticalFraction)
          continue;

        // 6. Require some H2 fraction to form a metal-free star
        if (supp_data.H2Fraction[index] < H2CriticalFraction)
          continue;

        /*
	 * ====================================================================
	 * PARTICLE CREATION
	 * ====================================================================
	 */

        /* Compute the lifetime of a Pop III star, given its mass.
	   Note for an IMF, we have to recompute this after the random
	   sampling. */

        ActiveParticleType_PopIII *np = new ActiveParticleType_PopIII();
        supp_data.NumberOfNewParticles++;
        supp_data.NewParticles.insert(*np);
        //fprintf(stderr, "G_APH: Creating !\n");

        LifetimeInYears = CalculatePopIIILifetime(StarMass);

        // Mass of the star will be assigned by the accretion routines.
        if (RadiativeTransfer) {
          np->Mass = 0.0;
          np->Lifetime = LifetimeInYears * yr_s / supp_data.TimeUnits;
        } else {
          bmass = static_cast<Real>(density[index] * supp_data.MassUnits * CellVolume / SolarMass);
          np->Mass = static_cast<Real>(enzo::min(Real(0.5) * bmass, StarMass) * SolarMass /
                                       (supp_data.MassUnits * CellVolume));
          np->Lifetime = LifetimeInYears * yr_s / supp_data.TimeUnits;
        }

        np->type = PopIII;
        np->BirthTime = tg->Time;

        np->pos[0] = tg->CellLeftEdge[0][i] + 0.5 * tg->CellWidth[0][i];
        np->pos[1] = tg->CellLeftEdge[1][j] + 0.5 * tg->CellWidth[1][j];
        np->pos[2] = tg->CellLeftEdge[2][k] + 0.5 * tg->CellWidth[2][k];

        /*
	  Star velocities averaged over multiple cells to avoid
	  "runaway star particle" phenomenon imethod = 2 is zeus,
	  otherwise PPM
	*/

        const auto tvel = tg->AveragedVelocityAtCell(index, supp_data.DensNum, supp_data.Vel1Num);
        np->vel[0] = tvel[0];
        np->vel[1] = tvel[1];
        np->vel[2] = tvel[2];

        /* Set the metallicity */

        if (HasMetalField)
          np->Metallicity = supp_data.TotalMetals[index];
        else
          np->Metallicity = 0.0;

      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  return SUCCESS;
}

void ActiveParticleType_PopIII::DescribeSupplementalData(ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.H2Fraction = true;
  flags.CoolingTime = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

bool ActiveParticleType_PopIII::IsARadiationSource(FLOAT Time) {
  return true;
}

// Allocates an ActiveParticleType_PopIII instance, inserts it into data.NewParticles,
// and populates its attributes from slot particle_index on thisgrid_orig. Calls
// RequireOnHost (kBaryons | kParticles, kReadOnly) before reading grid particle arrays.
int ActiveParticleType_PopIII::CreateParticle(grid *thisgrid_orig,
                                              ActiveParticleFormationData &data,
                                              int particle_index) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadOnly);
  }
  ActiveParticleType_PopIII *np = new ActiveParticleType_PopIII();
  data.NumberOfNewParticles++;
  data.NewParticles.insert(*np);
  np->PopulateFromGridParticle(thisgrid_orig, data, particle_index);
  if (debug && data.NumberOfNewParticles > 0)
    enzo::print(stderr, "AP_PopIII: Have created {} new particles\n", data.NumberOfNewParticles);

  return SUCCESS;
}
ActiveParticleType_info *RegisterActiveParticle_PopIII() {
  static ActiveParticleType_info *info = register_ptype<ActiveParticleType_PopIII>("PopIII");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_PopIII::AttributeHandlers;
