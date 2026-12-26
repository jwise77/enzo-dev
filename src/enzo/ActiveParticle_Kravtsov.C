/***********************************************************************
/
/  KRAVTSOV (2003) STAR FORMATION
/
************************************************************************/

#include "ActiveParticle_Kravtsov.h"

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class KravtsovGrid : private grid {
  friend class ActiveParticleType_Kravtsov;
};

/* Note that we only refer to SampleParticleGrid here. 
 * Given a grid object, we static case to get this:
 *
 *    SampleParticleGrid *thisgrid =
 *      static_cast<SampleParticleGrid *>(thisgrid_orig); */

Real ActiveParticleType_Kravtsov::DensityThreshold = FLOAT_UNDEFINED;
Real ActiveParticleType_Kravtsov::StarFormationTimeConstant = FLOAT_UNDEFINED;
Real ActiveParticleType_Kravtsov::MinimumStarMass = FLOAT_UNDEFINED;

// Copies global StarMaker parameters into static class thresholds (DensityThreshold in
// proper cm^-3, StarFormationTimeConstant in yr, MinimumStarMass in solar masses),
// sets up base active-particle attribute handlers, and renames the "metallicity" handler
// label to "metallicity_fraction" while keeping its bound field unchanged.
int ActiveParticleType_Kravtsov::InitializeParticleType(void) {
  DensityThreshold = StarMakerOverDensityThreshold;
  StarFormationTimeConstant = StarMakerMinimumDynamicalTime;
  MinimumStarMass = StarMakerMinimumMass;

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_Kravtsov ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  /* We don't want to change the attribute this is tied with, but we do want to
  update the name. */

  for (AttributeVector::iterator it = ah.begin(); it != ah.end(); ++it) {
    if ((*it)->name == "metallicity")
      (*it)->name = "metallicity_fraction";
  }

  return SUCCESS;
}

// Evaluates Kravtsov (2003) density-threshold star formation on finest-level cells of
// thisgrid_orig and inserts spawned ActiveParticleType_Kravtsov particles into
// supp_data.NewParticles.
//
// Units & physics:
//   - DensityThreshold (proper H-equivalent particles cm^-3) is converted to code density
//     via DensityUnits / mh; StarFormationTimeConstant (yr) is converted to code time via
//     yr_s / TimeUnits.
//   - Each eligible cell converts gasfrac = min(0.9, dtFixed / timeconstant) of its gas
//     density if the resulting mass meets MinimumStarMass (solar masses).
//   - np->Mass is stored in code density units and drained conservatively from the cell
//     via DrainActiveParticleMassFromCell; velocities use AveragedVelocityAtCell.
//
// Residency: calls RequireOnHost (kBaryons | kParticles, kReadWrite) on thisgrid_orig;
// local per-grid execution with no MPI collectives.
int ActiveParticleType_Kravtsov::EvaluateFormation(grid *thisgrid_orig,
                                                   ActiveParticleFormationData &supp_data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadWrite);
  }
  KravtsovGrid *tg = static_cast<KravtsovGrid *>(thisgrid_orig);

  /* Make it pretty */

  Real *density = tg->BaryonField[supp_data.DensNum];
  //  float *velx = tg->BaryonField[supp_data.Vel1Num];
  //  float *vely = tg->BaryonField[supp_data.Vel2Num];
  //  float *velz = tg->BaryonField[supp_data.Vel3Num];

  Real CellWidthTemp = Real(tg->CellWidth[0][0]);

  bool HasMetalField = (supp_data.MetalNum != -1 || supp_data.ColourNum != -1);

  int GridDimension[3] = {tg->GridDimension[0], tg->GridDimension[1], tg->GridDimension[2]};

  Real gasfrac, starmass, densthresh, timeconstant;
  int i, j, k, index;

  // calculate density threshold.  odthresh is in proper particles per
  // cc and (d1/mproton) gives the mean density of the universe in
  // particles/cm^3 (assuming hydrogen is dominant)

  densthresh = DensityThreshold / (supp_data.DensityUnits / mh);

  // calculate time constant for star formation.  This assumes that
  // the user input is in units of years

  timeconstant =
      StarFormationTimeConstant * static_cast<Real>(enzo::phys::yr_s) / supp_data.TimeUnits;

  // for each zone, : "star" particle is created if the density
  // exceeds some threshold and this is the highest level of
  // refinement.  That's it.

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
        if (density[index] < densthresh)
          continue;

        // Make sure that we never give put than 90% of the cell's mass into a star particle
        gasfrac = enzo::min(0.9, tg->dtFixed / timeconstant);

        // Calculate star mass in solar masses.  If this is less than
        // the user-defined threshold mass, do NOT make a star in this
        // cell.  This is not exactly in keeping with the spirit of
        // the Kravtsov algorithm, and is somewhat degenerate with the
        // density threshold, but we really don't want millions and
        // millions of star particles.

        starmass = gasfrac * density[index] * supp_data.DensityUnits *
                   pow(supp_data.LengthUnits * CellWidthTemp, 3) / SolarMass;

        // Do not allow stars with mass less than MinimumStarMass
        if (starmass < MinimumStarMass)
          continue;

        /*
	 * ====================================================================
	 * PARTICLE CREATION
	 * ====================================================================
	 */

        ActiveParticleType_Kravtsov *np = new ActiveParticleType_Kravtsov();
        supp_data.NewParticles.insert(*np);
        supp_data.NumberOfNewParticles++;

        np->Mass = gasfrac * density[index];
        DrainActiveParticleMassFromCell(thisgrid_orig, supp_data, index, gasfrac * density[index]);

        np->type = np->GetEnabledParticleID();
        np->level = supp_data.level;
        np->GridID = supp_data.GridID;
        np->CurrentGrid = thisgrid_orig;
        np->BirthTime = tg->Time;
        np->DynamicalTime = timeconstant;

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

void ActiveParticleType_Kravtsov::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.MetalField = true;
}

ActiveParticleType_info *RegisterActiveParticle_Kravtsov() {
  static ActiveParticleType_info *info = register_ptype<ActiveParticleType_Kravtsov>("Kravtsov");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_Kravtsov::AttributeHandlers;
