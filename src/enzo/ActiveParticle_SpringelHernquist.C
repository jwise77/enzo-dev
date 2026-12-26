/***********************************************************************
/
/  SPRINGEL & HERNQUIST STAR FORMATION
/
/  written by: Stephen Skory
/  date:       October, 2011
/
/  PURPOSE:
/
************************************************************************/

#include "ActiveParticle_SpringelHernquist.h"

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class SpringelHernquistGrid : private grid {
  friend class ActiveParticleType_SpringelHernquist;
};

/* Note that we only refer to SpringelHernquistGrid here. 
 * Given a grid object, we static case to get this:
 *
 *    SpringelHernquistGrid *thisgrid =
 *      static_cast<SpringelHernquistGrid *>(thisgrid_orig); */

Real ActiveParticleType_SpringelHernquist::OverDensityThreshold = FLOAT_UNDEFINED;
Real ActiveParticleType_SpringelHernquist::PhysicalDensityThreshold = FLOAT_UNDEFINED;
Real ActiveParticleType_SpringelHernquist::MinimumDynamicalTime = FLOAT_UNDEFINED;
Real ActiveParticleType_SpringelHernquist::MinimumMass = FLOAT_UNDEFINED;

// Copies Springel & Hernquist runtime parameters into class-wide thresholds (overdensity,
// physical density, dynamical time, minimum mass), registers base active-particle handlers,
// and renames the "metallicity" attribute to "metallicity_fraction" for schema compatibility.
int ActiveParticleType_SpringelHernquist::InitializeParticleType() {
  // get some parameters from the Param object

  OverDensityThreshold = StarMakerOverDensityThreshold;
  PhysicalDensityThreshold = StarMakerSHDensityThreshold;
  MinimumDynamicalTime = StarMakerMinimumDynamicalTime;
  MinimumMass = StarMakerMinimumMass;

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_SpringelHernquist ap;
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

// Evaluates stochastic Springel & Hernquist (2003, MNRAS, 339, 289) star formation on
// finest-level cells exceeding OverDensityThreshold, implementing Eqs. 16, 18, 21, and 39.
// Expects CGS/code unit factors in supp_data (CoolingRate in erg s^-1 cm^-3, Temperature
// in K, DensityUnits in g cm^-3) and pulls grid baryons and particles read-write to host.
// Creates star particles of mass min(MinimumMass / bmass, 0.5) * rho, drains matching mass
// via DrainActiveParticleMassFromCell, and initializes velocities from cell averages.
int ActiveParticleType_SpringelHernquist::EvaluateFormation(
    grid *thisgrid_orig, ActiveParticleFormationData &supp_data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadWrite);
  }
  SpringelHernquistGrid *tg = static_cast<SpringelHernquistGrid *>(thisgrid_orig);

  Real bmass, tstar;
  int i, j, k, index;
  Real r_float, y, x, pstar, starfraction, usn;
  Real msolar = SolarMass, mproton = mh, beta = 0.1, sqrtepssn = 2.0e24, kb = kboltz;

  // Define the energy output from supernovae

  usn = (1. - beta) * sqrtepssn / beta / msolar;  // Below Eq (2)
  usn = usn * sqrtepssn;  // this trick done to avoid floating-point issues (BWO)

  /* Make it pretty */

  Real *density = tg->BaryonField[supp_data.DensNum];

  bool HasMetalField = (supp_data.MetalNum != -1 || supp_data.ColourNum != -1);

  int GridDimension[3] = {tg->GridDimension[0], tg->GridDimension[1], tg->GridDimension[2]};
  Real CellVolume = Real(1);
  for (int d = 0; d < tg->GridRank; d++)
    CellVolume *= tg->CellWidth[d][0];

  // Pre-calculate serialized offsets for the 3D data field.  Used for
  // the divergence.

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

        // Calculate star formation timescale. Eq 21.
        tstar = yr_s * MinimumDynamicalTime *
                pow(density[index] * supp_data.DensityUnits / PhysicalDensityThreshold, -0.5);

        /* note: minus sign is because 'coolrate' is actual backwards: when coolrate is 
	 * negative, gas is cooling (which is the opposite of how it's defined in Springel
	 * & Hernquist 2003, MNRAS, 339, 289, eqtn. 16 */
        const Real denom =
            beta * usn - (1.0 - beta) * 1.5 * kb * supp_data.Temperature[index] / 0.6 / mproton;
        if (denom <= Real(0.0) || density[index] <= Real(0.0)) {
          continue;
        }
        y = -1.0 * tstar * supp_data.CoolingRate[index] /
            (density[index] * supp_data.DensityUnits) / denom;

        // Calculate the fraction of mass in cold clouds.
        if (y <= 0) {
          x = 0;
        } else {
          x = 1. + 1. / 2. / y - sqrt(1. / y + 1. / 4. / y / y);  // Eq(18)
        }

        // Calculate total baryon mass in the cell in SolarMass.
        bmass = static_cast<Real>(density[index] * supp_data.MassUnits * CellVolume / SolarMass);

        // Calculate a parameter which is compared to a random number.
        pstar = (bmass / MinimumMass) *
                (1. - exp(-(1. - beta) * x * tg->dtFixed * supp_data.TimeUnits / tstar));  // Eq(39)

        // Make the random number.
        r_float = Real(rand()) / Real(RAND_MAX);

        // Finally, if this random number is smaller than pstar, make a star.
        if (r_float > pstar)
          continue;

        /*
	 * ====================================================================
	 * PARTICLE CREATION
	 * ====================================================================
	 */

        starfraction = enzo::min(MinimumMass / bmass, 0.5);

        ActiveParticleType_SpringelHernquist *np = new ActiveParticleType_SpringelHernquist();
        supp_data.NumberOfNewParticles++;
        supp_data.NewParticles.insert(*np);
        //fprintf(stderr, "G_APH: Creating !\n");

        // Give the star mass and then remove the same from the grid.
        np->Mass = starfraction * density[index];
        DrainActiveParticleMassFromCell(thisgrid_orig, supp_data, index,
                                        starfraction * density[index]);

        np->type = np->GetEnabledParticleID();
        np->level = supp_data.level;
        np->GridID = supp_data.GridID;
        np->CurrentGrid = thisgrid_orig;
        np->BirthTime = tg->Time;
        np->DynamicalTime = tstar / supp_data.TimeUnits;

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

void ActiveParticleType_SpringelHernquist::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.CoolingRate = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

ActiveParticleType_info *RegisterActiveParticle_SpringelHernquist() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_SpringelHernquist>("SpringelHernquist");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_SpringelHernquist::AttributeHandlers;
