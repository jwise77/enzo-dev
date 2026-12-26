/***********************************************************************
/
/  DETERMINES WHETHER THE STAR PARTICLE IS RADIATIVE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include <algorithm>
#include "LevelHierarchy.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

/* Return true if this Star is an active radiative source at simulation code time Time.
   Excludes passive remnants, WDs, unresolved stars, NS binaries, unborn stars (type <= 0),
   and post-merger/NSB binary stages; restricts FeedbackFlag to radiative states and checks
   Time in [BirthTime, BirthTime + LifeTime] and Mass > tiny_number.
   For IndividualStar/IndividualStarPopIII, tests effective mass (BirthMass, or
   SecondaryBirthMass in kSecondaryAlive) against radiation_min_mass (or ot_radiation_mass
   when sub-ionizing/FUV/LW/IR bands are active); BlackHole/MBH with an accretion schedule
   also require positive accretion_rate[0] [Msun/s]. Host-only read. */
bool Star::IsARadiationSource(FLOAT Time) {
  if (type == IndividualStarWD || type == IndividualStarRemnant ||
      type == IndividualStarUnresolved || type == NSBinary || type <= 0) {
    return false;
  }
  const auto bstage = static_cast<enzo::star::PopIIIBinaryStage>(this->BinaryStage);
  if (bstage == enzo::star::PopIIIBinaryStage::kNSBinary ||
      bstage == enzo::star::PopIIIBinaryStage::kMergedOrDead) {
    return false;
  }
  // Require an eligible radiative feedback state, active age window, and non-zero mass.
  const bool rule0 = (FeedbackFlag == NO_FEEDBACK || FeedbackFlag == CONT_SUPERNOVA ||
                      FeedbackFlag == MBH_THERMAL || FeedbackFlag == MBH_JETS ||
                      FeedbackFlag == INDIVIDUAL_STAR_STELLAR_WIND);
  const bool rule1 = (Time >= BirthTime && Time <= BirthTime + LifeTime && type > 0);
  const bool rule3 = (Mass > tiny_number);
  if (!rule0 || !rule1 || !rule3) {
    return false;
  }
  // Individual stars lower their mass cutoff when optically thin or sub-ionizing RT is on;
  // Pop III binaries use SecondaryBirthMass once the primary has already died.
  if (type == IndividualStar || type == IndividualStarPopIII) {
    const auto &p = enzo::star::GlobalIndividualStarParams();
    Real min_m = p.radiation_min_mass;
#ifdef TRANSFER
    const bool rt_sub_ionizing =
        (RadiativeTransfer != FALSE) &&
        (RadiativeTransferOpticallyThinH2 == FALSE || p.rt_optically_thin_ir == 0);
#else
    const bool rt_sub_ionizing = false;
#endif
    if (p.fuv_heating != 0 || p.lw_radiation != 0 || p.ir_radiation != 0 || rt_sub_ionizing) {
      min_m = std::min(min_m, p.ot_radiation_mass);
    }
    Real m_eff = (BirthMass > Real(0.0)) ? BirthMass : Mass;
    if (type == IndividualStarPopIII && bstage == enzo::star::PopIIIBinaryStage::kSecondaryAlive &&
        SecondaryBirthMass > Real(0.0)) {
      m_eff = SecondaryBirthMass;
    }
    return m_eff >= min_m;
  }
  // BlackHole and MBH sources with a schedule only shine while accretion_rate[0] > 0.
  const bool rule2 =
      ((type == BlackHole || type == MBH) && naccretions > 0 && accretion_rate != NULL)
          ? (accretion_rate[0] > tiny_number)
          : true;
  return rule2;
}
