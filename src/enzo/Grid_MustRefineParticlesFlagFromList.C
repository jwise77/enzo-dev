/***********************************************************************
/
/  GRID CLASS (FIND AND FLAG PARTICLES AS MUST REFINE FROM LIST OF PARTICLE IDS)
/
/  written by: Christine Simpson & Greg Bryan
/  date:       December 2009
/  modified1:
/
/  PURPOSE:Find Particles which match the provided list of particle id 
/  numbers and flag them as must refine particles.  The particle list must 
/  be called MustRefineParticlesFlaggingList.in.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <string>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoTableBroadcast.h"
#include "CosmologySimulationHelpers.h"
#include "Grid.h"

namespace {
bool g_must_refine_list_loaded = false;
std::vector<PINT> g_must_refine_ids;

void ParseMustRefineFlaggingList(std::string_view text) {
  g_must_refine_ids.clear();
  enzo::MemoryLineReader reader(text);
  char line[MAX_LINE_LENGTH];
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#') {
      PINT id = 0;
      if (enzo::scan_values(line, id) == 1) {
        g_must_refine_ids.push_back(id);
      }
    }
  }
  std::sort(g_must_refine_ids.begin(), g_must_refine_ids.end());
  g_must_refine_ids.erase(std::unique(g_must_refine_ids.begin(), g_must_refine_ids.end()),
                          g_must_refine_ids.end());
  g_must_refine_list_loaded = true;
}
}  // namespace

Eint InitializeMustRefineParticlesFlaggingList() {
  std::string list_text;
  if (!enzo::read_text_file_rank0_bcast("MustRefineParticlesFlaggingList.in", list_text)) {
    ENZO_FAIL("Error opening MustRefineParticlesFlaggingList.in");
  }
  ParseMustRefineFlaggingList(list_text);
  return SUCCESS;
}

Eint grid::MustRefineParticlesFlagFromList() {
  if (MyProcessorNumber != ProcessorNumber || NumberOfParticles <= 0)
    return SUCCESS;

  if (!g_must_refine_list_loaded) {
    std::string list_text;
    if (!enzo::read_text_file_local("MustRefineParticlesFlaggingList.in", list_text)) {
      ENZO_FAIL("Error opening MustRefineParticlesFlaggingList.in");
    }
    ParseMustRefineFlaggingList(list_text);
  }

  if (debug)
    enzo::print("P({}): ParticlesFound = {}\n", MyProcessorNumber, g_must_refine_ids.size());

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

  Eint ParticlesFlagged = 0;
  for (Eint i = 0; i < NumberOfParticles; i++) {
    if (std::binary_search(g_must_refine_ids.begin(), g_must_refine_ids.end(), ParticleNumber[i])) {
      ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
      ParticlesFlagged++;
    }
  }
  if (ParticlesFlagged > 0)
    enzo::print("P({}): MustRefineParticlesFlagFromList:ParticlesFlagged={}\n", MyProcessorNumber,
                ParticlesFlagged);
  return SUCCESS;
}
