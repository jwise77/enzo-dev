#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
void MHDCTSetupFieldLabels(void);

void grid::ApplyFieldSchema(const enzo::init::FieldSchema &schema) {
  schema.apply_to_fields(FieldType, NumberOfBaryonFields);
}

namespace enzo {
namespace init {

FieldSchema BuildUniformGridFieldSchema(Eint rank) {
  FieldSchema schema;
  schema.add_hydro(HydroFieldOrder::TotalEnergyFirst, rank, HydroMethod > 2,
                   DualEnergyFormalism != 0);
  schema.add_mhd(UseMHD != 0, UseMHD != 0 && HydroMethod == MHD_RK,
                 UseMHD != 0 && UsePoissonDivergenceCleaning != 0);
  schema.add_cr(CRModel != 0);
  schema.add_grav_potential(WritePotential != 0, "Grav_Potential");
  schema.add_species(TestProblemData.MultiSpecies);
  schema.add_metals(TestProblemData.UseMetallicityField != 0, StarMakerTypeIaSNe != 0,
                    StarMakerTypeIISNeMetalField != 0, TestProblemData.MultiMetals != 0);
  schema.add_glover(TestProblemData.GloverChemistryModel);
  return schema;
}

FieldSchema BuildCoolingTestFieldSchema(Eint rank) {
  FieldSchema schema;
  schema.add_hydro(HydroFieldOrder::TotalEnergyFirst, rank, false, DualEnergyFormalism != 0);
  schema.add_species(TestProblemData.MultiSpecies);
  schema.add_metals(TestProblemData.UseMetallicityField != 0, false, false,
                    TestProblemData.MultiMetals != 0);
  return schema;
}

void RegisterGlobalFieldSchema(const FieldSchema &schema, bool setup_mhdct_labels) {
  schema.apply_to_labels(DataLabel, DataUnits);
  if (setup_mhdct_labels && UseMHDCT) {
    MHDCTSetupFieldLabels();
  }
}

void RegisterUniformGridDataLabels(Eint rank, bool setup_mhdct_labels) {
  RegisterGlobalFieldSchema(BuildUniformGridFieldSchema(rank), setup_mhdct_labels);
}

void SetDefaultMinMassForRefinement(const TopGridData &meta, Eint method_slot, Eint power) {
  if (MinimumMassForRefinement[method_slot] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[method_slot] = ComputeDefaultMinMassForRefinement(
        MinimumOverDensityForRefinement[method_slot], meta.TopGridRank, DomainLeftEdge,
        DomainRightEdge, meta.TopGridDims, power);
  }
}

void ClearLevelArray(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY]) {
  for (Eint level = 0; level < MAX_DEPTH_OF_HIERARCHY; ++level) {
    level_array[level] = NULL;
  }
}

Eint ProjectHierarchyToParents(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY],
                               Eint max_level) {
  for (Eint level = max_level; level > 0; --level) {
    LevelHierarchyEntry *temp = level_array[level];
    while (temp != NULL) {
      if (temp->GridData->ProjectSolutionToParentGrid(
              *temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
        enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid.\n");
        return FAIL;
      }
      temp = temp->NextGridThisLevel;
    }
  }
  return SUCCESS;
}

Eint RefineHierarchyAtStart(TopGridData &meta, HierarchyEntry &top_grid,
                            const std::function<Eint(grid *, Eint)> &init_subgrid_fn,
                            const RefineAtStartOptions &opts,
                            const std::function<Eint(LevelHierarchyEntry *[])> &pre_project_fn) {
  const Eint max_level = (opts.max_level < 0) ? MaximumRefinementLevel : opts.max_level;
  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY];
  ClearLevelArray(level_array);
  AddLevel(level_array, &top_grid, 0);

  for (Eint level = 0; level < max_level; ++level) {
    if (RebuildHierarchy(&meta, level_array, level) == FAIL) {
      enzo::print(stderr, "Error in RebuildHierarchy.\n");
      return FAIL;
    }
    if (level_array[level + 1] == NULL) {
      break;
    }
    LevelHierarchyEntry *temp = level_array[level + 1];
    while (temp != NULL) {
      if (init_subgrid_fn(temp->GridData, level + 1) == FAIL) {
        return FAIL;
      }
      temp = temp->NextGridThisLevel;
    }
  }

  if (pre_project_fn && pre_project_fn(level_array) == FAIL) {
    return FAIL;
  }

  if (opts.project_to_parent) {
    if (ProjectHierarchyToParents(level_array, max_level) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

Eint ReadTestProblemChemistryParam(const char *line, bool include_inner, bool include_glover) {
  Eint ret = 0;
  ret += enzo::read_param(line, "TestProblemHydrogenFractionByMass",
                          TestProblemData.HydrogenFractionByMass);
  ret += enzo::read_param(line, "TestProblemDeuteriumToHydrogenRatio",
                          TestProblemData.DeuteriumToHydrogenRatio);

  ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIIIFraction", TestProblemData.HeIII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHMFraction", TestProblemData.HM_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialH2IFraction", TestProblemData.H2I_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialH2IIFraction", TestProblemData.H2II_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialDIFraction", TestProblemData.DI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialDIIFraction", TestProblemData.DII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHDIFraction", TestProblemData.HDI_Fraction);

  ret +=
      enzo::read_param(line, "TestProblemUseMetallicityField", TestProblemData.UseMetallicityField);
  ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                          TestProblemData.MetallicityField_Fraction);
  ret += enzo::read_param(line, "TestProblemMultiMetals", TestProblemData.MultiMetals);
  ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField1Fraction",
                          TestProblemData.MultiMetalsField1_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField2Fraction",
                          TestProblemData.MultiMetalsField2_Fraction);

  if (include_inner) {
    ret += enzo::read_param(line, "TestProblemInitialHIFractionInner",
                            TestProblemData.HI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHIIFractionInner",
                            TestProblemData.HII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIFractionInner",
                            TestProblemData.HeI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFractionInner",
                            TestProblemData.HeII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIIFractionInner",
                            TestProblemData.HeIII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHMFractionInner",
                            TestProblemData.HM_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IFractionInner",
                            TestProblemData.H2I_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IIFractionInner",
                            TestProblemData.H2II_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialDIFractionInner",
                            TestProblemData.DI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialDIIFractionInner",
                            TestProblemData.DII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHDIFractionInner",
                            TestProblemData.HDI_Fraction_Inner);
  }

  if (include_glover) {
    ret += enzo::read_param(line, "TestProblemInitialCOIFraction", TestProblemData.COI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCIFraction", TestProblemData.CI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCIIFraction", TestProblemData.CII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOIFraction", TestProblemData.OI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOIIFraction", TestProblemData.OII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialSiIFraction", TestProblemData.SiI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialSiIIFraction", TestProblemData.SiII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialSiIIIFraction", TestProblemData.SiIII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCHIFraction", TestProblemData.CHI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCH2IFraction", TestProblemData.CH2I_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialCH3IIFraction", TestProblemData.CH3II_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialC2IFraction", TestProblemData.C2I_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHCOIIFraction", TestProblemData.HCOII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOHIFraction", TestProblemData.OHI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2OIFraction", TestProblemData.H2OI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialO2IFraction", TestProblemData.O2I_Fraction);

    if (include_inner) {
      ret += enzo::read_param(line, "TestProblemInitialCOIFractionInner",
                              TestProblemData.COI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCIFractionInner",
                              TestProblemData.CI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCIIFractionInner",
                              TestProblemData.CII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOIFractionInner",
                              TestProblemData.OI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOIIFractionInner",
                              TestProblemData.OII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIFractionInner",
                              TestProblemData.SiI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIIFractionInner",
                              TestProblemData.SiII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIIIFractionInner",
                              TestProblemData.SiIII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCHIFractionInner",
                              TestProblemData.CHI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCH2IFractionInner",
                              TestProblemData.CH2I_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCH3IIFractionInner",
                              TestProblemData.CH3II_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialC2IFractionInner",
                              TestProblemData.C2I_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHCOIIFractionInner",
                              TestProblemData.HCOII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOHIFractionInner",
                              TestProblemData.OHI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialH2OIFractionInner",
                              TestProblemData.H2OI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialO2IFractionInner",
                              TestProblemData.O2I_Fraction_Inner);
    }
  }

  return ret;
}

}  // namespace init
}  // namespace enzo
