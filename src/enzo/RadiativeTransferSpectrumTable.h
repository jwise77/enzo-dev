/***********************************************************************
/
/  SPECTRUM TABLE FOR RADIATIVE TRANSFER
/
***********************************************************************/

struct RadiativeTransferSpectrumTableType
{

  int NumberOfColumnDensityBins;

  Real *columndensity_table;
  Real *fractionphotons_table[3];
  Real *meanenergy_table;

};
