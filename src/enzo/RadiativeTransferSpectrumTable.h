/***********************************************************************
/
/  SPECTRUM TABLE FOR RADIATIVE TRANSFER
/
***********************************************************************/

#ifndef RADIATIVE_TRANSFER_SPECTRUM_TABLE_H_
#define RADIATIVE_TRANSFER_SPECTRUM_TABLE_H_

struct RadiativeTransferSpectrumTableType {
  int NumberOfColumnDensityBins;

  Real *columndensity_table;
  Real *fractionphotons_table[3];
  Real *meanenergy_table;
};

inline RadiativeTransferSpectrumTableType RadiativeTransferSpectrumTable{};

#endif  // RADIATIVE_TRANSFER_SPECTRUM_TABLE_H_
