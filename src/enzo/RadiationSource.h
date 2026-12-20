/***********************************************************************
/
/  RADIATION SOURCE STRUCTURE AND ROUTINES
/
/  written by: Tom Abel & Greg Bryan
/  date:       August, 2003
/  modified1:
/
/  PURPOSE: structure for a linked list of radiation sources
/
************************************************************************/
#ifndef __RADIATIONSOURCE_H
#define __RADIATIONSOURCE_H

struct SuperSourceEntry {
  SuperSourceEntry *ParentSource;
  SuperSourceEntry *ChildSource[MAX_LEAF];  // MAX_LEAF=2 :: binary tree
  FLOAT Position[MAX_DIMENSION];
  int LeafID;
  Real ClusteringRadius;
  // Used for computing the Lyman-Werner radiation with the tree.
  Real LWLuminosity;
};

struct RadiationSourceEntry {
  RadiationSourceEntry *NextSource;      // Next Link
  RadiationSourceEntry *PreviousSource;  // Previous Link
  SuperSourceEntry *SuperSource;         // Associated super source
  int GridID;                            // Associated grid ID
  int GridLevel;                         // Associated grid level
  int Type;                              // Type allows for beaming etc.
  Real Luminosity;                       // Bolometric photon number luminosity
                                         // in [#/s] * TimeUnits/LengthUnits^3
  Real LWLuminosity;                     // Lyman-Werner photon number luminosity
                                         // (only used in optically-thin case)
  Real CreationTime;                     // When Source is formed in code units
  Real LifeTime;                         // LifeTime of source in code units
  Real RampTime;                         // Time for the source to reach full luminosity
  int EnergyBins;
  Real *Energy;           // Energy bins
  Real *SED;              // fractional Spectral energy distribution
  FLOAT *Position;        // Position of source
  Real *Orientation;      // Direction for one cone of beamed rad.
  bool AddedEmissivity;   // flag to show that we've added
                          // emissivity for FS solver.
  bool IsActiveParticle;  //Is the source an ActiveParticle?
};

struct SuperSourceData {
  RadiationSourceEntry *Source;
  FLOAT Position[MAX_DIMENSION];
  Real Luminosity;
  Real LWLuminosity;
};

#endif
