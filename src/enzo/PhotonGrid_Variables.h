#define MAX_SOURCES 100000
// Photons
Eint NumberOfPhotonPackages;

// Contiguous 64B-aligned, pointer-free Structure of Arrays of photon packages
PhotonPackageSoA PhotonPackages;

// Packages that completed this timestep (when RadiativeTransferAdaptiveTimestep == FALSE)
PhotonPackageSoA FinishedPhotonPackages;

// Packages paused at merging radius (when RadiativeTransferSourceClustering == TRUE)
PhotonPackageSoA PausedPhotonPackages;

// Sources
grid **SubgridMarker;  // pointers to subgrids/siblings/parents for each cell
Eint HasRadiation;
Eint RTFieldsDirty;
Eint kdissH2IDirty;
Eint kdissH2IActiveNonZero;
Eint RTGridFlatID;

// For adaptive timestep control while restricting the change in HII
// to 50%, we record the maximum kph for which a ray passes through
// with a cumulative optical depth > 0.1.
Real MaximumkphIfront;
Eint IndexOfMaximumkph;
Eint OriginalProcessorNumber;
