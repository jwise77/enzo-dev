#define MAX_SOURCES 100000
// Photons
int NumberOfPhotonPackages;

// Contiguous 64B-aligned, pointer-free Structure of Arrays of photon packages
PhotonPackageSoA PhotonPackages;

// Packages that completed this timestep (when RadiativeTransferAdaptiveTimestep == FALSE)
PhotonPackageSoA FinishedPhotonPackages;

// Packages paused at merging radius (when RadiativeTransferSourceClustering == TRUE)
PhotonPackageSoA PausedPhotonPackages;

// Sources
grid **SubgridMarker;  // pointers to subgrids/siblings/parents for each cell
int HasRadiation;
int RTFieldsDirty;
int OldRTFieldsDirty;
int kdissH2IDirty;
int OldKdissH2IDirty;
int kdissH2IActiveNonZero;
std::uint64_t kdissH2ICacheGen;
int RTGridFlatID;
std::uint64_t RTRaySegmentsLastStep;

// For adaptive timestep control while restricting the change in HII
// to 50%, we record the maximum kph for which a ray passes through
// with a cumulative optical depth > 0.1.
Real MaximumkphIfront;
int IndexOfMaximumkph;
int OriginalProcessorNumber;
