#define MAX_SOURCES 100000
// Photons
Eint NumberOfPhotonPackages;
//int    NumberOfRenderingPackages;

//  start pointer for linked list of packages
PhotonPackageEntry *PhotonPackages;

// linked list of packages with its work already finished
PhotonPackageEntry *FinishedPhotonPackages;

// linked list of packages that are "paused", waiting to be merged
PhotonPackageEntry *PausedPhotonPackages;

// linked list of packages used for projections or volume renderings
//PhotonPackageEntry *RenderingPhotonPackages;

// Sources
//int    NumberOfRadiationSources;
grid **SubgridMarker;  // pointers to first array elements of subgrids for each cell
Eint HasRadiation;
Eint RTFieldsDirty;
Eint kdissH2IDirty;
Eint kdissH2IActiveNonZero;
Eint RTGridFlatID;

// For adaptive timestep control while restricting the change in HII
// to 50%, we need to record the minimum kph for which a ray passes
// through with a cumulative optical depth >0.1.
Real MaximumkphIfront;
Eint IndexOfMaximumkph;
Eint OriginalProcessorNumber;
