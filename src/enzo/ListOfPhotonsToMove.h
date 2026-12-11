/******************************
/
/ List of Photons to be moved
/
*****************************/ 

struct ListOfPhotonsToMove {
  PhotonPackageEntry  *PhotonPackage;
  ListOfPhotonsToMove *NextPackageToMove;
  grid *FromGrid;
  grid *ToGrid;  
  Eint ToLevel;
  Eint ToProcessor;
  Eint ToGridNum;
  char PausedPhoton;
};
