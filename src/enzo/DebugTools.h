void WriteSingleCube(Real *array, Eint Dims[], char *string, Eint dNum, Eint gNum, char *label);

Eint TracerParticlesAddToRestart_DoIt(char *filename, HierarchyEntry *TopGrid,
                                      TopGridData *MetaData);

#ifdef DEFINE_STORAGE
#define EXTERN
#else /* DEFINE_STORAGE */
#define EXTERN extern
#endif
