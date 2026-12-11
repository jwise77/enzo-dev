#ifndef ANALYSIS_BASE_CLASS_H
#define ANALYSIS_BASE_CLASS_H

/***********************************************************************
/  
/ ANALYSIS SUPERCLASS
/
************************************************************************/

class AnalysisBaseClass{
  
 public:
  AnalysisBaseClass( TopGridData *metadata,
		HierarchyEntry *topgrid,
		Eint level = -1,
		FLOAT *Left = NULL,
		FLOAT *Right = NULL);

  ~AnalysisBaseClass();

  void PrintParameters();
  void PrintGridInfo( grid *Grid);
  void SetAnalysisRegion( FLOAT Left[MAX_DIMENSION],
			  FLOAT Right[MAX_DIMENSION] );
  Eint NumberOfGridsInVolume( );
  void InitializeFastFind();
  Eint IndexGrids();
  void IndexGridsByProcessor();
  void BuildMyGridArray();
  void CountGridsPerProcessor();
  HierarchyEntry *FindGrid(Real *point);
  HierarchyEntry *FastFindGrid(Real *point);

 protected:

  TopGridData *MetaData;
  HierarchyEntry *TopGrid;
  Eint MaximumAnalysisLevel;
  FLOAT AnalysisRegionLeftEdge[MAX_DIMENSION];
  FLOAT AnalysisRegionRightEdge[MAX_DIMENSION];
  FLOAT DomainDelta[MAX_DIMENSION];

  void PrintTrueFalse(FILE *buffer, bool testvalue,
		      const char *fmt="%s\n");

  void LoopNumberOfGrids( HierarchyEntry *Grid,
				     Eint current_level);
  void LoopIndexGrids( HierarchyEntry *Grid,
		       Eint current_level,
		       Eint *current_index );
  void LoopIndexGridsByProcessor(HierarchyEntry *Grid,
				 Eint current_level,
				 Eint *current_indexes);
  void LoopCountGridsPerProcessor(HierarchyEntry *Grid,
				  Eint current_level);
  void LoopBuildMyGridArray(HierarchyEntry *Grid,
			    Eint current_level,
			    Eint *current_index);

  void FlagGridCells(HierarchyEntry *Grid);

  Real CurrentRedshift;

  void HDF5CreateFile( char *name );
  hid_t HDF5OpenFile( char *name );
  void HDF5CloseFile( hid_t file_id );
  hid_t HDF5CreateGroup( hid_t file_id, char *name );
  hid_t HDF5OpenGroup( hid_t file_id, char *name );
  void HDF5CloseGroup( hid_t group_id );
  void HDF5MakeDataset( hid_t loc_id, 
			char *dset_name,
			Eint rank, hsize_t dims[], 
			Real *data,
			char *units = NULL);
  void HDF5MakeDataset( hid_t group_id, 
			char *dset_name,
			Eint rank, hsize_t dims[], 
			Eint *data,
			char *units = NULL);

  void HDF5ReadDataset( hid_t group_id,
			char *dset_name,
			Real *data );
 
  void HDF5WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String);

  HierarchyEntry *ContainingGrid( HierarchyEntry *Grid, Real *point);

  HierarchyEntry **FastFindGridArray;
  Eint *FastFindDeltaN;
  Real *FastFindCellWidth;

  HierarchyEntry **MyGridArray;

  Eint NumberOfGrids;
  std::int32_t *GridsPerProcessor;

 public:
  inline Real ReturnCurrentRedshift(void){ return CurrentRedshift;};
  inline Eint ReturnMaximumAnalysisLevel(void){ return MaximumAnalysisLevel;};
  inline void SetMaximumAnalysisLevel(Eint max_level)
  { MaximumAnalysisLevel = max_level;};
  inline std::int32_t ReturnGridsPerProcessor(Eint proc_id)
  { return GridsPerProcessor[proc_id];};

};

#endif
