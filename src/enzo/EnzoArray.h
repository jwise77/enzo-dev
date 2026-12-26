#ifndef ARRAY_H_
#define ARRAY_H_

template <typename T>
class EnzoArray {
 public:
  // Construct a grid/particle array descriptor of dimensionality rank with dimensions dims,
  // active bounds [start, end], and optional code-unit cell widths cell_size (zeros if NULL).
  // Pointers Array and Vector[] start NULL; derived=TRUE transfers delete[] ownership to
  // ~EnzoArray(), whereas derived=FALSE (default) acts as a non-owning host view.
  EnzoArray(int rank, int *dims, int *start, int *end, FLOAT *cell_size = NULL,
            int derived = FALSE) {
    this->DerivedType = derived;
    int i;
    this->Rank = rank;

    for (i = 0; i < MAX_DIMENSION; i++) {
      this->Dimension[i] = 0;
      this->StartIndex[i] = 0;
      this->EndIndex[i] = 0;
      this->CellWidth[i] = 0.0;
    }

    for (i = 0; i < rank; i++) {
      this->Dimension[i] = dims[i];
      this->StartIndex[i] = start[i];
      this->EndIndex[i] = end[i];
      if (cell_size)
        this->CellWidth[i] = cell_size[i];
    }

    Array = NULL;

    for (i = 0; i < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; i++) {
      Vector[i] = NULL;
    }
  };

  // No real destructor, because it doesn't allocate data.
  ~EnzoArray() {
    // If this is derived data, we delete the fields.
    // ONLY if this is derived data.
    if (this->DerivedType) {
      if (this->Array) {
        delete[] this->Array;
      }

      for (int i = 0; i < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; i++) {
        if (this->Vector) {
          delete[] this->Vector[i];
        }
      }
    }
  };

  int Rank;                       // number of dimensions
  int Dimension[MAX_DIMENSION];   // total dimensions of all grids
  int StartIndex[MAX_DIMENSION];  // starting index of the active region
                                  //   (zero based)
  int EndIndex[MAX_DIMENSION];    // stoping index of the active region
                                  //   (zero based)
  FLOAT CellWidth[MAX_DIMENSION];

  T *Array;

  // used for velocities and positions
  T *Vector[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

 private:
  // Super scary variable. If this is true, the destructor will delete
  // the Array and Vector fields.
  int DerivedType;
};

#ifndef EnzoArrayFLOAT
#define EnzoArrayFLOAT EnzoArray<FLOAT>
#define EnzoArrayFloat EnzoArray<Real>
#define EnzoArrayInt EnzoArray<int>
#define EnzoArrayPINT EnzoArray<PINT>
#define EnzoArrayBool EnzoArray<bool>
#endif

#endif
