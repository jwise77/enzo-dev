/*-*-C++-*-*/
/***********************************************************************
/
/  ACTIVE PARTICLE CLASS
/
/  written by: John Wise
/  date:       September, 2005
/  modified1:  John Wise
/  date:       March, 2009 (converted into a class)
/  modified2:  John Wise, Greg Bryan, Britton Smith, Cameron Hummels,
/              Matt Turk
/  date:       May, 2011 (converting from Star to ActiveParticle)
/
/  PURPOSE:
/
************************************************************************/
#ifndef __ACTIVE_PARTICLE_H
#define __ACTIVE_PARTICLE_H

#include <algorithm>
#include <iostream>
#include <map>
#include <string>
#include <string.h>
#include <typeinfo>
#include <vector>
#include "ErrorExceptions.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "ParticleAttributeHandler.h"
#include "h5utilities.h"
#include "ActiveParticleList.h"
#include "EnzoScratchPool.h"
struct ActiveParticleFormationData;
struct ActiveParticleFormationDataFlags;

class ActiveParticleType {
 public:
  void static ConstructData(grid *_grid, ActiveParticleFormationDataFlags &flags,
                            ActiveParticleFormationData &data, enzo::ScratchScope &scratch);
  void static DestroyData(grid *_grid, ActiveParticleFormationData &data);
  void static DrainMassFromCell(grid *_grid, ActiveParticleFormationData &data, int cell_index,
                                Real mass_density_drained);
  int static WriteDataset(int ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                          void *data);
  int static ReadDataset(int ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                         void *read_to);
  void static SetupBaseParticleAttributes(std::vector<ParticleAttributeHandler *> &handlers);
  void static EnableParticleMassRefinement(void);
  FLOAT static FinestLevelCellWidth(const TopGridData *MetaData);
  FLOAT static FinestLevelCellWidth(const int TopGridDims[]);

  /* Default no-op lifecycle hooks inherited by ActiveParticle subclasses. */
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags & /*flags*/) {}
  static int EvaluateFeedback(grid * /*thisgrid_orig*/, ActiveParticleFormationData & /*data*/) {
    return SUCCESS;
  }
  template <class active_particle_class>
  static int BeforeEvolveLevel(HierarchyEntry * /*Grids*/[], TopGridData * /*MetaData*/,
                               int /*NumberOfGrids*/, LevelHierarchyEntry * /*LevelArray*/[],
                               int /*ThisLevel*/, bool /*CallEvolvePhotons*/,
                               int /*TotalStarParticleCountPrevious*/[], int /*ActiveParticleID*/) {
    return SUCCESS;
  }
  template <class active_particle_class>
  static int AfterEvolveLevel(HierarchyEntry * /*Grids*/[], TopGridData * /*MetaData*/,
                              int /*NumberOfGrids*/, LevelHierarchyEntry * /*LevelArray*/[],
                              int /*ThisLevel*/, int /*TotalStarParticleCountPrevious*/[],
                              int /*ActiveParticleID*/) {
    return SUCCESS;
  }
  template <class active_particle_class>
  static int DepositMass(HierarchyEntry * /*Grids*/[], TopGridData * /*MetaData*/,
                         int /*NumberOfGrids*/, LevelHierarchyEntry * /*LevelArray*/[],
                         int /*ThisLevel*/, int /*ActiveParticleID*/) {
    return SUCCESS;
  }
  static int SetFlaggingField(LevelHierarchyEntry * /*LevelArray*/[], int /*level*/,
                              int /*TopGridDims*/[], int /*ActiveParticleID*/) {
    return SUCCESS;
  }
  static int ResetAcceleration(Real * /*ActiveParticleAcceleration*/) { return SUCCESS; }
  static int CreateParticle(grid * /*thisgrid_orig*/, ActiveParticleFormationData & /*supp_data*/,
                            int /*particle_index*/) {
    return SUCCESS;
  }

  void PopulateFromGridParticle(grid *_grid, ActiveParticleFormationData &data, int particle_index);

  void OutputPositionInformation(void);

  /* This should return the number of new star particles created, and should
   * create them. */

  ActiveParticleType(void);
  ActiveParticleType(grid *_grid, ActiveParticleFormationData &data);
  ActiveParticleType(ActiveParticleType *part);
  virtual ~ActiveParticleType(void);

  void operator=(ActiveParticleType *a);

  template <class active_particle_class>
  active_particle_class *copy(void);

  PINT ReturnID(void) { return Identifier; };
  double ReturnMass(void) { return Mass; };
  Real ReturnBirthTime(void) { return BirthTime; };
  Real ReturnDynamicalTime(void) { return DynamicalTime; };
  Real ReturnMetallicity(void) { return Metallicity; };
  int ReturnType(void) { return type; };
  int ReturnLevel(void) { return level; };
  int ReturnGridID(void) { return GridID; };
  grid *ReturnCurrentGrid(void) { return CurrentGrid; };

  void ReduceLevel(void) { level--; };
  void ReduceLevel(int x) { level -= x; };
  void IncreaseLevel(void) { level++; };
  void IncreaseLevel(int x) { level += x; };
  void SetLevel(int i) { level = i; };
  void SetGridID(int i) { GridID = i; };
  void AssignCurrentGrid(grid *a) { this->CurrentGrid = a; };
  void AddMass(double dM) { Mass += dM; };
  void AdjustMassByFactor(double factor) { Mass *= factor; };
  void AdjustVelocity(Real VelocityIncrement[]);
  void SetVelocity(Real NewVelocity[]);
  void SetPosition(FLOAT NewPosition[]);
  void SetPositionPeriod(FLOAT period[]);

  FLOAT *ReturnPosition(void) { return pos; };
  Real *ReturnVelocity(void) { return vel; };
  Real ReturnMomentum(int dim) { return Mass * vel[dim]; };
  void ConvertMassToSolar(void);
  void Merge(ActiveParticleType *a);
  Real Separation(ActiveParticleType *a);
  Real Separation2(ActiveParticleType *a);
  Real RelativeVelocity2(ActiveParticleType *a);
  void UpdatePositionVelocity(void);
  void MirrorToParticle(void);
  void CopyFromParticle(grid *_grid, int _id, int _level);
  int DisableParticle(LevelHierarchyEntry *LevelArray[], int NewProcessorNumber);
  int SphereContained(LevelHierarchyEntry *LevelArray[], int level, Real Radius);
  void PrintInfo(void);
  bool ShouldDelete(void);
  //void  ActivateNewStar(FLOAT Time, float Timestep);
  //void  DeleteCopyInGrid(void);
  //int   DeleteCopyInGridGlobal(LevelHierarchyEntry *LevelArray[]);

  /* Virtual and pure virtual functions in this base class */

  virtual bool IsARadiationSource(FLOAT Time) { return false; };
  virtual Real GetMinFormationDensityThreshold(Real DensityUnits) const { return Real(-1.0); };
  virtual bool Mergable(ActiveParticleType *a);
  virtual ActiveParticleType *clone(void) = 0;
  virtual int GetEnabledParticleID(int id = -1) { ENZO_FAIL("Not implemented."); };

#ifdef TRANSFER
  RadiationSourceEntry *RadiationSourceInitialize(void);
#endif

 protected:
  grid *CurrentGrid;
  FLOAT pos[MAX_DIMENSION];
  Real vel[MAX_DIMENSION];
  double Mass;
  Real BirthTime;
  Real DynamicalTime;
  Real Metallicity;
  PINT Identifier;
  int level;
  int GridID;
  int type;
  int WillDelete;

 private: /* Cannot be accessed by subclasses! */
  friend class grid;
  friend class ActiveParticleList<ActiveParticleType>;
  friend class ActiveParticleType_info;
};

/* Comparer functions for sorting particle buffers with std::sort */

struct cmp_ap_grid {
  bool operator()(ActiveParticleType *const &a, ActiveParticleType *const &b) const {
    if (a->ReturnGridID() < b->ReturnGridID())
      return true;
    else
      return false;
  }
};

struct cmp_ap_type {
  bool operator()(ActiveParticleType *const &a, ActiveParticleType *const &b) const {
    if (a->ReturnType() < b->ReturnType())
      return true;
    else
      return false;
  }
};

struct cmp_ap_number {
  bool operator()(ActiveParticleType *const &a, ActiveParticleType *const &b) const {
    if (a->ReturnID() < b->ReturnID())
      return true;
    else
      return false;
  }
};

template <class ap_class>
ActiveParticleList<ap_class>::ActiveParticleList(const int inputParticleCount) {
  this->internalBuffer.reserve(inputParticleCount);
}

template <class ap_class>
ActiveParticleList<ap_class>::ActiveParticleList(const ActiveParticleList<ap_class> &OtherList) {
  this->internalBuffer = OtherList.internalBuffer;
}

template <class ap_class>
ActiveParticleList<ap_class>::~ActiveParticleList(void) {
  for (typename std::vector<ap_class *>::iterator it = this->internalBuffer.begin();
       it != this->internalBuffer.end(); ++it) {
    delete *it;
  }
}

template <class ap_class>
ap_class *&ActiveParticleList<ap_class>::operator[](const int nIndex) {
  return this->internalBuffer.at(nIndex);
}

template <class ap_class>
void ActiveParticleList<ap_class>::copy_and_insert(ap_class &input_particle) {
  this->internalBuffer.push_back(static_cast<ap_class *>(input_particle.clone()));
}

template <class ap_class>
void ActiveParticleList<ap_class>::insert(ap_class &input_particle) {
  this->internalBuffer.push_back(static_cast<ap_class *>(&input_particle));
}

template <class ap_class>
void ActiveParticleList<ap_class>::clear(void) {
  if (this->size() > 0) {
    for (typename std::vector<ap_class *>::iterator it = this->internalBuffer.begin();
         it != this->internalBuffer.end(); ++it) {
      delete *it;
    }

    this->internalBuffer.clear();
  }
}

template <class ap_class>
void ActiveParticleList<ap_class>::erase(int index) {
  delete this->internalBuffer[index];
  this->internalBuffer.erase(this->internalBuffer.begin() + index);
}

template <class ap_class>
void ActiveParticleList<ap_class>::reserve(int size) {
  this->internalBuffer.reserve(size);
}

template <class ap_class>
void ActiveParticleList<ap_class>::move_to_end(int index) {
  typename std::vector<ap_class *>::iterator it = this->internalBuffer.begin() + index;
  std::rotate(it, it + 1, this->internalBuffer.end());
}

template <class ap_class>
void ActiveParticleList<ap_class>::mark_for_deletion(int index) {
  (*this)[index]->WillDelete = 1;
}

template <class ap_class>
bool should_delete(ap_class *item) {
  bool will_delete = item->ShouldDelete();
  if (will_delete) {
    delete item;
  }
  return will_delete;
}

template <class ap_class>
void ActiveParticleList<ap_class>::delete_marked_particles(void) {
  this->internalBuffer.erase(std::remove_if(this->internalBuffer.begin(),
                                            this->internalBuffer.end(), should_delete<ap_class>),
                             this->internalBuffer.end());
}

template <class ap_class>
int ActiveParticleList<ap_class>::size(void) {
  return this->internalBuffer.size();
}

template <class ap_class>
ActiveParticleList<ap_class> &ActiveParticleList<ap_class>::operator=(
    const ActiveParticleList<ap_class> &OtherList) {
  for (typename std::vector<ap_class *>::const_iterator it = OtherList.internalBuffer.begin();
       it != OtherList.internalBuffer.end(); ++it) {
    this->internalBuffer.push_back((*it)->clone());
  }

  return *this;
}

template <class ap_class>
void ActiveParticleList<ap_class>::sort_grid(int first, int last) {
  struct cmp_ap_grid comparator = cmp_ap_grid();
  if (this->size() > 0) {
    std::sort(this->internalBuffer.begin() + first, this->internalBuffer.begin() + last,
              comparator);
  }
}

template <class ap_class>
void ActiveParticleList<ap_class>::sort_number(int first, int last) {
  struct cmp_ap_number comparator = cmp_ap_number();
  if (this->size() > 0) {
    std::sort(this->internalBuffer.begin() + first, this->internalBuffer.begin() + last,
              comparator);
  }
}

struct ActiveParticleFormationData {
  int NumberOfNewParticles;
  int MaxNumberOfNewParticles;
  ActiveParticleList<ActiveParticleType> NewParticles;
  /* This is where all the pointers that normally get passed into
   * formation routines gets placed. Things like fractional h2, dark
   * matter density, etc etc. Anything that's derived.  It's okay to
   * add to this.  */
  Real *DarkMatterDensity;
  Real *H2Fraction;
  Real *CoolingTime;
  Real *CoolingRate;
  Real *Temperature;
  Real *TotalMetals;
  Real DensityUnits;
  Real LengthUnits;
  Real TemperatureUnits;
  Real TimeUnits;
  Real VelocityUnits;
  double MassUnits;
  int DensNum;
  int Vel1Num;
  int Vel2Num;
  int Vel3Num;
  int TENum;
  int GENum;
  int MetalNum;
  int MetalIaNum;
  int ColourNum;
  int GravPotentialNum;
  int level;
  FLOAT CellSize;
  int GridID;
  bool MagneticEnergyStripped;
};

const struct ActiveParticleFormationData data_default = {
    0,                                         // NumberOfNewParticles
    0,                                         // MaxNumberOfNewParticles
    ActiveParticleList<ActiveParticleType>(),  // NewParticles
    NULL,                                      // DarkMatterDensity
    NULL,                                      // H2Fraction
    NULL,                                      // CoolingTime
    NULL,                                      // CoolingRate
    NULL,                                      // Temperature
    NULL,                                      // TotalMetals
    0.0,                                       // DensityUnits
    0.0,                                       // LengthUnits
    0.0,                                       // TemperatureUnits
    0.0,                                       // TimeUnits
    0.0,                                       // VelocityUnits
    0.0,                                       //  MassUnits
    -1,                                        // DensNum
    -1,                                        // Vel1Num
    -1,                                        // Vel2Num
    -1,                                        // Vel3Num
    -1,                                        // TENum
    -1,                                        // GENum
    -1,                                        // MetalNum
    -1,                                        // MetalIaNum
    -1,                                        // ColourNum
    -1,                                        // GravPotentialNum
    -1,                                        // level
    0.0,                                       // CellSize
    -1,                                        // GridID
    false                                      // MagneticEnergyStripped
};

struct ActiveParticleFormationDataFlags {
  /* For every entry in the ActiveParticleFormationData struct, we
   * have a bool here. */
  bool DarkMatterDensity;
  bool H2Fraction;
  bool CoolingTime;
  bool CoolingRate;
  bool Temperature;
  bool MetalField;
};

const struct ActiveParticleFormationDataFlags flags_default = {
    false,  // DarkMatterDensity
    false,  // H2Fraction
    false,  // CoolingTime
    false,  // CoolingRate
    false,  // Temperature
    false   // MetalField
};

namespace ActiveParticleHelpers {

template <class APClass>
int CalculateElementSize() {
  static int particle_size = 0;
  if (particle_size > 0)
    return particle_size;
  AttributeVector &handlers = APClass::AttributeHandlers;
  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    particle_size += (**it).element_size;
  }
  return particle_size;
}

template <class APClass>
int CalculateListBufferSize(ActiveParticleList<ActiveParticleType> &InList, int InCount) {
  int total_size = 0;
  AttributeVector &handlers = APClass::AttributeHandlers;
  for (int i = 0; i < InCount; i++) {
    for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
      total_size += (*it)->GetInstanceSize(InList[i]);
    }
  }
  return total_size;
}

template <class APClass>
void Allocate(int Count, char **buffer) {
  /* This routine is called for each particle type. */
  /* So we need to re-calculate the element and header size for each. */

  int particle_size = CalculateElementSize<APClass>();
  int header_size = sizeof(int);

  *buffer = new char[particle_size * Count + header_size];
}

template <class APClass>
void PrintActiveParticle(APClass *ap, const std::string prefix = "") {
  AttributeVector &handlers = APClass::AttributeHandlers;
  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    (*it)->PrintAttribute(ap);
    std::cout << " ";
  }

  std::cout << std::endl;
}

template <class APClass>
std::vector<hid_t> GetParticleAttributesHDF5DataType() {
  std::vector<hid_t> attribute_datatype;

  AttributeVector &handlers = APClass::AttributeHandlers;
  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    attribute_datatype.push_back((*it)->hdf5type);
  }

  return attribute_datatype;
}

template <class APClass>
std::vector<void *> GetParticleAttributes(ActiveParticleList<ActiveParticleType> &InList,
                                          int ParticleTypeID, int TotalParticles, int Count,
                                          const std::string &particle_name) {
  // This function allocates and returns the new buffer for particle attributes,
  // and it is the caller's responsibility to free the buffer when it doesn't need it at all.
  // It also ignores multi-dimensional arrays.
  // Currently, this function is solely used in libyt.

  std::vector<void *> attribute_values;

  AttributeVector &handlers = APClass::AttributeHandlers;
  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    // Ignore multi-dimensional array (attribute that contains multiple values) for now
    // If it is ArrayHandler class and attribute name != "particle_*", then element_size = sizeof(Type) * N.
    // This is when a particle attribute contains multiple values and is stored in an array.
    // (See how element_size is set in ParticleAttributeHandler.h)
    if ((*it)->IsVectorAttribute() || (*it)->element_size / H5Tget_size((*it)->hdf5type) > 1) {
      attribute_values.push_back(nullptr);
    }
    // allocates memory and get a copy of the attribute's value
    else {
      int size = Count * (*it)->element_size;
      char *buffer = new char[size];
      char *_buffer = buffer;  // This is because GetAttribute _shifts_ the pointer after returning

      for (int i = 0; i < TotalParticles; i++) {
        if (InList[i]->GetEnabledParticleID() != ParticleTypeID) {
          continue;
        }
        (*it)->GetAttribute(&buffer, InList[i]);
      }

      attribute_values.push_back((void *)_buffer);
    }
  }

  return attribute_values;
}

template <class APClass>
std::vector<std::string> GetParticleAttributeNames() {
  std::vector<std::string> attributes;

  AttributeVector &handlers = APClass::AttributeHandlers;
  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    attributes.push_back((*it)->name);
  }

  return attributes;
}

template <class APClass>
void WriteParticles(ActiveParticleList<ActiveParticleType> &InList, int ParticleTypeID,
                    int TotalParticles, const std::string name, hid_t grid_node) {
  int i, size = 0, Count = 0;
  char *buffer, *_buffer;
  AttributeVector &handlers = APClass::AttributeHandlers;
  const char *_ap_name = name.c_str();
  hid_t node = H5Gcreate(grid_node, _ap_name, 0);

  /* Now we count up our particles */
  for (i = 0; i < TotalParticles; i++) {
    if (InList[i]->GetEnabledParticleID() == ParticleTypeID)
      Count++;
  }

  writeScalarAttribute(node, enzo::hdf5_mem_type<int>(), "Count", &Count);

  if (Count == 0) {
    H5Gclose(node);
    return;
  }

  int ndims = 1;
  hsize_t dims[2] = {1, 1};
  //const int NormCount = Count;

  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    const char *_name = (*it)->name.c_str();
    if ((*it)->IsVectorAttribute()) {
      int max_len = 1;
      for (i = 0; i < TotalParticles; i++) {
        if (InList[i]->GetEnabledParticleID() != ParticleTypeID)
          continue;
        max_len = enzo::max(max_len, (*it)->GetVectorLength(InList[i]));
      }
      ndims = 2;
      dims[0] = static_cast<hsize_t>(Count);
      dims[1] = static_cast<hsize_t>(max_len);
      size = Count * max_len * (*it)->element_size;
      _buffer = buffer = new char[size];
      for (i = 0; i < TotalParticles; i++) {
        if (InList[i]->GetEnabledParticleID() != ParticleTypeID)
          continue;
        (*it)->PackPaddedVector(&_buffer, InList[i], max_len, -222222.0);
      }
      APClass::WriteDataset(ndims, dims, _name, node, (*it)->hdf5type, buffer);
      delete[] buffer;
      continue;
    }
    if (strcmp(_name, "Accreted_angmom") == 0 && strcmp(_ap_name, "SmartStar") == 0) {
      ndims = 2;
      dims[1] = MAX_DIMENSION;
    } else {
      dims[1] = 1;
      ndims = 1;
    }
    dims[0] = Count;
    size = Count * (*it)->element_size;
    _buffer = buffer = new char[size];
    for (i = 0; i < TotalParticles; i++) {
      if (InList[i]->GetEnabledParticleID() != ParticleTypeID)
        continue;
      (*it)->GetAttribute(&_buffer, InList[i]);
    }
    /* Now write it to disk */
    APClass::WriteDataset(ndims, dims, _name, node, (*it)->hdf5type, buffer);
    delete[] buffer;
  }

  H5Gclose(node);
}

template <class APClass>
int ReadParticles(ActiveParticleList<ActiveParticleType> &OutList, int &offset,
                  const std::string name, hid_t grid_node) {
  int i, size = 0;
  AttributeVector &handlers = APClass::AttributeHandlers;
  const char *_ap_name = name.c_str();
  hid_t node = H5Gopen(grid_node, _ap_name);
  if (node < 0) {
    enzo::print("{}: group {} does not exist - continuing.\n", __FUNCTION__, _ap_name);
    return offset;
  }
  /* We now have a reference to the top level node. */
  int Count;
  readAttribute(node, enzo::hdf5_mem_type<int>(), "Count", &Count, false);
  if (Count == 0) {
    H5Gclose(node);
    return offset;
  }
  char *buffer, *_buffer;
  int ndims = 1;
  hsize_t dims[1] = {static_cast<hsize_t>(Count)};
  for (i = 0; i < Count; i++) {
    OutList.insert(*(new APClass()));
  }

  for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
    const char *_name = (*it)->name.c_str();
    if ((*it)->IsVectorAttribute()) {
      hid_t dset_id = H5Dopen(node, _name);
      if (dset_id < 0) {
        ENZO_VFAIL("Error opening vector dataset {}", _name);
      }
      hid_t space_id = H5Dget_space(dset_id);
      int dset_ndims = H5Sget_simple_extent_ndims(space_id);
      if (dset_ndims < 1 || dset_ndims > 2) {
        H5Sclose(space_id);
        H5Dclose(dset_id);
        ENZO_VFAIL("Invalid HDF5 rank {} for vector dataset {} (expected 1 or 2)", dset_ndims,
                   _name);
      }
      hsize_t dset_dims[2] = {static_cast<hsize_t>(Count), 1};
      H5Sget_simple_extent_dims(space_id, dset_dims, NULL);
      H5Sclose(space_id);
      H5Dclose(dset_id);
      if (dset_dims[0] != static_cast<hsize_t>(Count)) {
        ENZO_VFAIL("HDF5 vector dataset {} row count {} does not match particle Count {}", _name,
                   static_cast<std::uint64_t>(dset_dims[0]), Count);
      }
      const int stored_len = (dset_ndims == 2) ? static_cast<int>(dset_dims[1]) : 1;
      size = Count * stored_len * (*it)->element_size;
      _buffer = buffer = new char[size]();
      APClass::ReadDataset(dset_ndims, dset_dims, _name, node, (*it)->hdf5type, buffer);
      for (i = 0; i < Count; i++) {
        (*it)->UnpackPaddedVector(&_buffer, OutList[i + offset], stored_len, -222222.0);
      }
      delete[] buffer;
      continue;
    }
    size = Count * (*it)->element_size;
    _buffer = buffer = new char[size]();
    if (strcmp(_name, "WillDelete") == 0) {
      buffer[0] = (char)(0);
    } else {
      APClass::ReadDataset(ndims, dims, _name, node, (*it)->hdf5type, buffer);
    }

    for (i = 0; i < Count; i++) {
      (*it)->SetAttribute(&_buffer, OutList[i + offset]);
    }
    delete[] buffer;
  }

  H5Gclose(node);
  offset += Count;
  return Count;
}

template <class APClass>
int FillBuffer(ActiveParticleList<ActiveParticleType> &InList, int InCount, char *buffer_) {
  int i;
  int size = 0;

  if (buffer_ == NULL) {
    ENZO_FAIL("Buffer not allocated!");
  }
  /* We increment the pointer as we fill */
  char **buffer = &buffer_;

  AttributeVector &handlers = APClass::AttributeHandlers;

  for (i = 0; i < InCount; i++) {
    APClass *In = dynamic_cast<APClass *>(InList[i]);

    for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
      size += (*it)->GetAttribute(buffer, In);
    }

    /* We'll put debugging output here */

    /*
          std::cout << "APF[" << MyProcessorNumber << "] " << i << " " << size << " ";
          PrintActiveParticle<APClass>(In);
        */
  }
  return size;
}

template <class APClass>
void Unpack(char *buffer_, int offset, ActiveParticleList<ActiveParticleType> &OutList,
            int OutCount) {
  AttributeVector &handlers = APClass::AttributeHandlers;
  APClass *Out;
  int i;
  char *buffer = buffer_;

  for (i = 0; i < OutCount; i++) {
    Out = new APClass();
    for (AttributeVector::iterator it = handlers.begin(); it != handlers.end(); ++it) {
      (*it)->SetAttribute(&buffer, Out);
    }
    OutList.copy_and_insert(*Out);
    delete Out;
  }
}

#ifdef TRANSFER
void InsertGlobalRadiationSource(RadiationSourceEntry *source);
#endif

}  // namespace ActiveParticleHelpers

int FofList(int, FLOAT *, FLOAT, int *, int **, int ***);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int AssignActiveParticlesToGrids(ActiveParticleList<ActiveParticleType> &ParticleList,
                                 int nParticles, LevelHierarchyEntry *LevelArray[]);

//! maps the name of a plug-in to a pointer of the factory pattern
class ActiveParticleType_info;
typedef std::map<std::string, ActiveParticleType_info *> ActiveParticleMap;

ActiveParticleMap &get_active_particle_types();

void EnableActiveParticleType(char *active_particle_type_name);

void ActiveParticleFindAll(LevelHierarchyEntry *LevelArray[], int *GlobalNumberOfActiveParticles,
                           int ActiveParticleIDToFind,
                           ActiveParticleList<ActiveParticleType> &GlobalList);

namespace ActiveParticleHelpers {

template <class APClass, typename MergeFn>
void MergeParticlesFOF(int *nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
                       FLOAT LinkingLength, int *ngroups, LevelHierarchyEntry *LevelArray[],
                       int ThisLevel, ActiveParticleList<APClass> &MergedParticles,
                       MergeFn merge_fn) {
  int *groupsize = NULL;
  int **grouplist = NULL;
  HierarchyEntry **LevelGrids = NULL;
  const int NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &LevelGrids);

  enzo::ScratchScope scratch;
  int *GroupNumberAssignment = scratch.alloc<int>(static_cast<std::size_t>(*nParticles));
  FLOAT *ParticleCoordinates = scratch.alloc<FLOAT>(static_cast<std::size_t>(3 * (*nParticles)));

  for (int i = 0; i < (*nParticles); i++) {
    FLOAT *tempPos = ParticleList[i]->ReturnPosition();
    for (int dim = 0; dim < 3; dim++) {
      ParticleCoordinates[3 * i + dim] = tempPos[dim];
    }
  }

  *ngroups = FofList((*nParticles), ParticleCoordinates, LinkingLength, GroupNumberAssignment,
                     &groupsize, &grouplist);

  MergedParticles.reserve(*ngroups);
  for (int i = 0; i < *ngroups; i++) {
    MergedParticles.copy_and_insert(*(static_cast<APClass *>(ParticleList[grouplist[i][0]])));
    if (groupsize[i] != 1) {
      for (int j = 1; j < groupsize[i]; j++) {
        merge_fn(MergedParticles[i], static_cast<APClass *>(ParticleList[grouplist[i][j]]));
        if (ParticleList[grouplist[i][j]]->DisableParticle(
                LevelArray, MergedParticles[i]->ReturnCurrentGrid()->ReturnProcessorNumber()) ==
            FAIL) {
          ENZO_FAIL("MergeParticlesFOF: DisableParticle failed!\n");
        }
      }
    }
  }

  ParticleList.clear();
  free(groupsize);
  for (int i = 0; i < *ngroups; i++) {
    free(grouplist[i]);
  }
  free(grouplist);

  int NewGrid = -1;
  for (int i = 0; i < *ngroups; i++) {
    if (!MergedParticles[i]->ReturnCurrentGrid()->PointInGrid(
            MergedParticles[i]->ReturnPosition())) {
      NewGrid = -1;
      for (int j = 0; j < NumberOfGrids; j++) {
        if (LevelGrids[j]->GridData->PointInGrid(MergedParticles[i]->ReturnPosition())) {
          NewGrid = j;
          break;
        }
      }
      if (NewGrid == -1) {
        ENZO_FAIL("Cannot assign particle to grid after merging!\n");
      }
      grid *OldGrid = MergedParticles[i]->ReturnCurrentGrid();
      const int OldProc = OldGrid->ReturnProcessorNumber();
      grid *NewGridPtr = LevelGrids[NewGrid]->GridData;
      const int NewProc = NewGridPtr->ReturnProcessorNumber();
      APClass *temp = static_cast<APClass *>(MergedParticles[i]->clone());
      MergedParticles[i]->DisableParticle(LevelArray, NewProc);
      if (NewGridPtr->AddActiveParticle(static_cast<ActiveParticleType *>(temp)) == FAIL) {
        delete temp;
        ENZO_FAIL("Active particle grid assignment failed!\n");
      }
      MergedParticles[i]->AssignCurrentGrid(NewGridPtr);
      MergedParticles[i]->SetGridID(NewGridPtr->GetGridID());
      delete temp;
      if (MyProcessorNumber == NewProc) {
        NewGridPtr->ReallocateActiveParticleAcceleration();
      } else if (MyProcessorNumber == OldProc) {
        OldGrid->ReallocateActiveParticleAcceleration();
      }
    }
  }

  delete[] LevelGrids;
  *nParticles = *ngroups;
}

template <class APClass, typename MergeFn>
int DoubleMergeAndAssignToGrids(int &nParticles, int &NumberOfMergedParticles,
                                ActiveParticleList<ActiveParticleType> &ParticleList,
                                FLOAT LinkingLength, LevelHierarchyEntry *LevelArray[],
                                int ThisLevel, int ParticleTypeID, MergeFn merge_fn) {
  ActiveParticleList<APClass> MergedParticles;
  MergeParticlesFOF<APClass>(&nParticles, ParticleList, LinkingLength, &NumberOfMergedParticles,
                             LevelArray, ThisLevel, MergedParticles, merge_fn);
  ParticleList.clear();

  for (int i = 0; i < NumberOfMergedParticles; i++) {
    ParticleList.copy_and_insert(*(static_cast<ActiveParticleType *>(MergedParticles[i])));
  }
  MergedParticles.clear();

  MergeParticlesFOF<APClass>(&nParticles, ParticleList, LinkingLength, &NumberOfMergedParticles,
                             LevelArray, ThisLevel, MergedParticles, merge_fn);
  ParticleList.clear();

  if (debug) {
    enzo::print("Number of particles after merging: {}\n", NumberOfMergedParticles);
  }

  ParticleList.reserve(NumberOfMergedParticles);
  for (int i = 0; i < NumberOfMergedParticles; i++) {
    ParticleList.copy_and_insert(*(static_cast<ActiveParticleType *>(MergedParticles[i])));
  }

  if (AssignActiveParticlesToGrids(ParticleList, NumberOfMergedParticles, LevelArray) == FAIL) {
    return FAIL;
  }

  ParticleList.clear();
  MergedParticles.clear();
  ActiveParticleFindAll(LevelArray, &nParticles, ParticleTypeID, ParticleList);
  return SUCCESS;
}

}  // namespace ActiveParticleHelpers

class ActiveParticleType_info {
 public:
  /* We will add more functions to this as necessary */
  ActiveParticleType_info(
      std::string this_name,
      /* These functions hang off the ActiveParticle subclass */
      int (*evaluate_formation)(grid *thisgrid_orig, ActiveParticleFormationData &data),
      void (*describe_data)(ActiveParticleFormationDataFlags &flags), int (*initialize)(),
      int (*feedback)(grid *thisgrid_orig, ActiveParticleFormationData &data),
      int (*before_evolvelevel)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                bool CallEvolvePhotons, int TotalStarParticleCountPrevious[],
                                int ActiveParticleID),
      int (*after_evolvelevel)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], int ThisLevel,
                               int TotalStarParticleCountPrevious[], int ActiveParticleID),
      int (*deposit_mass)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], int ThisLevel, int GalaxyParticleID),
      int (*flagfield)(LevelHierarchyEntry *LevelArray[], int level, int TopGridDims[],
                       int ActiveParticleID),
      void (*allocate_buffer)(int Count, char **buffer),
      int (*fill_buffer)(ActiveParticleList<ActiveParticleType> &InList_, int InCount,
                         char *buffer),
      void (*unpack_buffer)(char *buffer, int offset,
                            ActiveParticleList<ActiveParticleType> &Outlist, int OutCount),
      int (*element_size)(void),
      int (*list_buffer_size)(ActiveParticleList<ActiveParticleType> &InList, int InCount),
      std::vector<hid_t> (*get_particle_attributes_hdf5_datatype)(void),
      std::vector<void *> (*get_particle_attributes)(
          ActiveParticleList<ActiveParticleType> &particles, int type_id, int total_particles,
          int count, const std::string &particle_name),
      std::vector<std::string> (*get_particle_attribute_names)(void),
      void (*write_particles)(ActiveParticleList<ActiveParticleType> &particles, int type_id,
                              int total_particles, const std::string name, hid_t node),
      int (*read_particles)(ActiveParticleList<ActiveParticleType> &particles, int &offset,
                            const std::string name, hid_t node),
      int (*reset_acceleration)(Real *ActiveParticleAcceleration),
      int(create_particle)(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                           int particle_index),
      ActiveParticleType *particle) {
    this->InitializeParticleType = initialize;
    this->EvaluateFormation = evaluate_formation;
    this->EvaluateFeedback = feedback;
    this->BeforeEvolveLevel = before_evolvelevel;
    this->AfterEvolveLevel = after_evolvelevel;
    this->DepositMass = deposit_mass;
    this->SetFlaggingField = flagfield;
    this->DescribeSupplementalData = describe_data;
    this->FillBuffer = fill_buffer;
    this->AllocateBuffer = allocate_buffer;
    this->UnpackBuffer = unpack_buffer;
    this->ReturnElementSize = element_size;
    this->ReturnListBufferSize = list_buffer_size;
    this->GetParticleAttributesHDF5DataType = get_particle_attributes_hdf5_datatype;
    this->GetParticleAttributes = get_particle_attributes;
    this->GetParticleAttributeNames = get_particle_attribute_names;
    this->WriteParticles = write_particles;
    this->ReadParticles = read_particles;
    this->ResetAcceleration = reset_acceleration;
    this->CreateParticle = create_particle;
    this->particle_instance = particle;
    this->particle_name = this_name;
    get_active_particle_types()[this_name] = this;
  }

  static int count() { return get_active_particle_types().size(); }
  int GetEnabledParticleID() { return this->MyEnabledParticleID; }
  std::string GetEnabledParticleName() { return this->particle_name; }

  int Enable() {
    /* 0-indexed */
    this->MyEnabledParticleID = this->TotalEnabledParticleCount++;
    this->particle_instance->GetEnabledParticleID(this->MyEnabledParticleID);
    return this->MyEnabledParticleID;
  }

  int (*InitializeParticleType)(void);
  int (*EvaluateFormation)(grid *thisgrid_orig, ActiveParticleFormationData &data);
  int (*EvaluateFeedback)(grid *thisgrid_orig, ActiveParticleFormationData &data);
  int (*BeforeEvolveLevel)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int ThisLevel, bool CallEvolvePhotons,
                           int TotalStarParticleCountPrevious[], int ActiveParticleID);
  int (*AfterEvolveLevel)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], int ThisLevel,
                          int TotalStarParticleCountPrevious[], int ActiveParticleID);
  int (*DepositMass)(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                     LevelHierarchyEntry *LevelArray[], int ThisLevel, int ActiveParticleID);
  int (*ResetAcceleration)(Real *ActiveParticleAcceleration);
  int (*CreateParticle)(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                        int particle_index);
  int (*SetFlaggingField)(LevelHierarchyEntry *LevelArray[], int level, int TopGridDims[],
                          int ActiveParticleID);
  void (*DescribeSupplementalData)(ActiveParticleFormationDataFlags &flags);
  void (*AllocateBuffer)(int Count, char **buffer);
  void (*UnpackBuffer)(char *buffer, int offset, ActiveParticleList<ActiveParticleType> &Outlist,
                       int OutCount);
  int (*FillBuffer)(ActiveParticleList<ActiveParticleType> &InList, int InCount, char *buffer);
  int (*ReturnElementSize)(void);
  int (*ReturnListBufferSize)(ActiveParticleList<ActiveParticleType> &InList, int InCount);
  std::vector<hid_t> (*GetParticleAttributesHDF5DataType)(void);
  std::vector<void *> (*GetParticleAttributes)(ActiveParticleList<ActiveParticleType> &InList,
                                               int ParticleTypeID, int TotalParticles, int Count,
                                               const std::string &particle_name);
  std::vector<std::string> (*GetParticleAttributeNames)(void);
  void (*WriteParticles)(ActiveParticleList<ActiveParticleType> &InList, int ParticleTypeID,
                         int TotalParticles, const std::string name, hid_t node);
  int (*ReadParticles)(ActiveParticleList<ActiveParticleType> &OutList, int &offset,
                       const std::string name, hid_t node);
  ActiveParticleType *particle_instance;
  std::string particle_name;

  // At the moment the communication buffers don't contain a header.
  int ReturnHeaderSize(void) { return 0; }

 private:
  /* This is distinct from the global as a redundant error-checking
     pattern */
  static int TotalEnabledParticleCount;
  int MyEnabledParticleID; /* Defaults to 0 */
};

template <class APClass>
ActiveParticleType_info *register_ptype(std::string name) {
  APClass *pp = new APClass();

  ActiveParticleType_info *pinfo = new ActiveParticleType_info(
      name, (&APClass::EvaluateFormation), (&APClass::DescribeSupplementalData),
      (&APClass::InitializeParticleType), (&APClass::EvaluateFeedback),
      (&APClass::template BeforeEvolveLevel<APClass>),
      (&APClass::template AfterEvolveLevel<APClass>), (&APClass::template DepositMass<APClass>),
      (&APClass::SetFlaggingField), (&ActiveParticleHelpers::Allocate<APClass>),
      (&ActiveParticleHelpers::FillBuffer<APClass>), (&ActiveParticleHelpers::Unpack<APClass>),
      (&ActiveParticleHelpers::CalculateElementSize<APClass>),
      (&ActiveParticleHelpers::CalculateListBufferSize<APClass>),
      (&ActiveParticleHelpers::GetParticleAttributesHDF5DataType<APClass>),
      (&ActiveParticleHelpers::GetParticleAttributes<APClass>),
      (&ActiveParticleHelpers::GetParticleAttributeNames<APClass>),
      (&ActiveParticleHelpers::WriteParticles<APClass>),
      (&ActiveParticleHelpers::ReadParticles<APClass>), (&APClass::ResetAcceleration),
      (&APClass::CreateParticle), pp);
  return pinfo;
}

int ActiveParticleResetAccelerations(Real *ActiveParticleAcceleration, int NumberOfActiveParticles,
                                     ActiveParticleList<ActiveParticleType> &ActiveParticles);

void DrainActiveParticleMassFromCell(grid *_grid, ActiveParticleFormationData &data, int cell_index,
                                     Real mass_density_drained);

#define ENABLED_PARTICLE_ID_ACCESSOR             \
  int GetEnabledParticleID(int myid = -1) {      \
    static int ParticleID = -1;                  \
    if (myid >= 0) {                             \
      if (ParticleID != -1)                      \
        ENZO_FAIL("Setting Particle ID Twice!"); \
      ParticleID = myid;                         \
    }                                            \
    return ParticleID;                           \
  };

#endif
