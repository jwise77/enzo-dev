/*********************************************************************
 *
 *  file    : AMRH5writer.h
 *
 *  Project : Visualization of Adaptive Mesh Refinement Data
 *
 *  Company : Zuse Institute Berlin
 *            All rights reserved.
 *
 *  Author  : Ralf Kaehler                           
 *
 *  Date    : 26.01.2006
 *
 *********************************************************************/

#ifndef __AMRHDF5WRITER__
#define __AMRHDF5WRITER__

#include <hdf5.h>

#define _CHECK_CONSISTENCY_

class AMRHDF5Writer {
 public:
  AMRHDF5Writer();

  void AMRHDF5Create(/* filename of the file that will store the data */
                     const char *fileName,

                     /* relative refinement factor in x,y,z between two levels of refinement;
		   up to now only a factor of 2,2,2 is supported by all vis routines */
                     const Eint *relativeRefinementFactor,

                     /* data type of the grid function, as classified by HDF5; 
		   compare: http://hdf.ncsa.uiuc.edu/HDF5/doc/PredefDTypes.html */
                     hid_t dataType,

                     /* specifies the staggering of the data; currently only cell and 
		   vertex-centered data are supported */
                     staggering stag,

                     /* type of field; currently only scalar data is supported */
                     fieldtype field_type,

                     const Eint cycle, const double time, const double redshift, const Real root_dx,
                     const Eint overwrite, const Eint writeTimeFile, const Eint nFields,
                     const Eint ParticlesOn, const Eint nParticleAttr, char **FieldNames,

                     /* return true if an error occured */
                     bool &error);

  ~AMRHDF5Writer();
  void AMRHDF5Close();
  void AMRHDF5CloseSeparateParticles();

  void AMRHDF5CreateSeparateParticles(const char *fileName, const Eint ParticlesOn,
                                      const Eint nParticleAttr, bool &error);

  herr_t WriteTextures(const Eint timeStep, const double physicalTime, const Eint levelIndex,
                       const double *delta,

                       const double *physicalOrigin, const double *gridCenter,
                       const std::int64_t *integerOrigin,

                       const Eint *dims, const Eint dim, const Eint nFields, char **names,
                       void **dataPtr);

  herr_t WriteFlat(const Eint timeStep, const double physicalTime, const double redshift,
                   const Eint levelIndex, const double *delta,

                   const double *physicalOrigin, const std::int64_t *integerOrigin,
                   const Eint *bboxflags, const Eint *nghostzones,

                   const Eint *dims, const Eint fieldNum, const Eint nFields, const Eint nParticles,
                   const char *name, const void *dataPtr);

  herr_t writeParticles(const Eint nPart, const Eint nAttributes, const Eint nBaryonFields,
                        const Eint Rank, void **pos, void **vel, void *type, void *ID, void *mass,
                        void **attr);

  herr_t writeParticles2(const Eint nPart, const Eint nAttributes, const Eint nBaryonFields,
                         const Eint Rank, void **pos, void **vel, void *type, void *ID, void *mass,
                         void **attr, Eint &alreadyopenedentry,
                         Eint &NumberOfStarParticlesOnProcOnLvlEntry,

                         const Eint timeStep, const double physicalTime, const double redshift,
                         const Eint levelIndex, const double *delta,

                         const double *physicalOrigin, const std::int64_t *integerOrigin,
                         const Eint *bboxflags, const Eint *nghostzones);

  herr_t writeSeparateParticles(const Eint nPart, const Eint nAttributes, const Eint Rank,
                                void **pos, void **vel, void *type, void *ID, void *mass,
                                void **attr, double doubleTime, double doubleRedshift,
                                Eint &alreadyopenedentry, Eint &NumberOfStarParticlesOnProcEntry);

  void IncreaseGridCount();
  void IncreaseParticleGridCount();
  void IncreaseOutputParticleCount();

 protected:
  hid_t h5DataType;
  staggering staggerType;
  fieldtype fieldType;

  hid_t fileId, fileId_particle;
  FILE *index_file;
  Eint relRef[3];
  Eint gridId, particlegridId, output_particle;

  double rootDelta[3];
};

#endif
