/* ListOfParticles declarations */

#ifndef LIST_OF_PARTICLES_DEFINED__
#define LIST_OF_PARTICLES_DEFINED__

struct ListOfParticles {
  Eint NumberOfParticles;
  Eint NumberOfValues;
  Real *ParticlePosition[MAX_DIMENSION];
  Real *ParticleVelocity[MAX_DIMENSION];
  PINT   *ParticleIndex;
  Real *ParticleRadius;
  Real *ParticleValue[MAX_NUMBER_OF_BARYON_FIELDS];
  ListOfParticles *NextList;
};


#endif
