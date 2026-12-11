/*-*-C++-*-*/
/***********************************************************************
/
/  ACTIVE PARTICLE LIST CONTAINER DECLARATION
/
/  Split from ActiveParticle.h so Grid.h can embed
/  ActiveParticleList<ActiveParticleType> without pulling in
/  ParticleAttributeHandler.h, h5utilities.h (<hdf5.h>), or heavy STL
/  headers (<iostream>, <iomanip>, <map>, <algorithm>, <string>).
/
************************************************************************/
#ifndef __ACTIVE_PARTICLE_LIST_H
#define __ACTIVE_PARTICLE_LIST_H

#include <vector>

class ActiveParticleType;

template <class ap_type>
class ActiveParticleList {
 private:
  std::vector<ap_type *> internalBuffer;

 public:
  ActiveParticleList(void) {};
  ActiveParticleList(const Eint inputParticleCount);
  ActiveParticleList(const ActiveParticleList &OtherList);
  ~ActiveParticleList(void);
  ap_type *&operator[](const Eint nIndex);
  ActiveParticleList &operator=(const ActiveParticleList &OtherList);
  void copy_and_insert(ap_type &input_particle);
  void insert(ap_type &input_particle);
  void clear(void);
  void erase(Eint index);
  void reserve(Eint size);
  void move_to_end(Eint index);
  void mark_for_deletion(Eint index);
  void delete_marked_particles(void);
  Eint size(void);
  void sort_grid(const Eint first, const Eint last);
  void sort_number(const Eint first, const Eint last);
};

extern template class ActiveParticleList<ActiveParticleType>;

#endif
