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

#ifdef __macros_and_parameters_h_
#ifdef LARGE_INTS
#undef int
#endif
#ifdef CONFIG_BFLOAT_8
#undef float
#endif
#endif
#include <vector>
#ifdef __macros_and_parameters_h_
#ifdef LARGE_INTS
#define int long_int
#endif
#ifdef CONFIG_BFLOAT_8
#define float double
#endif
#endif

class ActiveParticleType;

template <class ap_type> class ActiveParticleList
{
private:
  std::vector<ap_type*> internalBuffer;

public:
  ActiveParticleList(void) {};
  ActiveParticleList(const int inputParticleCount);
  ActiveParticleList(const ActiveParticleList &OtherList);
  ~ActiveParticleList(void);
  ap_type*& operator[] (const int nIndex);
  ActiveParticleList& operator=(const ActiveParticleList& OtherList);
  void copy_and_insert(ap_type& input_particle);
  void insert(ap_type& input_particle);
  void clear(void);
  void erase(int index);
  void reserve(int size);
  void move_to_end(int index);
  void mark_for_deletion(int index);
  void delete_marked_particles(void);
  int size(void);
  void sort_grid(const int first, const int last);
  void sort_number(const int first, const int last);
};

extern template class ActiveParticleList<ActiveParticleType>;

#endif
