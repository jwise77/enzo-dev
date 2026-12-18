/*-*-C++-*-*/
/***********************************************************************
/
/  STAR PARTICLE STRUCTURE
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

#ifndef __PARTICLE_ATTRIBUTE_HANDLER_H
#define __PARTICLE_ATTRIBUTE_HANDLER_H

/* http://www.gamedev.net/topic/474803-c-template-pointer-to-member/ */
#include <cstring>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#ifdef USE_MPI
#include <mpi.h>
#endif
#include <hdf5.h>
#include "ErrorExceptions.h"
class ActiveParticleType;

class ParticleAttributeHandler {
 public:
  std::string name;
#ifdef USE_MPI
  MPI_Datatype mpitype;
#endif
  hid_t hdf5type;
  Eint element_size;
  Eint offset;

  virtual ~ParticleAttributeHandler() = default;

  virtual void SetAttribute(char **buffer, ActiveParticleType *pp) = 0;

  virtual Eint GetAttribute(char **buffer, ActiveParticleType *pp) = 0;

  virtual void PrintAttribute(ActiveParticleType *pp) = 0;

  virtual bool IsVectorAttribute() const { return false; }

  virtual Eint GetInstanceSize(ActiveParticleType * /*pp*/) const { return this->element_size; }

  virtual Eint GetVectorLength(ActiveParticleType * /*pp*/) const { return 1; }

  virtual void PackPaddedVector(char ** /*buffer*/, ActiveParticleType * /*pp*/,
                                Eint /*padded_len*/, double /*pad_value*/) const {}

  virtual void UnpackPaddedVector(char ** /*buffer*/, ActiveParticleType * /*pp*/,
                                  Eint /*stored_len*/, double /*pad_value*/) const {}
};

template <class APClass, typename Type, Type APClass::*var>
class Handler : public ParticleAttributeHandler {
 public:
  Handler(std::string name, Eint offset = 0) {
    this->name = name;
    this->offset = offset;

#ifdef USE_MPI
    this->mpitype = enzo::mpi_type<Type>();
#endif
    this->hdf5type = enzo::hdf5_mem_type<Type>();
    this->element_size = sizeof(Type);
  }

  void SetAttribute(char **buffer, ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    Type *pb = (Type *)(*buffer);
    pp->*var = *(pb++);
    *buffer = (char *)pb;
  }

  Eint GetAttribute(char **buffer, ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    Type *pb = (Type *)(*buffer);
    *(pb++) = pp->*var;
    *buffer = (char *)pb;
    return this->element_size;
  }

  void PrintAttribute(ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    std::cout << std::setprecision(15) << this->name << ": " << pp->*var;
  }
};

template <class APClass, typename Type, Eint N, Type (APClass::*var)[N]>
class ArrayHandler : public ParticleAttributeHandler {
 public:
  ArrayHandler(std::string name, Eint offset = 0) {
    this->name = name;
    this->offset = offset;

#ifdef USE_MPI
    this->mpitype = enzo::mpi_type<Type>();
#endif
    this->hdf5type = enzo::hdf5_mem_type<Type>();
    const char *_name = this->name.c_str();
    /* particle_position and particle_velocity are not actually stored as arrays */
    if (strncmp(_name, "particle_", 9) == 0)
      this->element_size = sizeof(Type);
    else
      this->element_size = sizeof(Type) * N;
  }

  void SetAttribute(char **buffer, ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    Type *pb = (Type *)(*buffer);

    /* For everything except particle_position and particle_velocity 
	 * we need to loop over the size of the arrays
	 */
    const char *_name = this->name.c_str();

    if (strncmp(_name, "particle_", 9) == 0) {
      (pp->*var)[this->offset] = *(pb++);
      *buffer = (char *)pb;
    } else {
      for (Eint ii = 0; ii < N; ii++) {
        (pp->*var)[ii] = *(pb++);
        *(buffer) = (char *)pb;
      }
    }
  }

  Eint GetAttribute(char **buffer, ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    Type *pb = (Type *)(*buffer);

    /* For everything except particle_position and particle_velocity 
	 * we need to loop over the size of the arrays
	 */
    const char *_name = this->name.c_str();
    if (strncmp(_name, "particle_", 9) == 0) {
      *(pb++) = (pp->*var)[this->offset];
      *buffer = (char *)pb;
    } else {
      for (Eint ii = 0; ii < N; ii++) {
        *(pb++) = (pp->*var)[ii];
        *(buffer) = (char *)pb;
      }
    }
    return this->element_size;
  }

  void PrintAttribute(ActiveParticleType *pp_) {
    APClass *pp = static_cast<APClass *>(pp_);
    std::cout << this->name << ": " << (pp->*var)[this->offset];
  }
};

template <class APClass, typename Type, std::vector<Type> APClass::*var>
class VectorHandler : public ParticleAttributeHandler {
 public:
  VectorHandler(std::string name, Eint offset = 0) {
    this->name = name;
    this->offset = offset;
#ifdef USE_MPI
    this->mpitype = enzo::mpi_type<Type>();
#endif
    this->hdf5type = enzo::hdf5_mem_type<Type>();
    this->element_size = static_cast<Eint>(sizeof(Type));
  }

  bool IsVectorAttribute() const override { return true; }

  Eint GetInstanceSize(ActiveParticleType *pp_) const override {
    const APClass *pp = static_cast<const APClass *>(pp_);
    return static_cast<Eint>(sizeof(Eint) + (pp->*var).size() * sizeof(Type));
  }

  Eint GetVectorLength(ActiveParticleType *pp_) const override {
    const APClass *pp = static_cast<const APClass *>(pp_);
    return static_cast<Eint>((pp->*var).size());
  }

  void SetAttribute(char **buffer, ActiveParticleType *pp_) override {
    APClass *pp = static_cast<APClass *>(pp_);
    Eint len = 0;
    std::memcpy(&len, *buffer, sizeof(Eint));
    *buffer += sizeof(Eint);
    if (len < 0) {
      ENZO_VFAIL("VectorHandler::SetAttribute: negative vector length {} for '{}'", len,
                 this->name);
    }
    auto &vec = pp->*var;
    vec.resize(static_cast<std::size_t>(len));
    const std::size_t nbytes = static_cast<std::size_t>(len) * sizeof(Type);
    if (nbytes > 0) {
      std::memcpy(vec.data(), *buffer, nbytes);
      *buffer += nbytes;
    }
  }

  Eint GetAttribute(char **buffer, ActiveParticleType *pp_) override {
    APClass *pp = static_cast<APClass *>(pp_);
    const auto &vec = pp->*var;
    const Eint len = static_cast<Eint>(vec.size());
    std::memcpy(*buffer, &len, sizeof(Eint));
    *buffer += sizeof(Eint);
    const std::size_t nbytes = vec.size() * sizeof(Type);
    if (nbytes > 0) {
      std::memcpy(*buffer, vec.data(), nbytes);
      *buffer += nbytes;
    }
    return static_cast<Eint>(sizeof(Eint) + nbytes);
  }

  void PackPaddedVector(char **buffer, ActiveParticleType *pp_, Eint padded_len,
                        double pad_value) const override {
    const APClass *pp = static_cast<const APClass *>(pp_);
    const auto &vec = pp->*var;
    const Eint ncopy =
        (static_cast<Eint>(vec.size()) < padded_len) ? static_cast<Eint>(vec.size()) : padded_len;
    if (ncopy > 0) {
      const std::size_t nbytes = static_cast<std::size_t>(ncopy) * sizeof(Type);
      std::memcpy(*buffer, vec.data(), nbytes);
      *buffer += nbytes;
    }
    const Type sentinel = static_cast<Type>(pad_value);
    for (Eint idx = ncopy; idx < padded_len; idx++) {
      std::memcpy(*buffer, &sentinel, sizeof(Type));
      *buffer += sizeof(Type);
    }
  }

  void UnpackPaddedVector(char **buffer, ActiveParticleType *pp_, Eint stored_len,
                          double pad_value) const override {
    if (stored_len < 0) {
      ENZO_VFAIL("VectorHandler::UnpackPaddedVector: negative stored_len {} for '{}'", stored_len,
                 this->name);
    }
    APClass *pp = static_cast<APClass *>(pp_);
    std::vector<Type> tmp(static_cast<std::size_t>(stored_len));
    const std::size_t nbytes = static_cast<std::size_t>(stored_len) * sizeof(Type);
    if (nbytes > 0) {
      std::memcpy(tmp.data(), *buffer, nbytes);
      *buffer += nbytes;
    }
    const Type sentinel = static_cast<Type>(pad_value);
    while (!tmp.empty() && tmp.back() == sentinel) {
      tmp.pop_back();
    }
    pp->*var = std::move(tmp);
  }

  void PrintAttribute(ActiveParticleType *pp_) override {
    const APClass *pp = static_cast<const APClass *>(pp_);
    const auto &vec = pp->*var;
    std::cout << this->name << ": [len=" << vec.size() << "]";
  }
};

typedef std::vector<ParticleAttributeHandler *> AttributeVector;

#endif
