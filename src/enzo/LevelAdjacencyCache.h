/***********************************************************************
/
/  ABA-SAFE LEVEL ADJACENCY CACHE INVALIDATION DECLARATIONS
/
/  PURPOSE:
/    Internal declarations for invalidating cached sibling and SUBling
/    adjacency tables when grids are destroyed or hierarchies rebuilt.
/
************************************************************************/

#ifndef ENZO_LEVEL_ADJACENCY_CACHE_H_
#define ENZO_LEVEL_ADJACENCY_CACHE_H_

#include <cstdint>

struct LevelHierarchyEntry;
struct SiblingGridList;

void InvalidateCachedSiblingLists() noexcept;
void InvalidateCachedSiblingList(int level) noexcept;
std::uint64_t GetHierarchySiblingEpoch() noexcept;
std::uint64_t GetLevelSiblingEpoch(int level) noexcept;
bool ConsumeBorrowedSiblingList(SiblingGridList *sibling_list) noexcept;
void InvalidateCachedSublingLists() noexcept;
void InvalidateCachedSublingList(int level) noexcept;
bool ConsumeBorrowedSublingList(LevelHierarchyEntry **subling_list) noexcept;
void InvalidateCachedHostPotentialPlans() noexcept;
void InvalidateCachedHostPotentialPlan(int level) noexcept;

void BeginDeferredGridDestructorInvalidation() noexcept;
void EndDeferredGridDestructorInvalidation() noexcept;

struct ScopedDeferredGridDestructorInvalidation {
  ScopedDeferredGridDestructorInvalidation() noexcept {
    BeginDeferredGridDestructorInvalidation();
  }
  ~ScopedDeferredGridDestructorInvalidation() noexcept {
    EndDeferredGridDestructorInvalidation();
  }
  ScopedDeferredGridDestructorInvalidation(const ScopedDeferredGridDestructorInvalidation &) =
      delete;
  ScopedDeferredGridDestructorInvalidation &operator=(
      const ScopedDeferredGridDestructorInvalidation &) = delete;
};

#endif  // ENZO_LEVEL_ADJACENCY_CACHE_H_
