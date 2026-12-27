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

void InvalidateCachedSiblingLists() noexcept;
void InvalidateCachedSiblingList(int level) noexcept;
void InvalidateCachedSublingLists() noexcept;

#endif  // ENZO_LEVEL_ADJACENCY_CACHE_H_
