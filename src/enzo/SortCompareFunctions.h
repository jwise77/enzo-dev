#ifndef SORT_COMPARE_FUNCTIONS_H_
#define SORT_COMPARE_FUNCTIONS_H_

// comparer functions for std::sort

struct cmp_grid {
  bool operator()(particle_data const &a, particle_data const &b) const {
    if (a.grid < b.grid)
      return true;
    else
      return false;
  }
};

struct cmp_proc {
  bool operator()(particle_data const &a, particle_data const &b) const {
    if (a.proc < b.proc)
      return true;
    else
      return false;
  }
};

struct cmp_hkey {
  // Strict weak ordering on hilbert_data by (hkey_u64, hkey, grid_num) for std::sort.
  bool operator()(hilbert_data const &a, hilbert_data const &b) const {
    if (a.hkey_u64 != b.hkey_u64) {
      return a.hkey_u64 < b.hkey_u64;
    }
    if (a.hkey != b.hkey) {
      return a.hkey < b.hkey;
    }
    return a.grid_num < b.grid_num;
  }
};

struct cmp_grid1 {
  bool operator()(two_int const &a, two_int const &b) const {
    if (a.grid < b.grid)
      return true;
    else
      return false;
  }
};

struct cmp_proc1 {
  bool operator()(two_int const &a, two_int const &b) const {
    if (a.proc < b.proc)
      return true;
    else
      return false;
  }
};

#endif  // SORT_COMPARE_FUNCTIONS_H_
