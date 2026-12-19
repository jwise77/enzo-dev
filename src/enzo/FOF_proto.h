#ifndef __FOF_PROTO_H
#define __FOF_PROTO_H

#ifdef USE_MPI
#include <mpi.h>

struct FOFScopedMpiType {
  MPI_Datatype type;
  explicit FOFScopedMpiType(int byte_count) {
    MPI_Type_contiguous(byte_count, MPI_BYTE, &type);
    MPI_Type_commit(&type);
  }
  ~FOFScopedMpiType() { MPI_Type_free(&type); }
  FOFScopedMpiType(const FOFScopedMpiType &) = delete;
  FOFScopedMpiType &operator=(const FOFScopedMpiType &) = delete;
};
#endif

void allocate_memory(FOFData &AllVars);
void check_cell(FOFData &AllVars, Eint p, Eint i, Eint j, Eint k);
void compile_group_catalogue(FOFData &AllVars);

std::int32_t comp_func(void const *a, void const *b);
std::int32_t comp_func2(void const *a, void const *b);
std::int32_t comp_func_partcoord(void const *a, void const *b);
std::int32_t comp_func_gr(void const *a, void const *b);
std::int32_t comp_func_partminid(void const *a, void const *b);
std::int32_t compare_slab(const void *a, const void *b);

Eint coarse_binning(FOFData &AllVars);
void deallocate_all_memory(FOFData &D);
void density(FOFData &A);
Eint do_subfind_in_group(FOFData &D, FOF_particle_data *pbuf, Eint grlen, Eint *sublen,
                         Eint *suboffset);
void exchange_shadow(FOFData &AllVars, Eint TopGridResolution, bool SmoothData);
void find_groups(FOFData &AllVars);
void find_minids(FOFData &AllVars);
void find_subgroups(FOFData &D);
Eint get_particles(Eint dest, Eint minid, Eint len, FOF_particle_data *buf, FOFData &AllVars);
void get_properties(FOFData D, FOF_particle_data *p, Eint len, bool subgroup, Real *pcm, Real *pcmv,
                    Real *pmtot, Real *pmstars, Real *pmvir, Real *prvir, Real *pL, Real *pvrms,
                    Real *pspin);
void iindexx(Eint n, Eint arr[], Eint indx[]);
void indexx(Eint n, Real arr[], Eint indx[]);
void init_coarse_grid(FOFData &AllVars);
Eint link_across(FOFData &AllVars);
void linkit(Eint p, Eint s, FOFData &AllVars);
void link_local_slab(FOFData &AllVars);
void marking(FOFData &AllVars);
Eint number_of_unbound(FOFData &D, Eint head, Eint len);
void order_subgroups_by_potential(FOFData &D);
double FOF_periodic_wrap(double x, double boxsize);
double FOF_periodic(double x, double boxsize);
void save_groups(FOFData &AllVars, Eint CycleNumber, FLOAT EnzoTime);
Real selectb(unsigned long k, unsigned long n, Real arr[], Eint ind[]);
void sort_int(unsigned long n, Eint arr[]);
void sort2_flt_int(unsigned long n, Real arr[], Eint brr[]);
void sort2_int(unsigned long n, Eint arr[], Eint brr[]);
void set_sph_kernel(FOFData &A);
void set_units(FOFData &AllVars);
void stitch_together(FOFData &AllVars);
void subfind(FOFData &D, Eint CycleNumber, FLOAT EnzoTime);
Eint unbind(FOFData &D, Eint head, Eint len);
void unbind_node(FOFData &D, Eint k);
void walk_tree_and_unbind(FOFData &D);

#endif
