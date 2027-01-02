/***********************************************************************
/
/  HOST EXPLICIT TEMPLATE INSTANTIATIONS FOR ROSENBROCK COOLING SOLVER
/
/  PURPOSE:
/    Compiles the host-only rc_rosenbrock_solve_cell and
/    rc_run_rate_cool_rosenbrock_cell explicit instantiations in their
/    own translation unit (excluded from GPU OpenMP offload targets) so
/    RateCoolCpu.C and Rosenbrock instantiations compile in parallel.
/
************************************************************************/

#include "cooling/RateCoolDriverInternal.h"

#if !defined(ENZO_OMP_OFFLOAD)
namespace enzo::cooling {
template bool rc_rosenbrock_solve_cell<6, true, 0>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 0>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<12, true, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 3>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 4>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 5>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<6, false, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, false, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<12, false, 0>(const RateCoolTableView &,
                                                     const RateCoolParams &, StiffCellWorkItem &,
                                                     Real, Real, Real, Real, Real, Real, double,
                                                     Real, Real, const CloudyGridCache *,
                                                     Real) noexcept;
namespace detail {
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<0>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<3>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<4>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<5>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
}  // namespace detail
}  // namespace enzo::cooling
#endif
