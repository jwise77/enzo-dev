"""Declarative nose / yt AnswerTesting builders for Enzo run/ test scripts.

Every factory preserves exact nose discovery names (function __name__ and
__module__) and exact yt AnswerTestingTest keys (_type_name and _attrs) so
stored gold-standard answer caches remain 100% compatible.
"""

import glob
import os
import shutil
import numpy as np

from .analytical import (
    extract_noh_diagonal,
    free_expansion_distance,
    noh_analytical_density,
    riemann2d_four_rarefaction_edge_profile,
    verify_riemann2d_four_rarefaction_fields,
)
from .loaders import (
    compute_slice_frb_metrics,
    get_answer_rtol,
    get_answer_tolerance,
    load_final_output,
    resolve_test_paths,
)


DEFAULT_SHOCK_TUBE_FIELDS = [
    ("gas", "density"),
    ("gas", "velocity_x"),
    ("gas", "pressure"),
    ("gas", "specific_thermal_energy"),
]


def _bind_to_module(obj, module_name, name):
    """Attach a dynamically created function or class to the target test module."""
    obj.__name__ = name
    obj.__qualname__ = name
    if module_name:
        obj.__module__ = module_name
    return obj


def _make_answer_test_base():
    from yt.utilities.answer_testing.framework import AnswerTestingTest

    return AnswerTestingTest


def _assert_allclose_answer(new_result, old_result):
    from yt.testing import assert_allclose

    assert_allclose(new_result, old_result, rtol=get_answer_rtol(), atol=0)


# ---------------------------------------------------------------------------
# 1. FieldValuesTest / AllFieldValuesTest (Cooling, Freefall, BrioWu, Metal, Orbit)
# ---------------------------------------------------------------------------


def make_field_values_test(
    module_file,
    fields,
    test_cls="FieldValuesTest",
    func_name="test_field_values",
    pf_name=None,
    module_name=None,
):
    """Build a requires_outputlog nose generator yielding FieldValuesTest or AllFieldValuesTest."""
    from yt.frontends.enzo.answer_testing_support import requires_outputlog
    from yt.utilities.answer_testing import framework

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    field_test_cls = getattr(framework, test_cls)
    field_tuple = tuple(fields)

    @requires_outputlog(dir_name, resolved_pf)
    def _test():
        pf = load_final_output(resolved_pf, dir_name, find_outputs=True)
        tolerance = get_answer_tolerance()
        for field in field_tuple:
            yield field_test_cls(pf, field, decimals=tolerance)

    return _bind_to_module(_test, module_name, func_name)


# ---------------------------------------------------------------------------
# 2. Almost-standard simulation tests (+ optional DivB check for MHDCT)
# ---------------------------------------------------------------------------


def make_almost_standard_tests(
    module_file,
    sim_path,
    base_fields,
    pf_name=None,
    field_list_prefix=("enzo",),
    test_func_name="test_standard",
    include_divb=False,
    divb_tol=1e-10,
    module_name=None,
):
    """Return a dict of nose test functions (test_standard/test_almost_standard, test_exist, ...)."""
    from yt.frontends.enzo.answer_testing_support import (
        requires_outputlog,
        standard_small_simulation,
    )
    from yt.utilities.answer_testing.framework import (
        VerifySimulationSameTest,
        sim_dir_load,
    )

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    fields_tuple = tuple(base_fields)

    @requires_outputlog(dir_name, resolved_pf)
    def _test_standard():
        sim = sim_dir_load(resolved_pf, path=sim_path, find_outputs=True)
        sim.get_time_series()
        yield VerifySimulationSameTest(sim)
        base_pf = sim[0]
        if field_list_prefix is None:
            fields = [f for f in fields_tuple if f in base_pf.field_list]
        else:
            fields = [f for f in fields_tuple if field_list_prefix + (f,) in base_pf.field_list]
        pf = sim[-1]
        for test in standard_small_simulation(pf, fields):
            yield test

    def _test_exist():
        filename = os.path.join(dir_name, "OutputLog")
        assert os.path.exists(filename)

    out = {
        test_func_name: _bind_to_module(_test_standard, module_name, test_func_name),
        "test_exist": _bind_to_module(_test_exist, module_name, "test_exist"),
    }

    if include_divb:

        @requires_outputlog(dir_name, resolved_pf)
        def _test_divb_ct():
            """Make sure that Divergence of B is zero everywhere."""
            sim = sim_dir_load(resolved_pf, path=sim_path, find_outputs=True)
            sim.get_time_series()
            yield VerifySimulationSameTest(sim)
            pf = sim[-1]
            max_value = float(pf.find_max(("enzo", "DivB"))[0])
            assert max_value < divb_tol

        out["test_DivB_CT"] = _bind_to_module(_test_divb_ct, module_name, "test_DivB_CT")

    return out


# ---------------------------------------------------------------------------
# 3. 1D ShockTubeTest (Sod + Toro 1..7 + AMR variants)
# ---------------------------------------------------------------------------


def make_shock_tube_test(
    module_file,
    data_file,
    solution_file,
    les,
    res,
    rtol,
    atol,
    fields=None,
    pf_name=None,
    func_name="test_shock_tube",
    use_requires_outputlog=True,
    module_name=None,
):
    """Build a ShockTubeTest function preserving exact tolerances and windows."""
    from yt.frontends.enzo.answer_testing_support import (
        ShockTubeTest,
        requires_outputlog,
    )

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    field_list = list(DEFAULT_SHOCK_TUBE_FIELDS if fields is None else fields)
    les_list = list(les)
    res_list = list(res)

    def _test():
        test = ShockTubeTest(
            data_file, solution_file, field_list, les_list, res_list, rtol, atol
        )
        return test()

    if use_requires_outputlog:
        _test = requires_outputlog(dir_name, resolved_pf)(_test)

    return _bind_to_module(_test, module_name, func_name)


# ---------------------------------------------------------------------------
# 4. 2D Slice FRB Image AnswerTestingTest (MHD Rotor, Sedov, Photon tests)
# ---------------------------------------------------------------------------


def make_slice_frb_image_test(
    module_file,
    fields,
    type_name,
    resolution=(200, 200),
    bounds=(0.0, 1.0, 0.0, 1.0),
    axis=2,
    coord=0.5,
    antialias=True,
    func_name="test_image",
    class_name="SliceFRBImageAnswerTest",
    pf_name=None,
    module_name=None,
):
    """Return (AnswerTestClass, test_func) for slice FRB [mean, std, min, max] tests."""
    from yt.frontends.enzo.answer_testing_support import requires_outputlog

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    fields_tuple = tuple(fields)
    AnswerTestingTest = _make_answer_test_base()

    class _SliceImageAnswerTest(AnswerTestingTest):
        _type_name = type_name
        _attrs = ("field",)

        def __init__(self, pf, field):
            self.ds = pf
            self.field = field

        def run(self):
            return compute_slice_frb_metrics(
                self.ds,
                self.field,
                axis=axis,
                coord=coord,
                bounds=bounds,
                resolution=resolution,
                antialias=antialias,
            )

        def compare(self, new_result, old_result):
            _assert_allclose_answer(new_result, old_result)

    _bind_to_module(_SliceImageAnswerTest, module_name, class_name)

    @requires_outputlog(dir_name, resolved_pf)
    def _test():
        pf = load_final_output(resolved_pf, dir_name, find_outputs=True)
        for field in fields_tuple:
            yield _SliceImageAnswerTest(pf, field)

    _bind_to_module(_test, module_name, func_name)
    return _SliceImageAnswerTest, _test


# ---------------------------------------------------------------------------
# 5. 2D / 3D Noh Problem tests (ShockImage + RadialDensity)
# ---------------------------------------------------------------------------


def make_noh_tests(
    module_file,
    dim,
    type_prefix,
    resolution=(400, 400),
    func_name=None,
    pf_name=None,
    module_name=None,
):
    """Return (TestShockImage, TestRadialDensity, test_func) for 2D/3D Noh problems."""
    from yt.frontends.enzo.answer_testing_support import requires_outputlog

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    resolved_func_name = func_name or f"test_{type_prefix}"
    AnswerTestingTest = _make_answer_test_base()

    class _NohShockImage(AnswerTestingTest):
        _type_name = f"{type_prefix}_image"
        _attrs = ()

        def __init__(self, pf):
            self.ds = pf

        def run(self):
            return compute_slice_frb_metrics(
                self.ds,
                "Density",
                axis=2,
                coord=0.5,
                bounds=(0.0, 1.0, 0.0, 1.0),
                resolution=resolution,
                antialias=False,
            )

        def compare(self, new_result, old_result):
            _assert_allclose_answer(new_result, old_result)

    class _NohRadialDensity(AnswerTestingTest):
        _type_name = f"{type_prefix}_radial"
        _attrs = ()

        def __init__(self, pf):
            self.ds = pf

        def run(self):
            _r, _den, _diag_r, diag_den = extract_noh_diagonal(self.ds, dim)
            return np.array(diag_den)

        def compare(self, new_result, old_result):
            _assert_allclose_answer(new_result, old_result)

        def plot(self):
            import matplotlib.pyplot as plt

            t = self.ds.parameters["InitialTime"]
            r, den, diag_r, diag_den = extract_noh_diagonal(self.ds, dim)
            r_shock, inner_den, postshock_r, postshock_den = noh_analytical_density(t, dim)
            p_all = plt.plot(r, den, "b.", ms=4, alpha=0.2)
            p_diag = plt.plot(diag_r, diag_den, "r.", ms=6, alpha=0.8)
            p_analy = plt.plot(postshock_r, postshock_den, "k-")
            plt.legend(
                [p_all[0], p_diag[0], p_analy[0]],
                ["Simulation All", "Simulation Diagonal", "Analytical"],
            )
            plt.plot([0.0, r_shock], [inner_den, inner_den], "k-")
            plt.xlim(0.0, np.sqrt(float(dim)))
            plt.xlabel("r")
            plt.ylabel("Density")
            outfile = f"{self.ds}_density.png"
            plt.savefig(outfile)
            plt.clf()
            return [outfile]

    _bind_to_module(_NohShockImage, module_name, "TestShockImage")
    _bind_to_module(_NohRadialDensity, module_name, "TestRadialDensity")

    @requires_outputlog(dir_name, resolved_pf)
    def _test():
        pf = load_final_output(resolved_pf, dir_name, find_outputs=True)
        yield _NohShockImage(pf)
        yield _NohRadialDensity(pf)

    _bind_to_module(_test, module_name, resolved_func_name)
    return _NohShockImage, _NohRadialDensity, _test


# ---------------------------------------------------------------------------
# 6. FreeExpansion ray distance tests
# ---------------------------------------------------------------------------


def make_free_expansion_test(
    module_file,
    start,
    end,
    func_name="test_collapse_max_value",
    pf_name=None,
    module_name=None,
):
    """Return (TestFreeExpansionDistance, test_func) for 1D/2D FreeExpansion tests."""
    from yt.frontends.enzo.answer_testing_support import requires_outputlog

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    start_pt = list(start)
    end_pt = list(end)
    AnswerTestingTest = _make_answer_test_base()

    class _FreeExpansionDistance(AnswerTestingTest):
        _type_name = "ExpansionDistance"
        _attrs = ()

        def __init__(self, pf):
            self.ds = pf

        def run(self):
            return free_expansion_distance(self.ds, start_pt, end_pt)

        def compare(self, new_result, old_result):
            _assert_allclose_answer(new_result, old_result)

    _bind_to_module(_FreeExpansionDistance, module_name, "TestFreeExpansionDistance")

    @requires_outputlog(dir_name, resolved_pf)
    def _test():
        pf = load_final_output(resolved_pf, dir_name, find_outputs=True)
        yield _FreeExpansionDistance(pf)

    _bind_to_module(_test, module_name, func_name)
    return _FreeExpansionDistance, _test


# ---------------------------------------------------------------------------
# 7. CosmologySimulation test suite (amr_cosmology, amr_nested_cosmology, dm_only)
# ---------------------------------------------------------------------------


def make_cosmology_sim_suite(
    module_file,
    include_baryons=True,
    max_density_dump="RD0009/RD0009",
    module_name=None,
):
    """Build the CosmologySimulation test functions sharing HMF/mass/output/phase logic."""
    dir_name, pf_name = resolve_test_paths(module_file)
    sim_dir = os.path.basename(dir_name)

    def _get_runtime_cfg():
        test_data_dir = os.path.join(os.environ.get("COSMO_TEST_DATA_DIR", "."), sim_dir)
        os.makedirs(test_data_dir, exist_ok=True)
        generate_answers = int(os.environ.get("COSMO_TEST_GENERATE", 1))
        tolerance = int(os.environ.get("COSMO_TEST_MASS_TOLERANCE", 8))
        return test_data_dir, generate_answers, tolerance

    def _save_or_compare(ds, filename, data, keys, rel_tol=None, exact=False):
        import yt
        from numpy.testing import assert_equal
        from yt.testing import assert_rel_equal

        test_data_dir, generate_answers, default_tol = _get_runtime_cfg()
        save_filename = os.path.join(dir_name, filename)
        yt.save_as_dataset(ds, save_filename, data)
        compare_filename = os.path.join(test_data_dir, filename)
        if generate_answers:
            shutil.move(save_filename, compare_filename)
            return
        ds_comp = yt.load(compare_filename)
        tol = default_tol if rel_tol is None else rel_tol
        for key in keys:
            if exact:
                assert_equal(data[key], ds_comp.data[key])
            else:
                assert_rel_equal(data[key], ds_comp.data[key], tol)

    def _test_hmf():
        import matplotlib.pyplot as plt
        from yt_astro_analysis.halo_analysis import HaloCatalog

        ds = load_final_output(pf_name, dir_name, find_outputs=False)
        hc = HaloCatalog(
            data_ds=ds,
            finder_method="fof",
            output_dir=os.path.join(dir_name, "halo_catalogs/catalog"),
        )
        hc.create()
        masses = hc.data_ds.r[("all", "particle_mass")].in_units("Msun")
        h = ds.hubble_constant
        mtot = np.log10(masses * 1.2) - np.log10(h)
        masses_sim = np.sort(mtot)
        sim_volume = ds.domain_width.in_units("Mpccm").prod()
        n_cumulative_sim = np.arange(len(mtot), 0, -1)
        masses_sim, unique_indices = np.unique(masses_sim, return_index=True)
        n_cumulative_sim = n_cumulative_sim[unique_indices] / sim_volume
        data = {"masses": masses_sim, "n_sim": n_cumulative_sim}

        plt.figure(figsize=(8, 8))
        plt.semilogy(masses_sim, n_cumulative_sim, "-")
        plt.ylabel(r"Cumulative Halo Number Density $\mathrm{Mpc}^{-3}$", fontsize=16)
        plt.xlabel(r"log Mass/$\mathrm{M}_{\odot}$", fontsize=16)
        plt.tick_params(labelsize=16)
        plt.savefig(os.path.join(dir_name, "hmf.png"), format="png")
        plt.close()

        _save_or_compare(ds, "hmf.h5", data, ("masses", "n_sim"), rel_tol=8)

    def _test_dark_matter_mass():
        ds = load_final_output(pf_name, dir_name, find_outputs=True)
        ad = ds.all_data()
        mdm = np.sum(ad[("all", "particle_mass")][ad[("all", "particle_type")] == 1].to("Msun"))
        output_data = {("data", "mass"): mdm}
        _save_or_compare(ds, "DM_mass_results.h5", output_data, (("data", "mass"),))

    def _test_output_number():
        import yt

        ds = yt.load(os.path.join(dir_name, "DD0000/DD0000"))
        dd_num = len(glob.glob(os.path.join(dir_name, "DD????/DD????")))
        rd_num = len(glob.glob(os.path.join(dir_name, "RD????/RD????")))
        output_data = {"number_of_files": np.array([dd_num, rd_num])}
        _save_or_compare(
            ds, "outputnum_results.h5", output_data, ("number_of_files",), exact=True
        )

    suite = {
        "test_hmf": _bind_to_module(_test_hmf, module_name, "test_hmf"),
        "test_dark_matter_mass": _bind_to_module(
            _test_dark_matter_mass, module_name, "test_dark_matter_mass"
        ),
        "test_output_number": _bind_to_module(
            _test_output_number, module_name, "test_output_number"
        ),
    }

    if include_baryons:

        def _load_baryon_masses():
            from yt.utilities.answer_testing.framework import sim_dir_load

            sim = sim_dir_load(pf_name, path=dir_name, find_outputs=True)
            if sim.parameters["CosmologySimulationOmegaBaryonNow"] == 0.0:
                return None, None, None
            sim.get_time_series()
            ds = sim[-1]
            ad = ds.all_data()
            mstar = np.sum(
                ad[("all", "particle_mass")][ad[("all", "particle_type")] == 2].to("Msun")
            )
            mgas = np.sum(ad[("gas", "cell_mass")].to("Msun"))
            return ds, mstar, mgas

        def _test_max_density_halo_quantities():
            import yt

            ds = yt.load(os.path.join(dir_name, max_density_dump))
            _val, pos = ds.find_max(("enzo", "Density"))
            sp = ds.sphere(pos, (1000.0, "kpc"))
            dm = sp[("nbody", "creation_time")] < 0
            dm_mass = np.sum(sp[("all", "particle_mass")][dm]).in_units("Msun")
            gas_mass = np.sum(sp[("gas", "cell_mass")].in_units("Msun"))
            ptest0 = yt.create_profile(sp, "radius", "density", n_bins=[20])
            ptest1 = yt.create_profile(sp, "radius", "temperature", n_bins=[20])
            data = {
                "dm_mass": dm_mass,
                "gas_mass": gas_mass,
                "max_position": pos,
                "density_profile": ptest0["density"],
                "temperature_profile": ptest1["temperature"],
            }
            _save_or_compare(
                ds,
                "max_density_halo_quantities.h5",
                data,
                ("dm_mass", "gas_mass", "max_position", "density_profile", "temperature_profile"),
            )

        def _test_individual_baryon_mass():
            ds, mstar, mgas = _load_baryon_masses()
            if ds is None:
                return
            output_data = {"masses": np.array([mstar, mgas])}
            _save_or_compare(ds, "gas_stars_mass_results.h5", output_data, ("masses",))

        def _test_total_baryon_mass():
            ds, mstar, mgas = _load_baryon_masses()
            if ds is None:
                return
            output_data = {"masses": mstar + mgas}
            _save_or_compare(ds, "baryon_mass_results.h5", output_data, ("masses",))

        def _test_phase():
            import yt
            from yt.utilities.answer_testing.framework import sim_dir_load

            es = sim_dir_load(pf_name, path=dir_name)
            es.get_time_series(redshifts=[0])
            ds = es[-1]
            ad = ds.all_data()
            profile = ad.profile(
                [("gas", "density")], [("gas", "temperature"), ("gas", "cell_mass")]
            )
            profile1 = ad.profile(
                [("gas", "density")],
                [("gas", "temperature"), ("gas", "cooling_time")],
                weight_field=("gas", "cell_mass"),
            )
            data = {
                ("data", "density"): profile.x,
                ("data", "temperature"): profile[("gas", "temperature")],
                ("data", "cooling_time"): profile1[("gas", "cooling_time")],
                ("data", "cell_mass"): profile[("gas", "cell_mass")],
            }
            pp = yt.PhasePlot(
                ad, ("gas", "density"), ("gas", "temperature"), ("gas", "cell_mass")
            )
            pp.set_unit(("gas", "cell_mass"), "Msun")
            pp.save(dir_name)
            pp1 = yt.PhasePlot(
                ad,
                ("gas", "density"),
                ("gas", "temperature"),
                ("gas", "cooling_time"),
                weight_field=("gas", "cell_mass"),
            )
            pp1.save(dir_name)

            _save_or_compare(
                ds,
                "phase_data.h5",
                data,
                (
                    ("data", "density"),
                    ("data", "temperature"),
                    ("data", "cooling_time"),
                    ("data", "cell_mass"),
                ),
                rel_tol=8,
            )

        suite["test_max_density_halo_quantities"] = _bind_to_module(
            _test_max_density_halo_quantities, module_name, "test_max_density_halo_quantities"
        )
        suite["test_individual_baryon_mass"] = _bind_to_module(
            _test_individual_baryon_mass, module_name, "test_individual_baryon_mass"
        )
        suite["test_total_baryon_mass"] = _bind_to_module(
            _test_total_baryon_mass, module_name, "test_total_baryon_mass"
        )
        suite["test_phase"] = _bind_to_module(_test_phase, module_name, "test_phase")

    return suite


# ---------------------------------------------------------------------------
# 8. 2D Four-Rarefaction Riemann Problem (Liska & Wendroff Case 1)
# ---------------------------------------------------------------------------


def make_riemann2d_rarefaction_test(
    module_file,
    resolution=(200, 200),
    gamma=1.4,
    edge_l1_tol=0.015,
    sym_tol=1e-6,
    edge_vy_tol=1e-3,
    func_name="test_riemann2d_rarefaction",
    pf_name=None,
    module_name=None,
):
    """Build a requires_outputlog test verifying the 2D four-rarefaction benchmark."""
    from yt.frontends.enzo.answer_testing_support import requires_outputlog

    dir_name, resolved_pf = resolve_test_paths(module_file, pf_name)
    nx, ny = int(resolution[0]), int(resolution[1])

    def _run_verification():
        ds = load_final_output(resolved_pf, dir_name, find_outputs=True)
        t = float(ds.current_time)
        slc = ds.slice(2, 0.5)
        frb = slc.to_frb((1.0, "code_length"), (nx, ny), center=(0.5, 0.5, 0.5))
        # FRB indexing is [row=y, col=x]; transpose to [ix, iy] convention.
        rho = np.asarray(frb[("enzo", "Density")], dtype=float).T
        vx = np.asarray(frb[("enzo", "x-velocity")], dtype=float).T
        vy = np.asarray(frb[("enzo", "y-velocity")], dtype=float).T
        if ("gas", "pressure") in ds.derived_field_list:
            p = np.asarray(frb[("gas", "pressure")], dtype=float).T
        else:
            te = np.asarray(frb[("enzo", "TotalEnergy")], dtype=float).T
            p = (gamma - 1.0) * rho * (te - 0.5 * (vx * vx + vy * vy))
        x = (np.arange(nx, dtype=float) + 0.5) / nx
        y = (np.arange(ny, dtype=float) + 0.5) / ny
        verify_riemann2d_four_rarefaction_fields(
            rho,
            vx,
            vy,
            p,
            x,
            y,
            t,
            gamma=gamma,
            edge_l1_tol=edge_l1_tol,
            sym_tol=sym_tol,
            edge_vy_tol=edge_vy_tol,
        )

    _run_verification.__name__ = f"{func_name}_verify"

    @requires_outputlog(dir_name, resolved_pf)
    def _test():
        yield _run_verification

    return _bind_to_module(_test, module_name, func_name)


# Prevent nose from discovering imported factory helpers as test callables.
for _factory_fn in (
    make_field_values_test,
    make_almost_standard_tests,
    make_shock_tube_test,
    make_slice_frb_image_test,
    make_noh_tests,
    make_free_expansion_test,
    make_cosmology_sim_suite,
    make_riemann2d_rarefaction_test,
):
    _factory_fn.__test__ = False
