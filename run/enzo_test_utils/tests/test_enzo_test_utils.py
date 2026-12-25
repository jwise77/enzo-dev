"""Unit tests for run/enzo_test_utils."""

import math
import os
import sys
import types

import numpy as np
import pytest

_RUN_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _RUN_DIR not in sys.path:
    sys.path.insert(0, _RUN_DIR)

from enzo_test_utils import analytical, factories, fld, loaders, plotting


# ---------------------------------------------------------------------------
# analytical.py unit tests
# ---------------------------------------------------------------------------


def test_composite_quadrature_accuracy():
    x = np.linspace(0.0, math.pi, 1001)
    y = np.sin(x)
    assert math.isclose(analytical.composite_simpson(y, x), 2.0, rel_tol=1e-10)
    assert math.isclose(analytical.composite_trapezoid(y, x), 2.0, rel_tol=1e-5)

    # Even node count raises ValueError for Simpson
    with pytest.raises(ValueError):
        analytical.composite_simpson(np.zeros(4), np.linspace(0, 1, 4))


def test_load_exact_shock_tube_and_norms(tmp_path):
    exact_file = tmp_path / "exact.txt"
    xs = np.linspace(0.0, 1.0, 11)
    rows = np.column_stack([xs, 1.0 + xs, 2.0 * xs, 3.0 + 0.5 * xs, 4.0 - xs])
    np.savetxt(exact_file, rows)

    exact = analytical.load_exact_shock_tube(str(exact_file))
    assert set(exact.keys()) == set(analytical.SHOCK_TUBE_COLUMNS)
    assert np.allclose(exact["Density"], 1.0 + xs)

    ray_x = np.linspace(0.05, 0.95, 10)
    ray_dx = np.full_like(ray_x, 0.1)
    # Exact match -> zero norms
    sim_exact = {
        "Density": 1.0 + ray_x,
        "x-velocity": 2.0 * ray_x,
        "Pressure": 3.0 + 0.5 * ray_x,
        "InternalEnergy": 4.0 - ray_x,
    }
    _interp, norm, maxnorm = analytical.compute_shock_tube_error_norms(
        ray_x, ray_dx, sim_exact, exact
    )
    for key in sim_exact:
        assert norm[key] < 1e-12
        assert maxnorm[key] < 1e-12

    # Constant +0.5 perturbation on Density -> L1 = 0.5, Linf = 0.05
    sim_pert = dict(sim_exact)
    sim_pert["Density"] = sim_exact["Density"] + 0.5
    _interp, norm2, maxnorm2 = analytical.compute_shock_tube_error_norms(
        ray_x, ray_dx, sim_pert, exact
    )
    assert math.isclose(norm2["Density"], 0.5, rel_tol=1e-12)
    assert math.isclose(maxnorm2["Density"], 0.05, rel_tol=1e-12)


def test_noh_analytical_density_2d_and_3d():
    r_shock2, inner2, post_r2, post_den2 = analytical.noh_analytical_density(0.6, dim=2)
    assert math.isclose(r_shock2, 0.2, rel_tol=1e-12)
    assert math.isclose(inner2, 16.0, rel_tol=1e-12)
    assert math.isclose(post_r2[-1], math.sqrt(2.0), rel_tol=1e-12)
    assert math.isclose(post_den2[0], 1.0 + 0.6 / 0.2, rel_tol=1e-12)

    r_shock3, inner3, post_r3, post_den3 = analytical.noh_analytical_density(0.6, dim=3)
    assert math.isclose(r_shock3, 0.2, rel_tol=1e-12)
    assert math.isclose(inner3, 64.0, rel_tol=1e-12)
    assert math.isclose(post_r3[-1], math.sqrt(3.0), rel_tol=1e-12)
    assert math.isclose(post_den3[0], (1.0 + 0.6 / 0.2) ** 2, rel_tol=1e-12)

    with pytest.raises(ValueError):
        analytical.noh_analytical_density(0.5, dim=1)


def test_stromgren_and_iliev1():
    rs = analytical.stromgren_radius(5.0e48, 1.0e-3)
    # Standard Iliev Test 1 Stromgren radius ~ 5.38 kpc
    rs_kpc = rs / analytical.KPC_CM
    assert 5.3 < rs_kpc < 5.5

    assert analytical.iliev1_analytical_radius(0.0) == 0.0
    t_long = 100.0 / (analytical.ALPHA_B_HII * 1.0e-3)
    assert math.isclose(analytical.iliev1_analytical_radius(t_long), rs, rel_tol=1e-12)


def test_shapiro_giroux_analytical_limits():
    h0 = 0.7 * 100.0 * 1e5 / analytical.MPC_CM
    rho = 1.0e-27
    t0 = 1.0e16
    # At z == z0 (aval == 1.0), r_I == 0
    r0, v0 = analytical.shapiro_giroux_analytical(
        q0=0.05, nph=5.0e48, z0=10.0, z=10.0, rho_cgs=rho, t0_cgs=t0, h0_cgs=h0, inodes=1001
    )
    assert r0 == 0.0
    assert v0 == 0.0

    # At z < z0 (aval > 1.0), 0 < rI/rS < 1
    r1, _v1 = analytical.shapiro_giroux_analytical(
        q0=0.05, nph=5.0e48, z0=10.0, z=5.0, rho_cgs=rho, t0_cgs=t0, h0_cgs=h0, inodes=10001
    )
    assert 0.0 < r1 < 1.0


def test_streaming_radiation_collapse_and_step():
    # X-dominant 3D array (16, 2, 2)
    arr_x = np.arange(16, dtype=float)[:, None, None] * np.ones((1, 2, 2))
    assert np.allclose(analytical.collapse_3d_to_1d_stream(arr_x), np.arange(16))

    # Y-dominant 3D array (2, 16, 2)
    arr_y = np.arange(16, dtype=float)[None, :, None] * np.ones((2, 1, 2))
    assert np.allclose(analytical.collapse_3d_to_1d_stream(arr_y), np.arange(16))

    # Z-dominant 3D array (2, 2, 16)
    arr_z = np.arange(16, dtype=float)[None, None, :] * np.ones((2, 2, 1))
    assert np.allclose(analytical.collapse_3d_to_1d_stream(arr_z), np.arange(16))

    x = np.linspace(0.0, 1.0, 11)
    # Forward front at step 3/10 -> x < 0.3
    fwd = analytical.streaming_radiation_analytical(x, step_index=3, n_steps=10, direction=+1)
    assert np.array_equal(fwd, np.where(x < 0.3, 1.0, 0.0))
    # Backward front at step 3/10 -> x > 0.7
    bwd = analytical.streaming_radiation_analytical(x, step_index=3, n_steps=10, direction=-1)
    assert np.array_equal(bwd, np.where(x > 0.7, 1.0, 0.0))


def test_turner_stone_ode_equilibrium():
    # At T_gas == T_rad = (E / a_rad)^(1/4), RHS de/dt should vanish
    a_rad = 4.0 * analytical.STEFAN_BOLTZMANN_CGS / analytical.CLIGHT_CGS
    t_eq = (1.0e12 / a_rad) ** 0.25
    e_eq = t_eq * analytical.KBOLTZ_CGS / ((5.0 / 3.0 - 1.0) * 0.6 * analytical.PROTON_MASS_CGS)
    rhs = analytical.turner_stone_ode_rhs(e_eq, 0.0)
    assert abs(rhs) < 1e-3 * abs(analytical.CLIGHT_CGS * 4.0e-8 * 1.0e12 / 1.0e-7)


def test_radiating_shock_table_shapes():
    tbl = analytical.RADIATING_SHOCK_EXACT
    assert tbl["xi"].shape == (28,)
    assert tbl["di"].shape == (28,)
    assert tbl["egasi"].shape == (28,)
    assert tbl["eradi"].shape == (28,)
    assert tbl["x_ex"].shape == (32,)


# ---------------------------------------------------------------------------
# loaders.py unit tests
# ---------------------------------------------------------------------------


def test_parse_enzo_param_file(tmp_path):
    pfile = tmp_path / "data0000"
    pfile.write_text(
        "# comment\n"
        "InitialTime = 0.125\n"
        "DomainLeftEdge = 0.0 0.0 0.0\n"
        "DomainRightEdge = 1.0 2.0 3.0\n"
        "DataDumpName = data\n"
    )
    params = loaders.parse_enzo_param_file(
        str(pfile), vector_keys=("DomainLeftEdge", "DomainRightEdge")
    )
    assert params["InitialTime"] == 0.125
    assert params["DomainLeftEdge"] == [0.0, 0.0, 0.0]
    assert params["DomainRightEdge"] == [1.0, 2.0, 3.0]
    assert params["DataDumpName"] == "data"


def test_load_hdf5_grid_field(tmp_path):
    import h5py

    hfile = tmp_path / "data0000.cpu0000"
    expected = np.arange(8, dtype=float).reshape(2, 2, 2)
    with h5py.File(hfile, "w") as fh:
        grp = fh.create_group("Grid00000001")
        grp.create_dataset("Grey_Radiation_Energy", data=expected)

    loaded = loaders.load_hdf5_grid_field(str(hfile), "Grey_Radiation_Energy")
    assert np.array_equal(loaded, expected)


# ---------------------------------------------------------------------------
# factories.py answer-key & nose discovery preservation tests
# ---------------------------------------------------------------------------


def test_factory_answer_keys_and_nose_binding():
    from nose.loader import TestLoader

    fake_file = "/tmp/fake/MHD2DRotorTest/MHD2DRotorTest__test_rotor.py"
    mod_name = "MHD2DRotorTest__test_rotor"
    cls, fn = factories.make_slice_frb_image_test(
        fake_file,
        fields=("Density", "Bx", "pressure"),
        type_name="mhd_rotor_image",
        func_name="test_rotor",
        class_name="TestRotorImage",
        module_name=mod_name,
    )
    assert cls.__name__ == "TestRotorImage"
    assert cls.__module__ == mod_name
    assert cls._type_name == "mhd_rotor_image"
    assert cls._attrs == ("field",)
    assert fn.__name__ == "test_rotor"
    assert fn.__module__ == mod_name

    # Verify exact yt AnswerTestingTest.description format
    class _DummyDS:
        def __str__(self):
            return "data0001"

    inst = cls(_DummyDS(), "Density")
    assert inst.description == "mhd_rotor_image_data0001_all_Density"

    # Verify nose TestLoader discovers the factory-bound generator test cleanly
    mod = types.ModuleType(mod_name)
    mod.TestRotorImage = cls
    mod.test_rotor = fn
    sys.modules[mod_name] = mod
    try:
        suite = TestLoader().loadTestsFromModule(mod)
        discovered = list(suite)
        names = [repr(item) for item in discovered]
        assert any("context=test_rotor" in n for n in names)
        assert not any("Failure" in n for n in names)
    finally:
        sys.modules.pop(mod_name, None)


def test_noh_factory_keys():
    fake_file = "/tmp/fake/NohProblem3D/NohProblem3D__test_noh3d.py"
    img_cls, rad_cls, fn = factories.make_noh_tests(
        fake_file, dim=3, type_prefix="noh3d", resolution=(100, 100), module_name="noh3d_mod"
    )
    assert img_cls._type_name == "noh3d_image"
    assert rad_cls._type_name == "noh3d_radial"
    assert fn.__name__ == "test_noh3d"
    assert fn.__module__ == "noh3d_mod"


def test_cosmology_sim_suite_factory_exports():
    fake_file = "/tmp/fake/amr_cosmology/test_amr_cosmology.py"
    full = factories.make_cosmology_sim_suite(
        fake_file, include_baryons=True, max_density_dump="RD0009/RD0009", module_name="cosmo_mod"
    )
    assert set(full.keys()) == {
        "test_hmf",
        "test_max_density_halo_quantities",
        "test_dark_matter_mass",
        "test_individual_baryon_mass",
        "test_total_baryon_mass",
        "test_output_number",
        "test_phase",
    }
    dm_only = factories.make_cosmology_sim_suite(
        "/tmp/fake/dm_only/test_dm_only.py", include_baryons=False, module_name="dm_mod"
    )
    assert set(dm_only.keys()) == {"test_hmf", "test_dark_matter_mass", "test_output_number"}


def test_riemann2d_four_rarefaction_profile_and_verifier():
    gamma = 1.4
    t = 0.2
    x = np.linspace(0.005, 0.995, 200)
    prof = analytical.riemann2d_four_rarefaction_edge_profile(x, t, gamma=gamma, x0=0.5)

    # Constant isentropic invariant P / rho^gamma == 1.0 everywhere.
    isentropic = prof["Pressure"] / (prof["Density"] ** gamma)
    assert np.allclose(isentropic, 1.0, rtol=1e-12, atol=1e-12)

    # Continuity across rarefaction tail and head.
    rho2 = (0.4) ** (1.0 / gamma)
    c1 = math.sqrt(gamma)
    c2 = math.sqrt(gamma * 0.4 / rho2)
    u2 = -2.0 / (gamma - 1.0) * (c1 - c2)
    x_tail = 0.5 + t * (u2 + c2)
    x_head = 0.5 + t * c1
    pts = np.array([x_tail - 1e-6, x_tail + 1e-6, x_head - 1e-6, x_head + 1e-6])
    edge = analytical.riemann2d_four_rarefaction_edge_profile(pts, t, gamma=gamma, x0=0.5)
    assert math.isclose(edge["Density"][0], edge["Density"][1], rel_tol=1e-5)
    assert math.isclose(edge["Density"][2], edge["Density"][3], rel_tol=1e-5)
    assert math.isclose(edge["velocity_parallel"][0], edge["velocity_parallel"][1], abs_tol=1e-5)
    assert math.isclose(edge["velocity_parallel"][2], edge["velocity_parallel"][3], abs_tol=1e-5)

    # Build a synthetic symmetric 2D field whose upper/right edges match the exact profile.
    nx = 80
    coord = (np.arange(nx, dtype=float) + 0.5) / nx
    exact = analytical.riemann2d_four_rarefaction_edge_profile(coord, t, gamma=gamma, x0=0.5)
    rho_2d = np.minimum.outer(exact["Density"], exact["Density"])
    p_2d = np.minimum.outer(exact["Pressure"], exact["Pressure"])
    vx_2d = np.broadcast_to(exact["velocity_parallel"][:, None], (nx, nx)).copy()
    vy_2d = vx_2d.T.copy()
    metrics = analytical.verify_riemann2d_four_rarefaction_fields(
        rho_2d, vx_2d, vy_2d, p_2d, coord, coord, t, gamma=gamma
    )
    assert metrics["sym_rho"] == 0.0
    assert metrics["l1_rho"] < 1e-12

    # Asymmetry must fail verification.
    rho_bad = rho_2d.copy()
    rho_bad[10, 20] += 0.1
    with pytest.raises(AssertionError):
        analytical.verify_riemann2d_four_rarefaction_fields(
            rho_bad, vx_2d, vy_2d, p_2d, coord, coord, t, gamma=gamma
        )
