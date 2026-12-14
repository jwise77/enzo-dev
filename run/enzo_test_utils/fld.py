"""Shared verification and plotting drivers for run/RadiationTransportFLD/."""

import math
import os
import numpy as np

from .analytical import (
    ALPHA_B_HII,
    MYR_S,
    PROTON_MASS_CGS,
    RADIATING_SHOCK_EXACT,
    collapse_3d_to_1d_stream,
    iliev1_analytical_radius,
    shapiro_giroux_analytical,
    streaming_radiation_analytical,
    stromgren_radius,
    turner_stone_reference_solution,
)
from .loaders import load_hdf5_grid_field, parse_enzo_param_file


def _register_fld_yt_fields(include_temp=False, convert_loge=False, energy_field="TotalEnergy"):
    """Register standard FLD derived fields on yt."""
    import yt

    def _xhi(field, data):
        return data[("enzo", "HI_Density")] / data[("enzo", "Density")]

    def _xhii(field, data):
        return data[("enzo", "HII_Density")] / data[("enzo", "Density")]

    def _loge(field, data):
        val = data[("enzo", "Grey_Radiation_Energy")]
        if convert_loge:
            return val.in_units("erg/cm**3")
        return val

    yt.add_field(
        ("gas", "xHI"),
        function=_xhi,
        sampling_type="cell",
        units="",
        display_name=r"Neutral\; Fraction",
        take_log=True,
        force_override=True,
    )
    yt.add_field(
        ("gas", "xHII"),
        function=_xhii,
        sampling_type="cell",
        units="",
        display_name=r"Ionized\; Fraction",
        take_log=True,
        force_override=True,
    )
    yt.add_field(
        ("gas", "logE"),
        function=_loge,
        sampling_type="cell",
        units="erg/cm**3" if convert_loge else "",
        display_name=r"Radiation\; Energy\; Density",
        take_log=True,
        force_override=True,
    )
    if include_temp:

        def _logt(field, data):
            gamma = 5.0 / 3.0
            tmp = (
                data[("enzo", energy_field)]
                * data[("enzo", "Density")]
                / (2.0 * data[("enzo", "Density")] - data[("enzo", "HI_Density")])
            )
            return ((gamma - 1.0) * PROTON_MASS_CGS / 1.3806504e-16) * tmp

        yt.add_field(
            ("gas", "logT"),
            function=_logt,
            sampling_type="cell",
            units="K",
            display_name="Temperature",
            take_log=True,
            force_override=True,
        )


def _load_cosmo_params_h5(pfile):
    """Read cosmological FLD parameters and .rtmodule units from text files."""
    p = parse_enzo_param_file(pfile)
    rt = parse_enzo_param_file(pfile + ".rtmodule")
    z0 = p["CosmologyInitialRedshift"]
    z = p["CosmologyCurrentRedshift"]
    d_unit = rt["DensityUnits"]
    t_unit = rt["TimeUnits"]
    l_unit = rt["LengthUnits"]
    t0 = p["InitialTime"] * t_unit
    h0 = p["CosmologyHubbleConstantNow"] * 100.0 * 1e5 / 3.0857e24
    return z0, z, l_unit, t0, h0, d_unit, t_unit, l_unit


def _compute_spherical_octant_factor(ds):
    """Return 8 for octant-corner sources or 1 for centered sources."""
    le = ds.domain_left_edge.v
    re = ds.domain_right_edge.v
    return float(
        (2.0 ** (le[0] / re[0] + 1.0))
        * (2.0 ** (le[1] / re[1] + 1.0))
        * (2.0 ** (le[2] / re[2] + 1.0))
    )


# ---------------------------------------------------------------------------
# 1. Shapiro & Giroux Cosmological Ionization (25 scripts unified!)
# ---------------------------------------------------------------------------


def run_shapiro_giroux(
    q0=0.05,
    te=20,
    tol=0.01,
    backend="yt",
    make_plots=False,
    pictype="png",
    nph=5.0e48,
    alpha2=ALPHA_B_HII,
    plot_steps=(1, 5, 10),
):
    """Run Shapiro & Giroux cosmological HII region check and/or plotting suite."""
    rdata = np.zeros((6, te + 1), dtype=float)
    z0_init = None
    t0_cgs_init = None
    h0_cgs_init = None
    rho0_cgs_init = None
    ti = zi = rsi = 0.0

    if backend == "yt":
        import yt
        from yt.config import ytcfg

        ytcfg["yt", "loglevel"] = "50"
        _register_fld_yt_fields(include_temp=False, convert_loge=False)

    for tstep in range(te + 1):
        pfile = f"DD{tstep:04d}/data{tstep:04d}"
        if backend == "h5py":
            z0, z, x_r, t_val, h0_cgs, d_unit, t_unit, l_unit = _load_cosmo_params_h5(pfile)
            hfile = pfile + ".cpu0000"
            eg = load_hdf5_grid_field(hfile, "Grey_Radiation_Energy") + 1.0e-30
            hi = load_hdf5_grid_field(hfile, "HI_Density") + 1.0e-10
            hii = load_hdf5_grid_field(hfile, "HII_Density") + 1.0e-10
            rho = load_hdf5_grid_field(hfile, "Density")
            x_hi = hi / rho
            x_hii = hii / rho
            eg = eg * (d_unit * l_unit * l_unit / (t_unit * t_unit))
            rho_cgs = float(rho[0, 0, 0]) * d_unit
            nh = rho_cgs / PROTON_MASS_CGS
            nx, ny, nz = eg.shape
            dv = (x_r**3) / (nx * ny * nz)
            hii_vol = float(np.sum(x_hii)) * dv * 8.0
            rloc = (3.0 / 4.0 * hii_vol / math.pi) ** (1.0 / 3.0)
            if tstep == 0:
                z0_init = z0
                t0_cgs_init = t_val
                h0_cgs_init = h0_cgs
                rho0_cgs_init = rho_cgs
        else:
            import yt

            ds = yt.load(pfile)
            x_r = float(ds.domain_right_edge[0].in_units("cm").v)
            z0 = float(ds.parameters["CosmologyInitialRedshift"])
            z = float(ds.parameters["CosmologyCurrentRedshift"])
            t_val = float(ds.parameters["InitialTime"])
            sph = ds.sphere([0.0, 0.0, 0.0], 0.1)
            rho_cgs = float(sph[("enzo", "Density")].in_units("g/cm**3").max().v)
            nh = rho_cgs / PROTON_MASS_CGS
            spherical = _compute_spherical_octant_factor(ds)
            sp = ds.sphere([0.0, 0.0, 0.0], 1.0)
            hii_vol = (
                float(np.sum(sp[("gas", "xHII")].v * sp[("index", "cell_volume")].in_units("cm**3").v))
                * spherical
            )
            rloc = (3.0 / 4.0 * hii_vol / math.pi) ** (1.0 / 3.0)
            if tstep == 0:
                z0_init = z0
                h0_cgs_init = float(ds.parameters["CosmologyHubbleConstantNow"]) * 100.0 * 1e5 / 3.0857e24
                t_unit_init = 2.519445e17 / (
                    math.sqrt(ds.parameters["CosmologyOmegaMatterNow"])
                    * ds.parameters["CosmologyHubbleConstantNow"]
                    * (1.0 + z0) ** 1.5
                )
                t0_cgs_init = t_val * t_unit_init
                rho0_cgs_init = rho_cgs

        rs = stromgren_radius(nph, nh, alpha2=alpha2)
        if tstep == 0:
            ti, zi, rsi = t_val, z, rs

        ranal, vanal = shapiro_giroux_analytical(
            q0=q0,
            nph=nph,
            z0=z0_init,
            z=z,
            rho_cgs=rho0_cgs_init,
            t0_cgs=t0_cgs_init,
            h0_cgs=h0_cgs_init,
            alpha2=alpha2,
        )
        rdata[:, tstep] = [rloc, rs, z, t_val, ranal, vanal]

        if make_plots and tstep in plot_steps:
            import matplotlib.pyplot as plt

            ext = pictype if pictype.startswith(".") else "." + pictype
            tout = f"{tstep:02d}"
            if backend == "h5py":
                for data_2d, title_str, prefix in (
                    (np.log10(x_hi[:, :, 0]), f"log HI fraction, z = {z!r}", "HIcontour_"),
                    (np.log10(eg[:, :, 0]), f"log radiation density, z = {z!r}", "Econtour_"),
                ):
                    plt.figure()
                    im = plt.imshow(data_2d, extent=(0.0, 1.0, 0.0, 1.0), origin="lower")
                    plt.colorbar(im)
                    plt.title(title_str)
                    plt.savefig(prefix + tout + ext)
                    plt.close()

                n_radii = (nx * 3) // 2
                h_radii = np.linspace(0.0, math.sqrt(3.0), n_radii)
                ii, jj, kk = np.meshgrid(
                    (np.arange(nx) + 0.5) / nx,
                    (np.arange(ny) + 0.5) / ny,
                    (np.arange(nz) + 0.5) / nz,
                    indexing="ij",
                )
                rad_idx = np.clip(
                    np.floor(np.sqrt(ii**2 + jj**2 + kk**2) / math.sqrt(3.0) * n_radii).astype(int),
                    0,
                    n_radii - 1,
                )
                h_count = np.bincount(rad_idx.ravel(), minlength=n_radii) + 1.0e-16
                hi_prof = np.log10(
                    np.bincount(rad_idx.ravel(), weights=x_hi.ravel(), minlength=n_radii) / h_count
                )
                hii_prof = np.log10(
                    np.bincount(rad_idx.ravel(), weights=x_hii.ravel(), minlength=n_radii) / h_count
                )
                plt.figure()
                plt.plot(h_radii, hi_prof, "b-", h_radii, hii_prof, "r--")
                plt.grid()
                plt.xlabel(r"$r/L_{box}$")
                plt.ylabel("log(xHI), log(xHII)")
                plt.title(f"HI, HII Profiles, z = {z!r}")
                plt.legend(("xHI", "xHII"))
                plt.axis([0.0, 1.2, -7.0, 1.0])
                plt.savefig(f"profiles_{tout}{ext}")
                plt.close()
            else:
                import yt

                xc = 0.5 * (ds.domain_left_edge[0].v + ds.domain_right_edge[0].v)
                yc = 0.5 * (ds.domain_left_edge[1].v + ds.domain_right_edge[1].v)
                for field_name, title_str, out_name in (
                    (("gas", "xHI"), f"HI fraction, tstep = {tout}", f"HIcontour_{tout}{ext}"),
                    (("gas", "xHII"), f"HII fraction, tstep = {tout}", f"HIIcontour_{tout}{ext}"),
                    (("gas", "logE"), f"radiation density, tstep = {tout}", f"Econtour_{tout}{ext}"),
                ):
                    slc = yt.SlicePlot(ds, "z", field_name, center=[xc, yc, 0.0])
                    slc.annotate_title(title_str)
                    slc.save(out_name)

                rays = np.array(
                    ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)),
                    dtype=float,
                )
                rvals = np.linspace(0.0, x_r / rsi, 200)
                hi_profile = np.zeros_like(rvals)
                hii_profile = np.zeros_like(rvals)
                for rvec in rays:
                    rvec = rvec / np.linalg.norm(rvec)
                    ray = ds.ray([0.0, 0.0, 0.0], rvec)
                    rad = np.sqrt(
                        ray[("index", "x")].v ** 2
                        + ray[("index", "y")].v ** 2
                        + ray[("index", "z")].v ** 2
                    )
                    order = np.argsort(rad)
                    hi_profile += np.interp(rvals, rad[order], np.log10(ray[("gas", "xHI")].v[order]))
                    hii_profile += np.interp(
                        rvals, rad[order], np.log10(ray[("gas", "xHII")].v[order])
                    )
                hi_profile /= len(rays)
                hii_profile /= len(rays)
                plt.figure()
                plt.plot(rvals, hi_profile, "b-", rvals, hii_profile, "r--")
                plt.grid()
                plt.xlabel(r"$r/L_{box}$")
                plt.ylabel("log(xHI), log(xHII)")
                plt.title(f"HI, HII Profiles, z = {z!r}")
                plt.legend(("xHI", "xHII"), loc="lower right")
                plt.axis([0.0, 1.2, -7.0, 1.0])
                plt.savefig(f"profiles_{tout}{ext}")
                plt.close()

    r_ratio = rdata[0] / rdata[1]
    ranal_ratio = rdata[4]

    if make_plots:
        import matplotlib.pyplot as plt

        ext = pictype if pictype.startswith(".") else "." + pictype
        z_ratio = (1.0 + rdata[2]) / (1.0 + zi)
        plt.figure()
        plt.plot(-np.log10(z_ratio), r_ratio, "b-", -np.log10(z_ratio), ranal_ratio, "r--")
        plt.xlabel(r"$-log[(1+z)/(1+z_i)]$")
        plt.ylabel(r"$r_I/r_S$")
        plt.title(f"r_i(t)/r_s(t) vs redshift, q_0 = {q0!r}")
        plt.legend(("computed", "analytical"), loc=4)
        plt.grid()
        plt.axis([0.0, 3.0, 0.0, 1.0])
        plt.savefig(f"radius{ext}")
        plt.close()

        if backend == "h5py":
            v_ratio = (
                (rdata[0, 2 : te + 1] - rdata[0, 1:te])
                / (rdata[3, 2 : te + 1] - rdata[3, 1:te])
                / (rsi / ti)
            )
            vanal_ratio = 0.5 * (rdata[5, 2 : te + 1] + rdata[5, 1:te])
            z_ratio2 = (1.0 + rdata[2, 2 : te + 1]) / (1.0 + zi)
            plt.figure()
            plt.plot(
                -np.log10(z_ratio2), np.log10(v_ratio), "b-",
                -np.log10(z_ratio2), np.log10(vanal_ratio), "r--",
            )
            plt.xlabel(r"$-log[(1+z)/(1+z_i)]$")
            plt.ylabel(r"$log[v/(r_{s,i}/t_i)]$")
            plt.title(f"v_pec(t)/(r_s,i/t_i) vs redshift, q_0 = {q0!r}")
            plt.legend(("computed", "analytical"))
            plt.grid()
            plt.axis([0.0, 3.0, -0.5, 1.0])
            plt.savefig(f"velocity{ext}")
            plt.close()
        return rdata

    r_err = (r_ratio - ranal_ratio) / (ranal_ratio + r_ratio + 0.1)
    err_norm = float(np.sqrt(np.sum(r_err * r_err) / te))
    if err_norm < tol:
        print("Error of ", err_norm, " is below tolerance ", tol)
        print("PASS")
    else:
        print("Error of ", err_norm, " is above tolerance ", tol)
        print("FAIL")
    return err_norm


# ---------------------------------------------------------------------------
# 2. Iliev et al. Tests 1 & 2 (RHIonization1 / RHIonization2 — 11 scripts unified!)
# ---------------------------------------------------------------------------


def run_iliev(
    test_num=1,
    te=50,
    tol=0.02,
    backend="yt",
    make_plots=False,
    pictype="png",
    nph=5.0e48,
    nh=1.0e-3,
    alpha2=ALPHA_B_HII,
    ref_file="r_sol.npy",
    energy_field="TotalEnergy",
):
    """Run Iliev et al. Test 1 (isothermal) or Test 2 (evolving T) check/plot suite."""
    trec = 1.0 / (alpha2 * nh)
    rs0 = stromgren_radius(nph, nh, alpha2=alpha2)
    rdata = np.zeros((4, te + 1), dtype=float)
    r_sol = np.load(ref_file) if test_num == 2 else None

    if backend == "yt":
        import yt
        from yt.config import ytcfg

        ytcfg["yt", "loglevel"] = "50"
        _register_fld_yt_fields(
            include_temp=(test_num == 2), convert_loge=True, energy_field=energy_field
        )

    plot_labels = {1: "010", 5: "050", 10: "100", 20: "200", 50: "500"}

    for tstep in range(te + 1):
        pfile = f"DD{tstep:04d}/data{tstep:04d}"
        if backend == "h5py":
            p = parse_enzo_param_file(pfile, vector_keys=("DomainLeftEdge", "DomainRightEdge"))
            d_unit = p["DensityUnits"]
            t_unit = p["TimeUnits"]
            l_unit = p["LengthUnits"]
            le = p["DomainLeftEdge"]
            re = p["DomainRightEdge"]
            vol = (re[0] - le[0]) * (re[1] - le[1]) * (re[2] - le[2]) * (l_unit**3)
            t_val = p["InitialTime"] * t_unit
            hfile = pfile + ".cpu0000"
            eg = (load_hdf5_grid_field(hfile, "Grey_Radiation_Energy") + 1.0e-30) * (
                d_unit * l_unit * l_unit / (t_unit * t_unit)
            )
            hi = load_hdf5_grid_field(hfile, "HI_Density")
            hii = load_hdf5_grid_field(hfile, "HII_Density")
            rho = load_hdf5_grid_field(hfile, "Density")
            x_hi = hi / rho
            x_hii = hii / rho
            nx, ny, nz = eg.shape
            dv = vol / (nx * ny * nz)
            hii_vol = float(np.sum(x_hii)) * dv * 8.0
            radius = (3.0 / 4.0 * hii_vol / math.pi) ** (1.0 / 3.0)
        else:
            import yt

            ds = yt.load(pfile)
            t_val = float(ds.current_time.in_units("s").v)
            spherical = _compute_spherical_octant_factor(ds)
            sp = ds.sphere([0.0, 0.0, 0.0], 1.0)
            hii_vol = (
                float(np.sum(sp[("gas", "xHII")].v * sp[("index", "cell_volume")].in_units("cm**3").v))
                * spherical
            )
            radius = (3.0 / 4.0 * hii_vol / math.pi) ** (1.0 / 3.0)

        ranal = float(iliev1_analytical_radius(t_val, nph=nph, nh=nh, alpha2=alpha2)) if test_num == 1 else float(r_sol[tstep])
        rdata[:, tstep] = [t_val / trec, radius, ranal, rs0]

        if make_plots and tstep in plot_labels:
            import matplotlib.pyplot as plt

            ext = pictype if pictype.startswith(".") else "." + pictype
            myr_lbl = plot_labels[tstep]
            if backend == "h5py":
                for data_2d, title_str, prefix in (
                    (np.log10(x_hi[:, :, 0] + 1e-30), f"log HI fraction, t = {myr_lbl} Myr", "HIcontour_"),
                    (np.log10(eg[:, :, 0]), f"log radiation density, t = {myr_lbl} Myr", "Econtour_"),
                ):
                    plt.figure()
                    im = plt.imshow(data_2d, extent=(0.0, 1.0, 0.0, 1.0), origin="lower")
                    plt.colorbar(im)
                    plt.title(title_str)
                    plt.savefig(f"{prefix}{myr_lbl}Myr{ext}")
                    plt.close()
            else:
                import yt

                xc = 0.5 * (ds.domain_left_edge[0].v + ds.domain_right_edge[0].v)
                yc = 0.5 * (ds.domain_left_edge[1].v + ds.domain_right_edge[1].v)
                slice_specs = [
                    (("gas", "xHI"), f"HI fraction, t = {myr_lbl} Myr", f"HIcontour_{myr_lbl}Myr{ext}"),
                    (("gas", "xHII"), f"HII fraction, t = {myr_lbl} Myr", f"HIIcontour_{myr_lbl}Myr{ext}"),
                    (("gas", "logE"), f"radiation density, t = {myr_lbl} Myr", f"Econtour_{myr_lbl}Myr{ext}"),
                ]
                if test_num == 2:
                    slice_specs.append(
                        (("gas", "logT"), f"Temperature, t = {myr_lbl} Myr", f"Tcontour_{myr_lbl}Myr{ext}")
                    )
                for field_name, title_str, out_name in slice_specs:
                    slc = yt.SlicePlot(ds, "z", field_name, center=[xc, yc, 0.0])
                    slc.annotate_title(title_str)
                    slc.save(out_name)

    if make_plots:
        import matplotlib.pyplot as plt

        ext = pictype if pictype.startswith(".") else "." + pictype
        plt.figure()
        plt.plot(rdata[0], rdata[1] / rs0, "b-", rdata[0], rdata[2] / rs0, "r--")
        plt.xlabel(r"$t/t_{rec}$")
        plt.ylabel(r"$r_I/r_S$")
        plt.title("Propagation of HII Region")
        plt.legend(("computed", "analytical"), loc=4)
        plt.grid()
        plt.axis([0.0, 4.5, 0.0, 1.1])
        plt.savefig(f"rad_vs_time{ext}")
        plt.close()

        times = 0.5 * (rdata[0, 1:te] + rdata[0, 2 : te + 1])
        dt_arr = rdata[0, 2 : te + 1] - rdata[0, 1:te]
        vel = (rdata[1, 2 : te + 1] - rdata[1, 1:te]) / dt_arr / rs0
        vel_anal = (rdata[2, 2 : te + 1] - rdata[2, 1:te]) / dt_arr / rs0
        plt.figure()
        plt.plot(times, vel, "b-", times, vel_anal, "r--")
        plt.xlabel(r"$t/t_{rec}$")
        plt.ylabel(r"$v_I/(r_S/t_{rec})$")
        plt.title("Velocity of HII Region")
        plt.legend(("computed", "analytical"))
        plt.grid()
        plt.axis([0.0, 4.5, -0.2, 1.2])
        plt.savefig(f"vel_vs_time{ext}")
        plt.close()
        return rdata

    if test_num == 1:
        r_err = (rdata[1, 1:] - rdata[2, 1:]) / rs0
    else:
        r_err = (rdata[1] - r_sol) / rs0
    err_norm = float(np.sqrt(np.sum(r_err * r_err) / te))
    if err_norm < tol:
        print("Error of ", err_norm, " is below tolerance ", tol)
        print("PASS")
    else:
        print("Error of ", err_norm, " is above tolerance ", tol)
        print("FAIL")
    return err_norm


# ---------------------------------------------------------------------------
# 3. Radiation Streaming 1D / 3D (16 scripts unified!)
# ---------------------------------------------------------------------------


def run_rstream_check(direction=1, tol=0.15, n_steps=10, is_1d=False):
    """Verify streaming radiation front against analytical step function."""
    failures = 0
    for step in range(1, n_steps + 1):
        hfile = f"DD{step:04d}/data{step:04d}.cpu0000"
        eg_raw = load_hdf5_grid_field(hfile, "Grey_Radiation_Energy")
        eg = eg_raw.ravel() if is_1d else collapse_3d_to_1d_stream(eg_raw)
        x = np.linspace(0.0, 1.0, eg.size)
        eg_anal = streaming_radiation_analytical(x, step, n_steps=n_steps, direction=direction)
        err_norm = float(np.sqrt(np.mean((eg - eg_anal) ** 2)))
        if err_norm > tol:
            failures += 1
            print(f"Error tolerance {tol} exceeded ({err_norm}), dataset {step}")
    if failures > 0:
        print(f"Error tolerance {tol} exceeded for {failures}/{n_steps} datasets")
        print("FAIL")
    else:
        print("PASS")
    return failures


def run_rstream_makeplots(pictype=".png", n_steps=10, is_1d=False):
    """Plot streaming radiation snapshots DD0001..DD0010."""
    import matplotlib.pyplot as plt

    styles = ["b-", "g-", "r-", "c-", "m-", "y-", "k-", "b--", "g--", "r--"]
    plt.figure()
    for step in range(1, n_steps + 1):
        hfile = f"DD{step:04d}/data{step:04d}.cpu0000"
        eg_raw = load_hdf5_grid_field(hfile, "Grey_Radiation_Energy")
        eg = eg_raw.ravel() if is_1d else collapse_3d_to_1d_stream(eg_raw)
        x = np.linspace(0.0, 1.0, eg.size)
        plt.plot(x, eg, styles[(step - 1) % len(styles)])
    plt.xlabel("x")
    plt.ylabel("E")
    plt.title("Streaming radiation history")
    ext = pictype if pictype.startswith(".") else "." + pictype
    plt.savefig("rad_snapshots" + ext)
    plt.close()


# ---------------------------------------------------------------------------
# 4. Turner & Stone Equilibration (7 scripts unified!)
# ---------------------------------------------------------------------------


def _load_turner_stone_series(nt=100, energy_field="TotalEnergy"):
    etot = np.empty(nt + 1, dtype=float)
    times = np.empty(nt + 1, dtype=float)
    for it in range(nt + 1):
        pfile = f"DD{it:04d}/data{it:04d}"
        hfile = pfile + ".cpu0000"
        p = parse_enzo_param_file(pfile)
        t_unit = p["TimeUnits"]
        l_unit = p["LengthUnits"]
        et3d = load_hdf5_grid_field(hfile, energy_field)
        etot[it] = float(np.mean(et3d)) * (l_unit * l_unit / (t_unit * t_unit))
        times[it] = p["InitialTime"] * t_unit
    return times, etot


def run_turner_stone_check(nt=100, tol=0.01, energy_field="TotalEnergy"):
    """Verify Turner & Stone radiation-matter equilibration against reference solution."""
    t_ref = np.load("times.npy")
    e_ref = np.load("e_sol.npy")
    times, etot = _load_turner_stone_series(nt=nt, energy_field=energy_field)
    e_sol = np.interp(times, t_ref, e_ref)
    e_err = (etot - e_sol) / e_sol
    err_norm = float(np.sqrt(np.sum(e_err * e_err) / nt))
    if err_norm < tol:
        print("Error of ", err_norm, " is below tolerance ", tol)
        print("PASS")
    else:
        print("Error of ", err_norm, " is above tolerance ", tol)
        print("FAIL")
    return err_norm


def run_turner_stone_makeplots(nt=100, pictype=".png", energy_field="TotalEnergy"):
    """Plot Turner & Stone equilibration history against ODE reference solution."""
    import matplotlib.pyplot as plt

    times, etot = _load_turner_stone_series(nt=nt, energy_field=energy_field)
    etrue = turner_stone_reference_solution(etot[0], times)
    plt.figure()
    plt.semilogy(times, etot, "r-", times, etrue, "b--")
    plt.xlabel("t")
    plt.ylabel("e")
    plt.title("Turner & Stone Equilibration History")
    plt.legend(("computed", "true"))
    plt.grid()
    ax = plt.axis()
    plt.axis([ax[0], ax[1], 10.0**13.2, 10.0**15.2])
    ext = pictype if pictype.startswith(".") else "." + pictype
    plt.savefig("equil_history" + ext)
    plt.close()


# ---------------------------------------------------------------------------
# 5. RadiatingShockLab 1D & 3D (5 scripts unified!)
# ---------------------------------------------------------------------------


def _load_rshock_snapshot(tdump=100, is_1d=False, energy_field="TotalEnergy"):
    pfile = f"DD{tdump:04d}/data{tdump:04d}"
    hfile = pfile + ".cpu0000"
    p = parse_enzo_param_file(pfile)
    d_unit = p["DensityUnits"]
    t_unit = p["TimeUnits"]
    l_unit = p["LengthUnits"]
    v_unit = l_unit / t_unit

    vx = load_hdf5_grid_field(hfile, "x-velocity") * v_unit
    eg = load_hdf5_grid_field(hfile, "Grey_Radiation_Energy") * (d_unit * v_unit * v_unit)
    etot = load_hdf5_grid_field(hfile, energy_field) * (v_unit * v_unit)
    if is_1d:
        ke = 0.5 * vx * vx
        return eg.ravel(), etot.ravel(), ke.ravel()
    vy = load_hdf5_grid_field(hfile, "y-velocity") * v_unit
    vz = load_hdf5_grid_field(hfile, "z-velocity") * v_unit
    ke = 0.5 * (vx * vx + vy * vy + vz * vz)
    return (
        collapse_3d_to_1d_stream(eg),
        collapse_3d_to_1d_stream(etot),
        collapse_3d_to_1d_stream(ke),
    )


def _compute_rshock_profiles(tdump=100, is_1d=False, energy_field="TotalEnergy"):
    kb_div_everg = 1.3806505 / 1.60217646 * 1.0e-4
    cv_rl = 2.218056e12
    cv = cv_rl * kb_div_everg
    gamma = 5.0 / 3.0
    length = 0.1
    v_inflow = 1.94744804e-2
    tstop = 1.73325
    machno = 2.0
    v_shock = machno * math.sqrt(gamma * (gamma - 1.0) * cv_rl * 121.6) * 1e-9

    r_e, t_e, k_e = _load_rshock_snapshot(tdump=tdump, is_1d=is_1d, energy_field=energy_field)
    i_e = t_e - k_e
    tgas = i_e * (kb_div_everg / 121.6 / cv)
    trad = (kb_div_everg / 121.6) * np.power(1.0e15 * r_e / 7.56, 0.25)

    n = t_e.size
    dx = length / n
    x = np.linspace(dx / 2.0, length - dx / 2.0, n)
    x_shock = length - v_shock * tstop
    x_cms = (x - v_inflow * tstop) - x_shock

    x_sol = RADIATING_SHOCK_EXACT["xi"] - 0.09
    tgas_sol = RADIATING_SHOCK_EXACT["egasi"] * (kb_div_everg / 121.6 / cv)
    trad_sol = (kb_div_everg / 121.6) * np.power(
        RADIATING_SHOCK_EXACT["eradi"] * (1.0e15 / 7.56), 0.25
    )
    return x_cms, tgas, trad, x_sol, tgas_sol, trad_sol


def run_rshock_check(tdump=100, tol=0.03, is_1d=False, energy_field="TotalEnergy"):
    """Verify RadiatingShockLab 1D/3D snapshot against Lowrie & Edwards (2008) exact curve."""
    x_cms, tgas, trad, x_sol, tgas_sol, trad_sol = _compute_rshock_profiles(
        tdump=tdump, is_1d=is_1d, energy_field=energy_field
    )
    tr_interp = np.interp(x_sol, x_cms, trad)
    tg_interp = np.interp(x_sol, x_cms, tgas)
    tr_err = (tr_interp - trad_sol) / (tr_interp + trad_sol)
    tg_err = (tg_interp - tgas_sol) / (tg_interp + tgas_sol)
    tr_err_norm = float(np.sqrt(np.mean(tr_err * tr_err)))
    tg_err_norm = float(np.sqrt(np.mean(tg_err * tg_err)))
    if tr_err_norm < tol and tg_err_norm < tol:
        print("Errors of ", tr_err_norm, " and ", tg_err_norm, " are below tolerance ", tol)
        print("PASS")
    else:
        print("Errors of ", tr_err_norm, " and ", tg_err_norm, " are above tolerance ", tol)
        print("FAIL")
    return tr_err_norm, tg_err_norm


def run_rshock_makeplots(tdump=100, is_1d=False, energy_field="TotalEnergy", pictype=".png"):
    """Plot RadiatingShockLab 1D/3D gas & radiation temperatures vs exact solution."""
    import matplotlib.pyplot as plt

    x_cms, tgas, trad, x_sol, tgas_sol, trad_sol = _compute_rshock_profiles(
        tdump=tdump, is_1d=is_1d, energy_field=energy_field
    )
    ext = pictype if pictype.startswith(".") else "." + pictype
    plt.figure()
    plt.plot(x_cms, tgas, "b-", x_sol, tgas_sol, "r--")
    plt.plot(x_cms, trad, "g-", x_sol, trad_sol, "k:")
    plt.xlabel("x (cm)")
    plt.ylabel("T / 121.6 eV")
    plt.legend(("T_gas (Enzo)", "T_gas (Exact)", "T_rad (Enzo)", "T_rad (Exact)"))
    plt.xlim(-0.01, 0.01)
    plt.grid()
    plt.savefig(f"rshock_temps{ext}")
    plt.close()


# ---------------------------------------------------------------------------
# 6. CosmologyFLD_RT movie frame generator (5 scripts unified!)
# ---------------------------------------------------------------------------


def run_cosmology_fld_movie(
    field,
    colorbar_label,
    clim,
    min_output=273,
    max_output=273,
    skip=1,
    res=64,
    weight_field=None,
    derived_field_fn=None,
    frame_name=None,
):
    """Generate 2D log10 projection movie frames for CosmologyFLD_RT."""
    import matplotlib.pyplot as plt
    import yt

    if derived_field_fn is not None:
        yt.add_field(
            ("gas", field),
            function=derived_field_fn,
            sampling_type="cell",
            units="",
            force_override=True,
        )

    out_prefix = frame_name or field
    os.makedirs("frames", exist_ok=True)
    for i in range(min_output, max_output + 1, skip):
        plt.clf()
        ds = yt.load(f"DD{i:04d}/DD{i:04d}")
        wf = field if weight_field is None else weight_field
        proj = ds.proj(field, 0, weight_field=wf)
        frb = proj.to_frb((1.0, "unitary"), res)
        z = ds.current_redshift
        yr = float(ds.current_time.in_units("yr").v)
        plt.imshow(np.log10(frb[field].v), interpolation="nearest", origin="lower")
        plt.clim(*clim)
        plt.title(f"z = {z:2.2f}, t = {yr:2.2e} yr")
        plt.colorbar().set_label(colorbar_label)
        plt.savefig(f"frames/movie{out_prefix}_{i:04d}.png")
