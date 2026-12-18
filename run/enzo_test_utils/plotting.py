"""Shared plotting and diagnostic helpers for Enzo run/ test problems."""

import math
import numpy as np

from .analytical import (
    compute_shock_tube_error_norms,
    load_exact_shock_tube,
    noh_analytical_density,
)


# ---------------------------------------------------------------------------
# Cooling rate plots (CoolingTest_Cloudy, CoolingTest_Grackle, CoolingTest_JHW)
# ---------------------------------------------------------------------------


def plot_cooling_curve_suite(
    label_prefix,
    input_file="DD0001/DD0001",
    coordinates=((1, 4),),
    sort_by_temperature=False,
    output_file="cooling_rates.png",
):
    """Plot Enzo cooling rates against Black (1981) and Sarazin & White (1987)."""
    import yt
    from matplotlib import pyplot

    ds = yt.load(input_file)
    grid = ds.index.grids[0]

    density = grid[("enzo", "Density")]
    if ds.parameters.get("MultiSpecies", 0) == 0:
        h_mass_dens = 0.76 * density
    else:
        ms = ds.parameters["MultiSpecies"]
        h_mass_dens = grid[("enzo", "HI_Density")] + grid[("enzo", "HII_Density")]
        if ms > 1:
            h_mass_dens = (
                h_mass_dens
                + grid[("enzo", "HM_Density")]
                + grid[("enzo", "H2I_Density")]
                + grid[("enzo", "H2II_Density")]
            )
        if ms > 2:
            h_mass_dens = h_mass_dens + grid[("enzo", "HDI_Density")] / 3.0
    n_h = h_mass_dens.to("g/cm**3").v / 1.67e-24
    cooling = (
        grid[("enzo", "GasEnergy")].v * density.v / grid[("enzo", "Cooling_Time")].v / (n_h**2)
    )
    temperature = grid[("enzo", "Temperature")].v

    pyplot.clf()
    axes = pyplot.axes()
    axes.set_xlabel("T [K]")
    axes.set_ylabel(r"$\Lambda/n_{H}^{2}$ [erg s$^{-1}$ cm$^{3}$]")

    for coord in coordinates:
        t_vals = temperature[coord]
        c_vals = cooling[coord]
        if sort_by_temperature:
            order = np.argsort(t_vals)
            t_vals = t_vals[order]
            c_vals = c_vals[order]
        axes.loglog(t_vals, c_vals, label=rf"{label_prefix}, Z = Z$_\odot$")

    t_hhe, c_hhe = [], []
    with open("primordial_cie.dat", "r") as fh:
        for line in fh:
            if not line.startswith("#") and len(line.strip()) > 0:
                cols = line.split()
                t_hhe.append(float(cols[0]))
                c_hhe.append(float(cols[1]))
    axes.loglog(np.power(10.0, t_hhe), np.power(10.0, c_hhe), label="H/He (Black 1981)")

    t_sz, c1_sz = [], []
    with open("cool_rates.in", "r") as fh:
        for line in fh:
            if not line.startswith("#") and len(line.strip()) > 0:
                cols = line.split()
                t_sz.append(float(cols[0]))
                c1_sz.append(float(cols[1]))
    axes.loglog(
        np.power(10.0, t_sz),
        np.power(10.0, c1_sz),
        label=r"Z = Z$_{\odot}$ (Sarazin & White 1987)",
    )

    axes.set_xlim(10, 1e8)
    axes.legend(prop={"size": 10}, loc="best")
    pyplot.savefig(output_file)


# ---------------------------------------------------------------------------
# Zeldovich Pancake 1D profile plots (Hydro + MHD variants)
# ---------------------------------------------------------------------------


def plot_zeldovich_pancake(
    output_file,
    dataset="DD0001/data0001",
    include_by=False,
    xlim=None,
    velocity_km_s=True,
):
    """Plot 1D ray profiles of Density, Temperature, Velocity (and optional By)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import yt

    ds = yt.load(dataset)
    ray = ds.ortho_ray(0, (0, 0))
    x = ray[("index", "x")]
    nrows = 4 if include_by else 3

    plt.clf()
    ax1 = plt.subplot(nrows, 1, 1)
    ax1.semilogy(x, ray[("enzo", "Density")], c="k", ls="-", marker=".", ms=5)
    ax1.set_ylabel(r"Density" if include_by else r"Density (cm$^{-3}$)")
    if xlim is not None:
        ax1.set_xlim(*xlim)

    ax2 = plt.subplot(nrows, 1, 2)
    ax2.semilogy(x, ray[("gas", "temperature")], c="k", ls="-", marker=".", ms=5)
    ax2.set_ylabel("Temperature" if include_by else "Temperature (K)")
    if xlim is not None:
        ax2.set_xlim(*xlim)

    ax3 = plt.subplot(nrows, 1, 3)
    vel = ray[("enzo", "x-velocity")]
    if velocity_km_s:
        ax3.plot(x, 1e-5 * vel, c="k", ls="-", marker=".", ms=5)
        ax3.set_ylabel("Velocity (km/s)")
    else:
        ax3.plot(x, vel, c="k", ls="-", marker=".", ms=5)
        ax3.set_ylabel("Velocity")
    ax3.set_xlabel("x")
    if xlim is not None:
        ax3.set_xlim(*xlim)

    if include_by:
        ax4 = plt.subplot(nrows, 1, 4)
        ax4.semilogy(x, ray[("enzo", "By")], c="k", ls="-", marker=".", ms=5)
        ax4.set_ylabel("By")
        ax4.set_xlabel("x")
        if xlim is not None:
            ax4.set_xlim(*xlim)

    plt.savefig(output_file)


# ---------------------------------------------------------------------------
# 1D Shock Tube 4-panel comparison plots (Sod + Toro 1..7 + AMR)
# ---------------------------------------------------------------------------


def _format_error_label(norm_val, maxnorm_val):
    """Format L1 and L_inf error strings for shock-tube panels."""
    lines = []
    for symbol, val in ((r"\Vert E\Vert_1", norm_val), (r"\Vert E\Vert_\infty", maxnorm_val)):
        vexp = 0 if val == 0 else int(math.floor(math.log10(abs(val))))
        vmant = val / (10.0**vexp)
        if vexp != 0:
            lines.append(rf"${symbol} = {vmant:4.2f} \times 10^{{{vexp:2d}}}$")
        else:
            lines.append(rf"${symbol} = {vmant:4.2f}$")
    return "\n".join(lines)


def plot_shock_tube_comparison(
    problem_name,
    exact_solution_filename,
    panel_axes,
    error_positions,
    dumpid="0001",
    output_dir_base="DD",
    datafile_base="data",
):
    """Generate the standard 4-panel Sod/Toro exact-vs-simulation comparison figure."""
    import matplotlib.pyplot as plt
    import yt

    filename = f"./{output_dir_base}{dumpid}/{datafile_base}{dumpid}"
    print(f"Plotting output file {filename}\n")
    png_filename = f"./{problem_name}.png"

    ds = yt.load(filename)
    ray = ds.ortho_ray(0, [0.5, 0.5])
    order = np.argsort(ray[("index", "x")].v)

    x_arr = ray[("index", "x")].v[order]
    dx_arr = ray[("index", "dx")].v[order]
    dens = ray[("enzo", "Density")].v[order]
    velx = ray[("enzo", "x-velocity")].v[order]
    te = ray[("enzo", "TotalEnergy")].v[order]
    eint = te - 0.5 * velx * velx
    pres = (ds.parameters["Gamma"] - 1.0) * dens * eint

    sim_fields = {
        "Density": dens,
        "x-velocity": velx,
        "InternalEnergy": eint,
        "Pressure": pres,
    }
    fields = ("Density", "x-velocity", "InternalEnergy", "Pressure")
    exact = load_exact_shock_tube(exact_solution_filename)
    _ray_exact, norm, maxnorm = compute_shock_tube_error_norms(
        x_arr, dx_arr, sim_fields, exact, fields=fields
    )

    panel_specs = [
        ("Density", "Density", [0.09, 0.57, 0.38, 0.38]),
        ("x-velocity", "Velocity", [0.59, 0.57, 0.38, 0.38]),
        ("Pressure", "Pressure", [0.09, 0.07, 0.38, 0.38]),
        ("InternalEnergy", "Internal Energy", [0.59, 0.07, 0.38, 0.38]),
    ]

    plt.figure(1, figsize=(8, 7))
    plt.clf()
    for field, ylabel, rect in panel_specs:
        ax = plt.axes(rect)
        ax.axhline(0, color="k", linestyle="dotted")
        ax.plot(exact["x"], exact[field])
        ax.plot(x_arr, sim_fields[field], "ro", ms=4)
        ax.axis(panel_axes[field])
        ax.set_xlabel("Position")
        ax.set_ylabel(ylabel)
        xpos, ypos = error_positions[field]
        ax.text(xpos, ypos, _format_error_label(norm[field], maxnorm[field]), va="top")

    plt.savefig(png_filename)


# ---------------------------------------------------------------------------
# 2D / 3D Noh problem plotting script
# ---------------------------------------------------------------------------


def plot_noh_series(dim, prefix=None, n_dumps=7):
    """Plot radial density scatter + slice plots for NohProblem 2D/3D series."""
    import matplotlib.pyplot as plt
    import yt

    file_prefix = prefix or f"noh{dim}D_"
    z_max = 18.0 if dim == 2 else 67.0
    for dump in range(n_dumps):
        ds = yt.load(f"DD{dump:04d}/{file_prefix}{dump:04d}")
        dd = ds.all_data()
        t = ds.parameters["InitialTime"]
        x = dd[("index", "x")].v
        y = dd[("index", "y")].v
        if dim == 2:
            r = np.sqrt(x**2 + y**2)
            mask = x == y
        else:
            z = dd[("index", "z")].v
            r = np.sqrt(x**2 + y**2 + z**2)
            mask = (x == y) & (y == z)
        den = dd[("enzo", "Density")].v
        r_shock, inner_den, postshock_r, postshock_den = noh_analytical_density(t, dim)

        plt.plot(r, den, "b.", ms=4, alpha=0.2)
        plt.plot(r[mask], den[mask], "r.", ms=6, alpha=0.8)
        plt.plot(postshock_r, postshock_den, "k-")
        plt.legend(["Simulation All", "Simulation Diagonal", "Analytical"])
        plt.plot([0.0, r_shock], [inner_den, inner_den], "k-")
        plt.xlim(0.0, math.sqrt(float(dim)))
        plt.xlabel("r")
        plt.ylabel("Density")
        plt.savefig(f"{ds}_density.png")
        plt.clf()

        slc = yt.SlicePlot(ds, 2, ("enzo", "Density"), center=[0.5, 0.5, 0.0])
        slc.set_zlim(("enzo", "Density"), 1.0, z_max)
        slc.save()


# ---------------------------------------------------------------------------
# 1D multi-panel ray plotting (MHD_Metal_Advection_CT & _Dedner tube.py / plot.py)
# ---------------------------------------------------------------------------


def tube(
    ds_list,
    fields=None,
    times=None,
    points=((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
    width=2,
    filename="FILE.png",
    fig_args=None,
    plot_args=None,
    legend=False,
    renorm=False,
    offsets=None,
    axis=0,
    coord=(0.505, 0.505),
    debug=0,
    delta=False,
    labels=None,
    xlim=None,
):
    """Plot 1D ortho_ray profiles across ds_list for each field in fields."""
    import matplotlib.pyplot as plt

    fig_args = {} if fig_args is None else dict(fig_args)
    plot_args = {} if plot_args is None else dict(plot_args)
    if fields is None:
        fields = ["density"]

    fig = plt.figure(**fig_args)
    extra_for_legend = 1 if legend else 0
    n_rows = int(np.ceil((len(fields) + extra_for_legend) / float(width)))
    width = min(width, len(fields))
    ray_set = {}
    ax_list = []

    for i, field in enumerate(fields):
        if debug > 0:
            print(f"n_rows {n_rows} width {width} i {i + 1} field {field}")
        ax = fig.add_subplot(n_rows, width, i + 1)
        ax_list.append(ax)
        for counter, ds in enumerate(ds_list):
            if ds not in ray_set:
                ray_set[ds] = ds.ortho_ray(axis, coord)
            ray = ray_set[ds]
            axis_coord = ("x", "y", "z")[axis]
            t_arr = ray[("index", axis_coord)]
            order = np.argsort(t_arr)
            this_x = t_arr[order]
            this_y = np.array(ray[field][order])
            if renorm:
                this_y = this_y - np.mean(this_y)
            if offsets is not None:
                this_y = this_y * offsets[counter]
            if delta:
                if counter == 0:
                    y0 = this_y
                    continue
                this_y = this_y - y0
            kwargs = dict(plot_args)
            if labels is not None:
                kwargs["label"] = labels[counter]
            ax.plot(this_x, this_y, **kwargs)
        ax.set_ylabel(field)
        if xlim is not None:
            ax.set_xlim(xlim)
        if legend and i == len(fields) - 1:
            ax.legend(loc="best")

    fig.savefig(filename)
    plt.close(fig)
    return ax_list


def plot_mhd_metal_advection(
    frames=(0, 1),
    fields=("density", "Metal_Density"),
    filename="tube.pdf",
):
    """Plot MHD metal advection initial vs final profiles."""
    import matplotlib

    matplotlib.use("Agg")
    import yt

    ds_list = [yt.load(f"DD{frame:04d}/data{frame:04d}") for frame in frames]
    labels = [f"DD{frame:04d}" for frame in frames]
    tube(
        ds_list,
        fields=list(fields),
        filename=filename,
        legend=True,
        delta=False,
        labels=labels,
    )


def plot_kelvin_helmholtz(annotate_grids=False):
    """Plot z-slices of linear Density across DD*/*.hierarchy for KH tests."""
    import yt

    ts = yt.load("DD*/*.hierarchy")
    for ds in ts:
        num = ds.basename[-4:]
        slc = yt.SlicePlot(ds, "z", "Density")
        slc.set_log("Density", False)
        slc.set_zlim("Density", 1, 2)
        if annotate_grids:
            slc.annotate_grids()
        slc.save(f"plot_{num}.png")


# ---------------------------------------------------------------------------
# Simple multi-field SlicePlot helpers (MHD 2D Sedov, BinaryCollapse)
# ---------------------------------------------------------------------------


def plot_slice_fields(dataset, fields, axis=2, center=None, prefix=None):
    """Save yt SlicePlot figures for the given fields."""
    import yt

    ds = yt.load(dataset)
    slc = yt.SlicePlot(ds, axis, list(fields), center=center if center is not None else "c")
    if prefix is not None:
        slc.save(prefix)
    else:
        slc.save()


def plot_mhd_sedov_2d(problem_name, dumpid, fields, center, add_ray=False):
    """Plot 2D MHD Sedov blast slices (and optional 1D rays)."""
    import yt

    filename = f"./DD{dumpid}/data{dumpid}"
    print(f"Plotting output file {filename}\n")
    ds = yt.load(filename)
    slc = yt.SlicePlot(ds, 2, list(fields), center=center)
    slc.save(f"./{problem_name}")
    if add_ray:
        import matplotlib.pyplot as plt

        ray = ds.ray([0.5, 0.5, 0.5], [1.0, 0.5, 0.5])
        order = np.argsort(ray["t"])
        for field in fields:
            plt.clf()
            plt.plot(ray["t"][order], ray[field][order])
            plt.xlabel("r")
            plt.ylabel(field)
            plt.savefig(f"./{problem_name}_ray_{field}.png")


def plot_binary_collapse_projections(n_dumps=8, field="Density", width=0.3):
    """Create x/y/z projections for BinaryCollapse series."""
    import yt

    for i in range(n_dumps):
        ds = yt.load(f"DD{i:04d}/data{i:04d}")
        for ax in "xyz":
            yt.ProjectionPlot(ds, ax, field, width=width).save()
