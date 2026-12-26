"""Analytical solutions and numerical quadrature shared across Enzo tests."""

import math
import numpy as np


# Physical constants matching Enzo's src/include/EnzoPhysConstants.h
PROTON_MASS_CGS = 1.67262171e-24
KBOLTZ_CGS = 1.3806504e-16
CLIGHT_CGS = 2.99792458e10
STEFAN_BOLTZMANN_CGS = 5.6704e-5
MPC_CM = 3.0857e24
KPC_CM = 3.0857e21
MYR_S = 3.15576e13
ALPHA_B_HII = 2.52e-13


def composite_simpson(fvals, xvals):
    """Composite Simpson integral on evenly spaced nodes (requires odd count)."""
    fvals = np.asarray(fvals, dtype=float)
    xvals = np.asarray(xvals, dtype=float)
    n = fvals.size
    if n < 3 or n % 2 == 0:
        raise ValueError(f"composite_simpson requires an odd number >= 3 of nodes, got {n}")
    h = xvals[2] - xvals[0]
    integral = fvals[0] + fvals[n - 1]
    integral += 2.0 * np.sum(fvals[2 : n - 1 : 2])
    integral += 4.0 * np.sum(fvals[1 : n : 2])
    return float(integral * h / 6.0)


def composite_trapezoid(fvals, xvals):
    """Composite trapezoidal integral on evenly spaced nodes."""
    fvals = np.asarray(fvals, dtype=float)
    xvals = np.asarray(xvals, dtype=float)
    n = fvals.size
    if n < 2:
        return 0.0
    h = xvals[1] - xvals[0]
    return float((2.0 * h * np.sum(fvals) - h * fvals[0] - h * fvals[n - 1]) / 2.0)


# ---------------------------------------------------------------------------
# 1D Shock Tube (Toro / Sod) analytical loader & L1 / L_inf norms
# ---------------------------------------------------------------------------

SHOCK_TUBE_COLUMNS = ("x", "Density", "x-velocity", "Pressure", "InternalEnergy")


def load_exact_shock_tube(solution_file):
    """Load a 5-column whitespace-delimited Toro/Sod exact solution file."""
    data = np.loadtxt(solution_file)
    if data.ndim != 2 or data.shape[1] < 5:
        raise ValueError(f"Expected >= 5 columns in {solution_file}, got shape {data.shape}")
    return {col: data[:, idx] for idx, col in enumerate(SHOCK_TUBE_COLUMNS)}


def compute_shock_tube_error_norms(ray_x, ray_dx, sim_fields, exact, fields=None):
    """Interpolate exact shock-tube solution onto ray_x and compute L1/Linf norms."""
    if fields is None:
        fields = ("Density", "x-velocity", "InternalEnergy", "Pressure")
    x_arr = np.asarray(ray_x, dtype=float)
    dx_arr = np.asarray(ray_dx, dtype=float)
    exact_x = np.asarray(exact["x"], dtype=float)
    ray_exact = {"x": x_arr}
    norm = {}
    maxnorm = {}
    for field in fields:
        interp_vals = np.interp(x_arr, exact_x, np.asarray(exact[field], dtype=float))
        ray_exact[field] = interp_vals
        delta = dx_arr * np.abs(np.asarray(sim_fields[field], dtype=float) - interp_vals)
        norm[field] = float(delta.sum())
        maxnorm[field] = float(delta.max())
    return ray_exact, norm, maxnorm


# ---------------------------------------------------------------------------
# 2D / 3D Noh shock problem analytical solution
# ---------------------------------------------------------------------------


def noh_analytical_density(t, dim, num_points=50):
    """Return (r_shock, inner_density, postshock_r, postshock_density) for Noh problem.

    In 2D: shock at r = t/3, inner density = 16, outer rho(r) = (1 + t/r).
    In 3D: shock at r = t/3, inner density = 64, outer rho(r) = (1 + t/r)^2.
    """
    if dim not in (2, 3):
        raise ValueError(f"Noh problem dimensionality must be 2 or 3, got {dim}")
    r_shock = t / 3.0
    r_max = math.sqrt(float(dim))
    postshock_r = np.linspace(r_shock, r_max, num_points)
    power = dim - 1
    inner_density = 4.0**dim
    with np.errstate(divide="ignore", invalid="ignore"):
        postshock_den = (1.0 + t / postshock_r) ** power
    return r_shock, inner_density, postshock_r, postshock_den


def extract_noh_diagonal(ds, dim):
    """Return (r_all, rho_all, diag_r, diag_den) from an Enzo Noh dataset."""
    if dim not in (2, 3):
        raise ValueError(f"Noh problem dimensionality must be 2 or 3, got {dim}")
    dd = ds.all_data()
    x = dd[("index", "x")]
    y = dd[("index", "y")]
    if dim == 2:
        r = np.sqrt(x**2 + y**2)
        mask = x == y
    else:
        z = dd[("index", "z")]
        r = np.sqrt(x**2 + y**2 + z**2)
        mask = (x == y) & (y == z)
    density = dd[("enzo", "Density")]
    return r, density, r[mask], density[mask]


# ---------------------------------------------------------------------------
# Free expansion shock front distance
# ---------------------------------------------------------------------------


def free_expansion_distance(ds, start, end):
    """Return distance along ray [start, end] where velocity_magnitude reaches 0."""
    ray = ds.ray(start, end)
    ray_length = np.sqrt(((ray.end_point - ray.start_point) ** 2).sum())
    vel = ray[("gas", "velocity_magnitude")]
    vmax = float(vel.max()) if len(vel) > 0 else 0.0
    thresh = 1.0e-12 * vmax if vmax > 0.0 else 0.0
    ipos = np.argwhere(vel <= thresh)
    if len(ipos) > 0:
        t_pos = ray["t"][ipos.ravel()].min()
    else:
        t_pos = ray["t"].max()
    return ray_length * t_pos


# ---------------------------------------------------------------------------
# Radiative Transfer / FLD analytical curves
# ---------------------------------------------------------------------------


def stromgren_radius(nph, nh, alpha2=ALPHA_B_HII):
    """Return Stromgren radius r_s [cm] for photon rate nph [s^-1] and n_H [cm^-3]."""
    return float((3.0 * nph / (4.0 * math.pi * alpha2 * nh * nh)) ** (1.0 / 3.0))


def iliev1_analytical_radius(t, nph=5.0e48, nh=1.0e-3, alpha2=ALPHA_B_HII):
    """Return Iliev et al. Test 1 analytical I-front radius r_I(t) [cm]."""
    trec = 1.0 / (alpha2 * nh)
    rs0 = stromgren_radius(nph, nh, alpha2=alpha2)
    return rs0 * (1.0 - np.exp(-np.asarray(t, dtype=float) / trec)) ** (1.0 / 3.0)


def shapiro_giroux_analytical(
    q0,
    nph,
    z0,
    z,
    rho_cgs,
    t0_cgs,
    h0_cgs,
    alpha2=ALPHA_B_HII,
    mp=PROTON_MASS_CGS,
    inodes=1000001,
):
    """Shapiro & Giroux (1987) cosmological HII region analytical solution.

    Returns [rI, vI] where rI = r_I / r_S and vI is the dimensionless velocity.
    """
    aval = (1.0 + z0) / (1.0 + z)
    nh0 = rho_cgs / mp
    lamda = alpha2 * nh0 * t0_cgs
    xi = h0_cgs * t0_cgs * (1.0 + z0)
    f1 = (2.0 * (1.0 - 2.0 * q0) - 2.0 * q0 * (1.0 + z0)) * math.sqrt(
        1.0 - 2.0 * q0 + 2.0 * q0 * (1.0 + z0)
    )
    denom = 6.0 * q0 * q0 * (1.0 + z0) * (1.0 + z0)

    if aval == 1.0:
        numint = 0.0
    else:
        a = np.linspace(1.0, aval, inodes)
        arat = (2.0 * q0 * (1.0 + z0)) / a
        sqa = np.sqrt((1.0 - 2.0 * q0) + arat)
        afac = 2.0 * (1.0 - 2.0 * q0) - arat
        arg1 = afac * sqa - f1
        arg2 = np.exp(((lamda / xi) / denom) * arg1)
        integrand = arg2 / sqa
        numint = composite_simpson(integrand, a)

    tauval = (
        (lamda / xi)
        * (
            (2.0 * (1.0 - 2.0 * q0) - 2.0 * q0 * (1.0 + z0) / aval)
            * math.sqrt(1.0 - 2.0 * q0 + 2.0 * q0 * (1.0 + z0) / aval)
            - f1
        )
        / denom
    )
    y = (lamda / xi) * math.exp(-tauval) * numint
    ythird = math.copysign(abs(y) ** (1.0 / 3.0), y)
    r_i = ythird / aval
    if ythird == 0.0:
        v_i = 0.0
    else:
        # Matches historical Enzo FLD scripts' expression for vI
        v_i = (lamda / 3.0) * aval / ythird * ythird * (1.0 - y / (aval**3))
    return [float(r_i), float(v_i)]


def collapse_3d_to_1d_stream(eg3d):
    """Collapse a 3D streaming-radiation array along its two transverse axes."""
    arr = np.asarray(eg3d, dtype=float)
    nx, ny, nz = arr.shape
    if nx > ny * nz:
        return arr.sum(axis=2).sum(axis=1) / (ny * nz)
    if ny > nx * nz:
        return arr.sum(axis=2).sum(axis=0) / (nx * nz)
    return arr.sum(axis=0).sum(axis=0) / (nx * ny)


def streaming_radiation_analytical(x, step_index, n_steps=10, direction=1):
    """Return 1D step-function analytical radiation energy profile.

    direction=+1: front propagates from x=0 rightward (1 for x < step/n_steps).
    direction=-1: front propagates from x=1 leftward (1 for x > 1 - step/n_steps).
    """
    x_arr = np.asarray(x, dtype=float)
    frac = float(step_index) / float(n_steps)
    if direction >= 0:
        return np.where(x_arr < frac, 1.0, 0.0)
    return np.where(x_arr > (1.0 - frac), 1.0, 0.0)


def turner_stone_ode_rhs(e, _t):
    """RHS de/dt for Turner & Stone (2001) radiation-matter equilibration ODE."""
    k = 4.0e-8
    rho = 1.0e-7
    rad_e = 1.0e12
    gam = 5.0 / 3.0
    mu = 0.6
    temp = (gam - 1.0) * mu * PROTON_MASS_CGS * e / KBOLTZ_CGS
    return CLIGHT_CGS * k * rad_e / rho - 4.0 * k * STEFAN_BOLTZMANN_CGS / rho * (temp**4)


def turner_stone_reference_solution(e0, times):
    """Integrate Turner & Stone gas energy ODE over times using scipy.integrate.odeint."""
    from scipy.integrate import odeint

    return odeint(turner_stone_ode_rhs, e0, times, atol=1.0e-12, rtol=1.0e-8)


# Lowrie & Edwards (2008) Mach-2 radiating shock exact solution table
RADIATING_SHOCK_EXACT = {
    "xi": np.array([
        8.000838354813387e-02, 8.284041833623391e-02, 8.394370939772287e-02,
        8.501057335585425e-02, 8.604153195060078e-02, 8.700271757035795e-02,
        8.751663034854217e-02, 8.800393249934589e-02, 8.850802709734139e-02,
        8.900280804043151e-02, 8.920192262961063e-02, 8.940133858887539e-02,
        8.960058691879980e-02, 8.980358834109224e-02, 8.990275612051976e-02,
        9.000000000000000e-02, 9.000000000000000e-02, 9.050181717389578e-02,
        9.100363434779157e-02, 9.200726869558316e-02, 9.301090304337475e-02,
        9.401453739116633e-02, 9.501817173895791e-02, 9.602180608674950e-02,
        9.702544043454109e-02, 9.802907478233266e-02, 9.903270913012424e-02,
        1.000363434779158e-01,
    ]),
    "x_ex": np.array([
        8.700271757035795e-02, 8.721289728521497e-02, 8.741110537269545e-02,
        8.761411040468112e-02, 8.780312958806377e-02, 8.800393249934589e-02,
        8.820939716865782e-02, 8.840635840794454e-02, 8.860325618672420e-02,
        8.880510806722709e-02, 8.900280804043151e-02, 8.920192262961063e-02,
        8.940133858887539e-02, 8.960058691879980e-02, 8.980358834109224e-02,
        9.000000000000000e-02, 9.000000000000000e-02, 9.022302985506479e-02,
        9.044605971012959e-02, 9.061333210142819e-02, 9.083636195649299e-02,
        9.100363434779157e-02, 9.122666420285638e-02, 9.144969405792117e-02,
        9.161696644921977e-02, 9.183999630428456e-02, 9.200726869558316e-02,
        9.223029855064796e-02, 9.245332840571276e-02, 9.262060079701136e-02,
        9.284363065207615e-02, 9.301090304337475e-02,
    ]),
    "vi": np.array([
        -6.283244113400758e+02, -7.661597371058387e+03, -2.029904324144572e+04,
        -5.208449113051507e+04, -1.295032018305447e+05, -3.029091395730755e+05,
        -4.773022575921432e+05, -7.348903072922676e+05, -1.149074215131261e+06,
        -1.783124926830709e+06, -2.128526220776094e+06, -2.541962412231995e+06,
        -3.036037600331375e+06, -3.640022928812999e+06, -3.978601944258832e+06,
        -4.342581582537412e+06, -1.513357745471116e+07, -1.757990948196923e+07,
        -1.859085440588360e+07, -1.927046311292141e+07, -1.942626081456771e+07,
        -1.946302254503200e+07, -1.947175433815990e+07, -1.947383159167752e+07,
        -1.947432594221196e+07, -1.947444360160807e+07, -1.947447160488609e+07,
        -1.947447826937688e+07,
    ]),
    "v_ex": np.array([
        -3.029091395730755e+05, -3.648035828119376e+05, -4.347404425190039e+05,
        -5.203212093986827e+05, -6.151265166072322e+05, -7.348903072922676e+05,
        -8.816856670425900e+05, -1.049961367295480e+06, -1.250410737341433e+06,
        -1.495860346651081e+06, -1.783124926830709e+06, -2.128526220776094e+06,
        -2.541962412231995e+06, -3.036037600331375e+06, -3.640022928812999e+06,
        -4.342581582537412e+06, -1.513357745471122e+07, -1.651366078418055e+07,
        -1.740674580823335e+07, -1.788069204316191e+07, -1.833938124041248e+07,
        -1.859085440588360e+07, -1.883926562006382e+07, -1.901639407487639e+07,
        -1.911545895091638e+07, -1.921467104252037e+07, -1.927046311292141e+07,
        -1.932655628985928e+07, -1.936715248529808e+07, -1.939007608727717e+07,
        -1.941319186813242e+07, -1.942626081456771e+07,
    ]),
    "di": np.array([
        1.000018151049645e+00, 1.000221373374236e+00, 1.000586732624816e+00,
        1.001506857838764e+00, 1.003755071296794e+00, 1.008827530598369e+00,
        1.013980836750794e+00, 1.021689593771764e+00, 1.034333542580215e+00,
        1.054307392556115e+00, 1.065516246670119e+00, 1.079250362294035e+00,
        1.096134900308262e+00, 1.117507169805125e+00, 1.129856504895149e+00,
        1.143440384852932e+00, 1.776739179147769e+00, 2.031857908173327e+00,
        2.160029080434648e+00, 2.255683864151188e+00, 2.278818299637701e+00,
        2.284346420618191e+00, 2.285663426185862e+00, 2.285976959403660e+00,
        2.286051587577088e+00, 2.286069350399400e+00, 2.286073578043371e+00,
        2.286074584181251e+00,
    ]),
    "rho_ex": np.array([
        1.008827530598369e+00, 1.010650500550850e+00, 1.012718287092141e+00,
        1.015260149830882e+00, 1.018090932238415e+00, 1.021689593771764e+00,
        1.026135352363984e+00, 1.031279487452762e+00, 1.037474876629775e+00,
        1.045163241572978e+00, 1.054307392556115e+00, 1.065516246670119e+00,
        1.079250362294035e+00, 1.096134900308262e+00, 1.117507169805125e+00,
        1.143440384852932e+00, 1.776739179147775e+00, 1.912186079245962e+00,
        2.011414111823347e+00, 2.068374059474956e+00, 2.126658865315985e+00,
        2.160029080434648e+00, 2.194037366425768e+00, 2.218948268817144e+00,
        2.233128736909006e+00, 2.247513096313387e+00, 2.255683864151188e+00,
        2.263958839834421e+00, 2.269985641510433e+00, 2.273403014083470e+00,
        2.276859471059020e+00, 2.278818299637701e+00,
    ]),
    "egasi": np.array([
        2.696542574809257e+14, 2.699642853963563e+14, 2.705209739927604e+14,
        2.719190314454886e+14, 2.753115710530059e+14, 2.828452022975568e+14,
        2.903308914170840e+14, 3.012210206428349e+14, 3.183149130955234e+14,
        3.434875880463936e+14, 3.566938035092925e+14, 3.720313963864993e+14,
        3.896889383682254e+14, 4.102811291577671e+14, 4.213465812917462e+14,
        4.328591502673416e+14, 5.939404791217856e+14, 5.818598091904346e+14,
        5.716248784856595e+14, 5.630212190809336e+14, 5.608536552518507e+14,
        5.603315842279227e+14, 5.602069840557834e+14, 5.601773085716539e+14,
        5.601702444112664e+14, 5.601685629763826e+14, 5.601681627838805e+14,
        5.601680675418579e+14,
    ]),
    "egas_ex": np.array([
        2.828452022975568e+14, 2.855124005862494e+14, 2.885123612229592e+14,
        2.921634402273271e+14, 2.961824494793456e+14, 3.012210206428349e+14,
        3.073382340808936e+14, 3.142711681779321e+14, 3.224189609804636e+14,
        3.322319934795784e+14, 3.434875880463936e+14, 3.566938035092925e+14,
        3.720313963864993e+14, 3.896889383682254e+14, 4.102811291577671e+14,
        4.328591502673416e+14, 5.939404791217856e+14, 5.893325698206294e+14,
        5.833053901915996e+14, 5.791350352139968e+14, 5.744572827543389e+14,
        5.716248784856595e+14, 5.686407142512102e+14, 5.663998192836241e+14,
        5.651054887522295e+14, 5.637797312028029e+14, 5.630212190809336e+14,
        5.622492005500327e+14, 5.616845821803565e+14, 5.613635732059496e+14,
        5.610382769336721e+14, 5.608536552518507e+14,
    ]),
    "eradi": np.array([
        3.001398564464470e+10, 3.063487268084298e+10, 3.174986183701081e+10,
        3.455070778699154e+10, 4.135141619234581e+10, 5.647543730315511e+10,
        7.153548121759041e+10, 9.350764194538100e+10, 1.281653507008099e+11,
        1.796401053595543e+11, 2.068842100993477e+11, 2.387564956298731e+11,
        2.757822927153420e+11, 3.194398115048245e+11, 3.431167802708561e+11,
        3.679068119138071e+11, 3.679068119138071e+11, 4.640395830628364e+11,
        5.120246018991776e+11, 5.471361045577606e+11, 5.555192773137209e+11,
        5.575158340548044e+11, 5.579911054684722e+11, 5.581042292712521e+11,
        5.581311541205513e+11, 5.581375626357207e+11, 5.581390878830764e+11,
        5.581394508595256e+11,
    ]),
    "erad_ex": np.array([
        5.647543730315511e+10, 6.183760018908191e+10, 6.787378035190774e+10,
        7.522748823046490e+10, 8.333202229695720e+10, 9.350764194538100e+10,
        1.058853091159983e+11, 1.199467038841325e+11, 1.365200077395836e+11,
        1.565541472957868e+11, 1.796401053595543e+11, 2.068842100993477e+11,
        2.387564956298731e+11, 2.757822927153420e+11, 3.194398115048245e+11,
        3.679068119138071e+11, 3.679068119138071e+11, 4.187194729125132e+11,
        4.563151055718904e+11, 4.777975688812859e+11, 4.996212470928763e+11,
        5.120246018991776e+11, 5.245867919848723e+11, 5.337345553458995e+11,
        5.389205130508717e+11, 5.441647032246688e+11, 5.471361045577606e+11,
        5.501398106802782e+11, 5.523238825166902e+11, 5.535609654633843e+11,
        5.548111981993607e+11, 5.555192773137209e+11,
    ]),
}


# ---------------------------------------------------------------------------
# 2D Four-Rarefaction Riemann Problem (Liska & Wendroff Case 1 / Lax & Liu Config 2)
# ---------------------------------------------------------------------------


def riemann2d_four_rarefaction_edge_profile(coord, t, gamma=1.4, x0=0.5):
    """Exact 1D self-similar 3-rarefaction profile across the Q2 | Q1 interface.

    Valid at time `t > 0` along slices sufficiently far from the central corner
    interaction (`y > x0 + sqrt(gamma) * t`, or identically along `x > x0 + sqrt(gamma) * t`
    as a function of `y` with velocity components swapped).
    """
    if t <= 0.0:
        raise ValueError(f"Expected positive time t, got {t}")
    if gamma <= 1.0:
        raise ValueError(f"Expected gamma > 1.0, got {gamma}")

    coord_arr = np.asarray(coord, dtype=float)
    rho1, u1, p1 = 1.0, 0.0, 1.0
    p2 = 0.4
    rho2 = rho1 * (p2 / p1) ** (1.0 / gamma)
    c1 = math.sqrt(gamma * p1 / rho1)
    c2 = math.sqrt(gamma * p2 / rho2)
    u2 = u1 - 2.0 / (gamma - 1.0) * (c1 - c2)

    xi = (coord_arr - x0) / t
    s_tail = u2 + c2
    s_head = u1 + c1

    rho = np.empty_like(coord_arr)
    u_par = np.empty_like(coord_arr)
    p = np.empty_like(coord_arr)

    left_mask = xi <= s_tail
    right_mask = xi >= s_head
    fan_mask = ~(left_mask | right_mask)

    rho[left_mask] = rho2
    u_par[left_mask] = u2
    p[left_mask] = p2

    rho[right_mask] = rho1
    u_par[right_mask] = u1
    p[right_mask] = p1

    if np.any(fan_mask):
        xi_f = xi[fan_mask]
        c_f = ((gamma - 1.0) / (gamma + 1.0)) * (2.0 / (gamma - 1.0) * c1 - u1 + xi_f)
        c_ratio = c_f / c1
        u_par[fan_mask] = xi_f - c_f
        rho[fan_mask] = rho1 * c_ratio ** (2.0 / (gamma - 1.0))
        p[fan_mask] = p1 * c_ratio ** (2.0 * gamma / (gamma - 1.0))

    return {
        "Density": rho,
        "velocity_parallel": u_par,
        "velocity_perp": np.zeros_like(rho),
        "Pressure": p,
        "InternalEnergy": p / ((gamma - 1.0) * rho),
    }


def verify_riemann2d_four_rarefaction_fields(
    rho_2d,
    vx_2d,
    vy_2d,
    p_2d,
    x_1d,
    y_1d,
    t,
    gamma=1.4,
    edge_l1_tol=0.015,
    sym_tol=1e-10,
    edge_vy_tol=1e-3,
):
    """Validate 2D four-rarefaction fields `[nx, ny]` against invariants and exact 1D profile.

    Returns a dictionary of diagnostic metrics and raises AssertionError on violation.
    """
    rho = np.asarray(rho_2d, dtype=float)
    vx = np.asarray(vx_2d, dtype=float)
    vy = np.asarray(vy_2d, dtype=float)
    p = np.asarray(p_2d, dtype=float)
    x = np.asarray(x_1d, dtype=float)
    y = np.asarray(y_1d, dtype=float)

    if rho.ndim != 2 or rho.shape != (x.size, y.size):
        raise ValueError(f"Expected 2D array of shape ({x.size}, {y.size}), got {rho.shape}")
    if vx.shape != rho.shape or vy.shape != rho.shape or p.shape != rho.shape:
        raise ValueError("All 2D field arrays must share identical shape")

    assert np.all(np.isfinite(rho)) and np.all(np.isfinite(p)), "Non-finite density/pressure"
    assert np.all(np.isfinite(vx)) and np.all(np.isfinite(vy)), "Non-finite velocities"

    rho_min = float(np.min(rho))
    rho_max = float(np.max(rho))
    p_min = float(np.min(p))
    p_max = float(np.max(p))
    assert rho_min > 0.05, f"Density dropped too low: min={rho_min}"
    assert p_min > 0.01, f"Pressure dropped too low: min={p_min}"
    assert rho_max <= 1.02, f"Unexpected density overshoot above 1.0: max={rho_max}"
    assert p_max <= 1.02, f"Unexpected pressure overshoot above 1.0: max={p_max}"

    sym_rho = float(np.mean(np.abs(rho - rho.T)))
    sym_p = float(np.mean(np.abs(p - p.T)))
    sym_v = float(np.mean(np.abs(vx - vy.T)))
    assert sym_rho <= sym_tol, f"Diagonal density symmetry residual {sym_rho} > {sym_tol}"
    assert sym_p <= sym_tol, f"Diagonal pressure symmetry residual {sym_p} > {sym_tol}"
    assert sym_v <= sym_tol, f"Diagonal velocity symmetry residual {sym_v} > {sym_tol}"

    y_band = y >= 0.85
    if not np.any(y_band):
        raise ValueError("Expected at least one cell row with y >= 0.85 for 1D edge comparison")
    exact = riemann2d_four_rarefaction_edge_profile(x, t, gamma=gamma, x0=0.5)
    rho_edge = np.mean(rho[:, y_band], axis=1)
    vx_edge = np.mean(vx[:, y_band], axis=1)
    vy_edge = np.mean(vy[:, y_band], axis=1)
    p_edge = np.mean(p[:, y_band], axis=1)

    l1_rho = float(np.mean(np.abs(rho_edge - exact["Density"])))
    l1_vx = float(np.mean(np.abs(vx_edge - exact["velocity_parallel"])))
    l1_p = float(np.mean(np.abs(p_edge - exact["Pressure"])))
    max_vy_edge = float(np.max(np.abs(vy_edge)))
    assert l1_rho < edge_l1_tol, f"Edge density L1 error {l1_rho} >= {edge_l1_tol}"
    assert l1_vx < edge_l1_tol, f"Edge velocity_x L1 error {l1_vx} >= {edge_l1_tol}"
    assert l1_p < edge_l1_tol, f"Edge pressure L1 error {l1_p} >= {edge_l1_tol}"
    assert max_vy_edge < edge_vy_tol, (
        f"Edge transverse |vy| {max_vy_edge} >= {edge_vy_tol}"
    )

    return {
        "rho_min": rho_min,
        "rho_max": rho_max,
        "p_min": p_min,
        "p_max": p_max,
        "sym_rho": sym_rho,
        "sym_p": sym_p,
        "sym_v": sym_v,
        "l1_rho": l1_rho,
        "l1_vx": l1_vx,
        "l1_p": l1_p,
        "max_vy_edge": max_vy_edge,
    }
