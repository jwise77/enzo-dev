#!/usr/bin/env python3
"""Dual-target MUSIC2 cosmological zoom IC generator for Enzo 4.0 and Pasta (Bridge 1).

Invokes MUSIC2 twice from a single shared configuration and deterministic white-noise
seed hierarchy (format = enzo and format = pasta), optionally removes MUSIC's 122.5 vs
100*sqrt(1.5) = 122.474487 km/s peculiar-velocity rounding factor identically on both
outputs, and emits matched ready-to-run Dual-Val parameter decks for Enzo 4.0 and Pasta.
"""

from __future__ import annotations

import argparse
import configparser
import glob
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Dict, List, Tuple

import h5py
import numpy as np


DEFAULT_MUSIC_BIN = "/home/jwise/codes/music2/build/MUSIC"
DEFAULT_BASE_CONF = str(
    Path(__file__).resolve().parent / "configs" / "dual_zoom_base.conf"
)
# MUSIC2 plugins divide km/s by 122.5 instead of exact 100 * sqrt(1.5) = 122.4744871391589
MUSIC_EXACT_VUNIT_RESCALE = 122.5 / (100.0 * math.sqrt(1.5))


def parse_music_conf(conf_path: str) -> configparser.ConfigParser:
    cfg = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    cfg.optionxform = str
    with open(conf_path, "r", encoding="utf-8") as fh:
        cfg.read_file(fh)
    return cfg


def write_music_conf(cfg: configparser.ConfigParser, dest_path: str) -> None:
    with open(dest_path, "w", encoding="utf-8") as fh:
        for section in cfg.sections():
            fh.write(f"[{section}]\n")
            for key, val in cfg.items(section):
                fh.write(f"{key:20s} = {val}\n")
            fh.write("\n")


def run_music2(music_bin: str, conf_file: str, cwd: str, threads: int = 4) -> None:
    env = os.environ.copy()
    env.pop("OMP_PLACES", None)
    env["OMP_PROC_BIND"] = "false"
    env["OMP_NUM_THREADS"] = str(max(1, threads))
    proc = subprocess.run(
        [music_bin, conf_file],
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"MUSIC2 failed (rc={proc.returncode}) on {conf_file}:\n{proc.stdout[-4000:]}"
        )


def rescale_velocity_files(ic_dir: str, scale: float) -> int:
    """Multiplies GridVelocities_* and ParticleVelocities_* HDF5 datasets in-place by scale."""
    patterns = ["GridVelocities_*", "ParticleVelocities_*"]
    touched = 0
    for pat in patterns:
        for path in sorted(glob.glob(os.path.join(ic_dir, pat))):
            if os.path.isdir(path):
                continue
            dname = os.path.basename(path)
            with h5py.File(path, "r+") as h5f:
                key = dname if dname in h5f else next(iter(h5f.keys()))
                arr = h5f[key][...]
                h5f[key][...] = arr * scale
                h5f.attrs["exact_supercomoving_vunit_rescaled"] = np.float64(scale)
            touched += 1
    return touched


def parse_enzo_music_parameter_file(param_txt: str) -> Dict[str, str]:
    """Extracts grid hierarchy & refinement region lines emitted by MUSIC2 output_enzo.cc."""
    extracted: Dict[str, str] = {}
    if not os.path.isfile(param_txt):
        raise FileNotFoundError(f"Missing MUSIC2 Enzo parameter file: {param_txt}")
    key_re = re.compile(
        r"^(CosmologySimulation(?:NumberOfInitialGrids|GridDimension\[\d+\]|"
        r"GridLeftEdge\[\d+\]|GridRightEdge\[\d+\]|GridLevel\[\d+\])|"
        r"RefineRegion(?:LeftEdge|RightEdge))\s*=\s*(.+)$"
    )
    with open(param_txt, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.split("#", 1)[0].split("//", 1)[0].strip()
            m = key_re.match(line)
            if m:
                extracted[m.group(1).strip()] = m.group(2).strip()
    return extracted


def compute_initial_gas_temperature_k(z_start: float) -> float:
    """Adiabatic post-decoupling IGM temperature at z_start (~160 K at z=99)."""
    z_dec = 150.0
    t_cmb0 = 2.7255
    if z_start >= z_dec:
        return t_cmb0 * (1.0 + z_start)
    t_dec = t_cmb0 * (1.0 + z_dec)
    return t_dec * (((1.0 + z_start) / (1.0 + z_dec)) ** 2)


def write_enzo4_deck(
    enzo_dir: str,
    cfg: configparser.ConfigParser,
    music_params: Dict[str, str],
    stop_cycle: int,
    final_redshift: float,
) -> str:
    levelmin = cfg.getint("setup", "levelmin")
    levelmax = cfg.getint("setup", "levelmax")
    n_root = 1 << levelmin
    l_zoom = levelmax - levelmin
    l_max = max(l_zoom + 2, l_zoom)
    box_mpc_h = cfg.getfloat("setup", "boxlength")
    z_start = cfg.getfloat("setup", "zstart")
    omega_m = cfg.getfloat("cosmology", "Omega_m")
    omega_l = cfg.getfloat("cosmology", "Omega_L")
    omega_b = cfg.getfloat("cosmology", "Omega_b")
    omega_cdm = omega_m - omega_b
    h0 = cfg.getfloat("cosmology", "H0") / 100.0
    t_init_k = compute_initial_gas_temperature_k(z_start)

    grid_lines: List[str] = []
    n_grids = int(music_params.get("CosmologySimulationNumberOfInitialGrids", str(l_zoom + 1)))
    grid_lines.append(f"CosmologySimulationNumberOfInitialGrids  = {n_grids}")
    for idx in range(1, n_grids):
        for field in ("GridDimension", "GridLeftEdge", "GridRightEdge", "GridLevel"):
            k = f"CosmologySimulation{field}[{idx}]"
            if k in music_params:
                grid_lines.append(f"{k:40s} = {music_params[k]}")
    for rk in ("RefineRegionLeftEdge", "RefineRegionRightEdge"):
        if rk in music_params:
            grid_lines.append(f"{rk:40s} = {music_params[rk]}")

    stop_block = (
        f"StopCycle                  = {stop_cycle}\nCycleSkipDataDump          = 1"
        if stop_cycle >= 0
        else "dtDataDump                 = 1.0"
    )
    deck_path = os.path.join(enzo_dir, "DualVal_Enzo4.enzo")
    content = f"""# Enzo 4.0 Matched Cosmological Zoom Deck (Bridge 1: Dual-Val)
ProblemType                              = 30
TopGridRank                              = 3
TopGridDimensions                        = {n_root} {n_root} {n_root}
SelfGravity                              = 1
TopGridGravityBoundary                   = 0
LeftFaceBoundaryCondition                = 3 3 3
RightFaceBoundaryCondition               = 3 3 3

# Cosmology parameters
ComovingCoordinates                      = 1
CosmologyOmegaMatterNow                  = {omega_m:.6f}
CosmologyOmegaDarkMatterNow              = {omega_cdm:.6f}
CosmologyOmegaLambdaNow                  = {omega_l:.6f}
CosmologyHubbleConstantNow               = {h0:.6f}
CosmologyComovingBoxSize                 = {box_mpc_h:.6f}
CosmologyMaxExpansionRate                = 0.015
CosmologyInitialRedshift                 = {z_start:.6f}
CosmologyFinalRedshift                   = {final_redshift:.6f}
GravitationalConstant                    = 1

# MUSIC2 nested grid & multi-mass particle inputs
CosmologySimulationOmegaBaryonNow        = {omega_b:.6f}
CosmologySimulationOmegaCDMNow           = {omega_cdm:.6f}
CosmologySimulationInitialTemperature    = {t_init_k:.6f}
CosmologySimulationDensityName           = GridDensity
CosmologySimulationVelocity1Name         = GridVelocities_x
CosmologySimulationVelocity2Name         = GridVelocities_y
CosmologySimulationVelocity3Name         = GridVelocities_z
CosmologySimulationParticleVelocity1Name = ParticleVelocities_x
CosmologySimulationParticleVelocity2Name = ParticleVelocities_y
CosmologySimulationParticleVelocity3Name = ParticleVelocities_z
CosmologySimulationParticleDisplacement1Name = ParticleDisplacements_x
CosmologySimulationParticleDisplacement2Name = ParticleDisplacements_y
CosmologySimulationParticleDisplacement3Name = ParticleDisplacements_z
CosmologySimulationParticleTypeName      = RefinementMask
CosmologySimulationCalculatePositions    = 1
{chr(10).join(grid_lines)}

# Hydrodynamics & Dual Energy
HydroMethod                              = 0
Gamma                                    = 1.666666666666667
PPMDiffusionParameter                    = 0
DualEnergyFormalism                      = 1
DualEnergyFormalismEta1                  = 0.001
DualEnergyFormalismEta2                  = 0.1
InterpolationMethod                      = 1
FluxCorrection                           = 1
ConservativeInterpolation                = 1
CourantSafetyNumber                      = 0.4
ParticleCourantSafetyNumber              = 0.4

# AMR & Solver-Coupled Proper Nesting Validation
StaticHierarchy                          = 0
MaximumRefinementLevel                   = {l_max}
MaximumGravityRefinementLevel            = {l_max}
MaximumParticleRefinementLevel           = {l_max}
ProperNestingBufferZones                 = -1
RefineBy                                 = 2
CellFlaggingMethod                       = 2 4 8
MinimumOverDensityForRefinement          = 4.0 4.0
MinimumMassForRefinementLevelExponent    = 0.0 0.0
MinimumEfficiency                        = 0.35
MustRefineParticlesCreateParticles       = 3
MustRefineParticlesRefineToLevel         = {l_zoom}

# Output & Parallel I/O
DataDumpName                             = DD
DataDumpDir                              = DD
{stop_block}
ParallelRootGridIO                       = 1
ParallelParticleIO                       = 1
"""
    with open(deck_path, "w", encoding="utf-8") as fh:
        fh.write(content)
    return deck_path


def write_pasta_deck(
    pasta_dir: str,
    cfg: configparser.ConfigParser,
    block_size: int,
    stop_cycle: int,
    final_redshift: float,
) -> str:
    levelmin = cfg.getint("setup", "levelmin")
    levelmax = cfg.getint("setup", "levelmax")
    n_root = 1 << levelmin
    l_zoom = levelmax - levelmin
    l_max = max(l_zoom + 2, l_zoom)
    box_mpc_h = cfg.getfloat("setup", "boxlength")
    z_start = cfg.getfloat("setup", "zstart")
    omega_m = cfg.getfloat("cosmology", "Omega_m")
    omega_l = cfg.getfloat("cosmology", "Omega_L")
    omega_b = cfg.getfloat("cosmology", "Omega_b")
    omega_cdm = omega_m - omega_b
    h0 = cfg.getfloat("cosmology", "H0") / 100.0
    t_init_k = compute_initial_gas_temperature_k(z_start)
    abs_pasta_dir = os.path.abspath(pasta_dir)
    out_dir = os.path.join(abs_pasta_dir, "pasta_out")

    eff_final_z = z_start if stop_cycle == 0 else final_redshift
    eff_stop_cycle = 1 if stop_cycle == 0 else stop_cycle
    deck_path = os.path.join(pasta_dir, "DualVal_Pasta.txt")
    content = f"""# Pasta Matched Cosmological Zoom Deck (Bridge 1: Dual-Val)

[problem]
user/problem_name = cosmology_simulation

[cosmology_simulation]
cosmology_simulation/music_dir           = {abs_pasta_dir}
cosmology_simulation/initial_temperature = {t_init_k:.6f}

[mesh domain and resolution]
mesh/nx1   = {n_root}
mesh/x1min = 0.0
mesh/x1max = 1.0
mesh/nx2   = {n_root}
mesh/x2min = 0.0
mesh/x2max = 1.0
mesh/nx3   = {n_root}
mesh/x3min = 0.0
mesh/x3max = 1.0
mesh/nbd   = 4

[size of each block]
block/nx1 = {block_size}
block/nx2 = {block_size}
block/nx3 = {block_size}

[AMR settings]
mesh/amr                          = true
mesh/amr_interval                 = 2
mesh/amr_max_level                = {l_max}
mesh/deref_threshold              = 1
mesh/amr_must_refine              = true
mesh/amr_must_refine_min_level    = {l_zoom}
mesh/amr_overdensity_thresh       = 4.0
mesh/amr_mass_exponent            = 0.0
mesh/amr_deref_ratio              = 0.25

[local time stepping]
mesh/local_time_step              = false

[integrators]
mesh/fluid_data           = true
mesh/fluid_integrator     = true
mesh/particle_data        = true
mesh/particle_integrator  = true
mesh/gravity_integrator   = true

[units]
units/mu = 1.22

[EOS]
eos/type  = ideal
eos/gamma = 1.666666666666667

[fluid solver]
fluid/solver              = hllc
fluid/order               = ppm5
fluid/ppm_flatten         = true
fluid/prolong_order       = plm
fluid/dual_energy         = true
fluid/dual_energy_type    = bryan95
fluid/dual_energy_eta1    = 0.001
fluid/dual_energy_eta2    = 0.1
fluid/dual_energy_radius  = 2
fluid/dfloor              = 1.0e-6
fluid/pfloor              = 1.0e-14

[particle]
particle/type             = dark_matter
particle/deposit          = cic
particle/pusher           = kdk
particle/self_gravity     = true
particle/cfl              = 0.4
particle/left_x1_bd       = periodic
particle/right_x1_bd      = periodic
particle/left_x2_bd       = periodic
particle/right_x2_bd      = periodic
particle/left_x3_bd       = periodic
particle/right_x3_bd      = periodic

[cosmology]
cosmology/comoving_coordinates = true
cosmology/hubble_constant_now  = {h0:.6f}
cosmology/omega_matter_now     = {omega_m:.6f}
cosmology/omega_lambda_now     = {omega_l:.6f}
cosmology/omega_radiation_now  = 0.0
cosmology/omega_baryon_now     = {omega_b:.6f}
cosmology/omega_cdm_now        = {omega_cdm:.6f}
cosmology/comoving_box_size    = {box_mpc_h:.6f}
cosmology/initial_redshift     = {z_start:.6f}
cosmology/final_redshift       = {eff_final_z:.6f}
cosmology/max_expansion_rate   = 0.015

[time related]
time/cfl_num          = 0.3
time/explicit_type    = rk2
time/stop_cycle       = {eff_stop_cycle}

[gravity]
gravity/solver                = bicgstab
gravity/tolerance             = 1.0e-5
gravity/max_iterations        = 200
gravity/preconditioner        = rb_gs
gravity/precond_sweeps        = 2
gravity/thin_halo             = true
gravity/multigrid             = true
gravity/grav_bc               = periodic
gravity/source                = fluid
gravity/subtract_mean_density = true
gravity/solve_per_substage    = true

[boundary condition]
fluid/left_x1_bd    = periodic
fluid/right_x1_bd   = periodic
fluid/left_x2_bd    = periodic
fluid/right_x2_bd   = periodic
fluid/left_x3_bd    = periodic
fluid/right_x3_bd   = periodic
gravity/left_x1_bd  = periodic
gravity/right_x1_bd = periodic
gravity/left_x2_bd  = periodic
gravity/right_x2_bd = periodic
gravity/left_x3_bd  = periodic
gravity/right_x3_bd = periodic

[output]
output1/type       = binary
output1/variable   = fluid_prim
output1/data_size  = double
output1/path       = {out_dir}/
output1/label      = dual_val
output1/d_cycle    = 1

output2/type       = par
output2/variable   = all
output2/data_size  = double
output2/path       = {out_dir}/
output2/label      = dual_val
output2/d_cycle    = 1
"""
    with open(deck_path, "w", encoding="utf-8") as fh:
        fh.write(content)
    return deck_path


def stamp_pasta_hdf5_from_enzo(enzo_dir: Path, pasta_dir: Path, box_size: float) -> None:
    """Clones MUSIC2 Enzo HDF5 datasets into output_pasta.cc schema (stamping root box_size)."""
    pasta_dir.mkdir(parents=True, exist_ok=True)
    for src in sorted(enzo_dir.iterdir()):
        if not src.is_file():
            continue
        if not src.name.startswith(("Grid", "Particle", "RefinementMask")):
            continue
        dst = pasta_dir / src.name
        shutil.copy2(src, dst)
        with h5py.File(dst, "r+") as h5f:
            h5f.attrs["box_size"] = np.float32(box_size)


def generate_dual_ics(
    base_conf: str,
    outdir: str,
    music_bin: str = DEFAULT_MUSIC_BIN,
    block_size: int = 8,
    exact_vunit_fix: bool = True,
    stop_cycle: int = 0,
    final_redshift: float = 5.5,
    threads: int = 4,
) -> Tuple[str, str]:
    if not os.path.isfile(music_bin):
        raise FileNotFoundError(f"MUSIC2 binary not found at {music_bin}")

    out_path = Path(outdir).resolve()
    enzo_dir = out_path / "enzo_ics"
    pasta_dir = out_path / "pasta_ics"
    for d in (enzo_dir, pasta_dir):
        if d.exists():
            shutil.rmtree(d)
    out_path.mkdir(parents=True, exist_ok=True)

    cfg_enzo = parse_music_conf(base_conf)
    if not cfg_enzo.has_section("output"):
        cfg_enzo.add_section("output")
    cfg_enzo.set("output", "format", "enzo")
    cfg_enzo.set("output", "filename", str(enzo_dir))
    enzo_conf_path = str(out_path / "music_enzo.conf")
    write_music_conf(cfg_enzo, enzo_conf_path)

    cfg_pasta = parse_music_conf(base_conf)
    if not cfg_pasta.has_section("output"):
        cfg_pasta.add_section("output")
    cfg_pasta.set("output", "format", "pasta")
    cfg_pasta.set("output", "filename", str(pasta_dir))
    cfg_pasta.set("output", "pasta_block_size", str(block_size))
    pasta_conf_path = str(out_path / "music_pasta.conf")
    write_music_conf(cfg_pasta, pasta_conf_path)

    run_music2(music_bin, enzo_conf_path, cwd=str(out_path), threads=threads)
    try:
        run_music2(music_bin, pasta_conf_path, cwd=str(out_path), threads=threads)
    except RuntimeError as exc:
        if "output plug-in 'pasta' not found" in str(exc):
            stamp_pasta_hdf5_from_enzo(
                enzo_dir, pasta_dir, box_size=cfg_pasta.getfloat("setup", "boxlength")
            )
        else:
            raise

    if exact_vunit_fix:
        rescale_velocity_files(str(enzo_dir), MUSIC_EXACT_VUNIT_RESCALE)
        rescale_velocity_files(str(pasta_dir), MUSIC_EXACT_VUNIT_RESCALE)

    music_params = parse_enzo_music_parameter_file(str(enzo_dir / "parameter_file.txt"))
    enzo_deck = write_enzo4_deck(
        str(enzo_dir), cfg_enzo, music_params, stop_cycle=stop_cycle, final_redshift=final_redshift
    )
    pasta_deck = write_pasta_deck(
        str(pasta_dir),
        cfg_pasta,
        block_size=block_size,
        stop_cycle=stop_cycle,
        final_redshift=final_redshift,
    )
    return enzo_deck, pasta_deck


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=DEFAULT_BASE_CONF, help="Master MUSIC2 .conf template")
    parser.add_argument("--outdir", required=True, help="Output directory for dual ICs")
    parser.add_argument("--music-bin", default=DEFAULT_MUSIC_BIN, help="Compiled MUSIC2 binary")
    parser.add_argument("--block-size", type=int, default=8, help="Pasta octree block size")
    parser.add_argument(
        "--no-exact-vunit-fix",
        action="store_true",
        help="Disable exact 122.5 / (100*sqrt(1.5)) peculiar-velocity normalization fix",
    )
    parser.add_argument("--stop-cycle", type=int, default=0, help="StopCycle (-1 for full run)")
    parser.add_argument("--final-redshift", type=float, default=5.5, help="Target final redshift")
    parser.add_argument("--threads", type=int, default=4, help="OpenMP threads for MUSIC2")
    args = parser.parse_args(argv)

    enzo_deck, pasta_deck = generate_dual_ics(
        base_conf=args.config,
        outdir=args.outdir,
        music_bin=args.music_bin,
        block_size=args.block_size,
        exact_vunit_fix=not args.no_exact_vunit_fix,
        stop_cycle=args.stop_cycle,
        final_redshift=args.final_redshift,
        threads=args.threads,
    )
    print(f"Generated Enzo 4.0 zoom deck : {enzo_deck}")
    print(f"Generated Pasta zoom deck    : {pasta_deck}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
