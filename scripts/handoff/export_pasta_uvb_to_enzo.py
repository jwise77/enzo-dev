#!/usr/bin/env python3
"""Bridge 2: Top-down 8-band radiation background exporter (Pasta-Volume -> Enzo4-Core).

Extracts 2 cMpc spherical top-hat overdensity-conditioned 8-band radiation energy
densities <E_{r,g}(z)>_{env} across Void (Delta_2Mpc < 0.7), Mean (0.7 <= Delta_2Mpc <= 2.0),
Overdense (Delta_2Mpc > 2.0), and Global IGM environments from Pasta-Volume snapshots and
exports three drop-in background table formats for Enzo 4.0 and Grackle:

  1. LW_J21_<env>.in                      (Enzo 4.0 TabulatedLWBackground = 1 & Pasta LW table)
  2. hm12_photorates_<env>.dat            (Enzo 4.0 native RadiationFieldType = 15 ASCII table)
  3. CloudyData_UVB=PastaVolume_<env>.h5  (Grackle / Enzo 4.0 HDF5 UVB + preserved CoolingRates)
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
import os
from pathlib import Path
import shutil
import sys
from typing import Dict, List, Sequence, Tuple

import h5py
import numpy as np

if str(Path(__file__).resolve().parents[1]) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from handoff.pasta_photochem_tables import (  # noqa: E402
    COSMO_8BAND_EDGES_EV,
    PastaPhotoChemGroupTable,
    ReferenceSEDConfig,
)

ENVIRONMENTS: Tuple[str, ...] = ("void", "mean", "overdense", "global")


@dataclass
class PastaVolumeSnapshot:
    redshift: float
    box_cmpc: float
    overdensity: np.ndarray       # shape (nz, ny, nx), rho / <rho>
    x_hii: np.ndarray             # shape (nz, ny, nx), ionized hydrogen fraction in [0, 1]
    er_cgs: np.ndarray            # shape (8, nz, ny, nx), CGS erg cm^-3 per group


def compute_tophat_smoothed_overdensity(
    overdensity: np.ndarray, box_cmpc: float, r_smooth_cmpc: float = 2.0
) -> np.ndarray:
    """Computes 3D periodic spherical top-hat smoothed overdensity Delta_R(x) via FFT."""
    overden = np.asarray(overdensity, dtype=np.float64)
    if overden.ndim != 3:
        raise ValueError(f"Expected 3D overdensity array, got shape {overden.shape}")
    if not (math.isfinite(box_cmpc) and box_cmpc > 0.0):
        raise ValueError(f"box_cmpc must be finite and > 0, got {box_cmpc}")
    nz, ny, nx = overden.shape
    if r_smooth_cmpc <= 0.0:
        return overden

    kx = 2.0 * math.pi * np.fft.rfftfreq(nx, d=box_cmpc / nx)
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=box_cmpc / ny)
    kz = 2.0 * math.pi * np.fft.fftfreq(nz, d=box_cmpc / nz)
    kr = np.sqrt(kz[:, None, None] ** 2 + ky[None, :, None] ** 2 + kx[None, None, :] ** 2) * r_smooth_cmpc

    window = np.ones_like(kr)
    # Use 4th-order Taylor expansion for 0 < kR < 1e-2 to avoid small-kR cancellation.
    small_mask = (kr > 0.0) & (kr < 1.0e-2)
    xs = kr[small_mask]
    xs2 = xs * xs
    window[small_mask] = 1.0 - xs2 / 10.0 + (xs2 * xs2) / 280.0
    large_mask = kr >= 1.0e-2
    xl = kr[large_mask]
    window[large_mask] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl * xl * xl)

    delta_k = np.fft.rfftn(overden, axes=(0, 1, 2))
    smoothed = np.fft.irfftn(delta_k * window, s=(nz, ny, nx), axes=(0, 1, 2))
    return np.maximum(0.0, smoothed)


def _validate_snapshot_arrays(
    overdensity: np.ndarray,
    x_hii: np.ndarray,
    er_cgs: np.ndarray,
    box_cmpc: float,
    redshift: float,
    source_label: str,
) -> None:
    if not (math.isfinite(redshift) and redshift >= 0.0):
        raise ValueError(f"Expected finite redshift >= 0 in {source_label}, got {redshift}")
    if not (math.isfinite(box_cmpc) and box_cmpc > 0.0):
        raise ValueError(f"Expected finite box_cmpc > 0 in {source_label}, got {box_cmpc}")
    if overdensity.ndim != 3:
        raise ValueError(
            f"Expected 3D density/overdensity array in {source_label}, got shape {overdensity.shape}"
        )
    if x_hii.shape != overdensity.shape:
        raise ValueError(
            f"Expected x_HII shape {overdensity.shape} in {source_label}, got {x_hii.shape}"
        )
    ng = len(COSMO_8BAND_EDGES_EV) - 1
    if er_cgs.ndim != 4 or er_cgs.shape[0] != ng or er_cgs.shape[1:] != overdensity.shape:
        raise ValueError(
            f"Expected er_cgs shape ({ng}, {overdensity.shape[0]}, {overdensity.shape[1]}, "
            f"{overdensity.shape[2]}) in {source_label}, got {er_cgs.shape}"
        )


def load_pasta_volume_hdf5_snapshot(path: str) -> PastaVolumeSnapshot:
    """Loads a uniform/covering-grid Pasta-Volume 8-band radiation snapshot HDF5 archive."""
    with h5py.File(path, "r") as h5f:
        z = float(h5f.attrs["redshift"])
        box_cmpc = float(h5f.attrs.get("box_cmpc", 20.0))
        rho = np.asarray(h5f["density"][...], dtype=np.float64)
        mean_rho = max(float(np.mean(rho)), 1.0e-300)
        overden = rho / mean_rho
        x_hii = (
            np.asarray(h5f["x_HII"][...], dtype=np.float64)
            if "x_HII" in h5f
            else np.zeros_like(overden)
        )
        er_cgs = np.asarray(h5f["er_cgs"][...], dtype=np.float64)
        _validate_snapshot_arrays(overden, x_hii, er_cgs, box_cmpc, z, path)
    return PastaVolumeSnapshot(
        redshift=z, box_cmpc=box_cmpc, overdensity=overden, x_hii=x_hii, er_cgs=er_cgs
    )


def extract_environment_mean_er(
    snap: PastaVolumeSnapshot, r_smooth_cmpc: float = 2.0
) -> Dict[str, np.ndarray]:
    """Computes volume-weighted <E_{r,g}> [erg cm^-3] across void, mean, overdense, and global bins.

    Sub-Rydberg FUV/LW bands (g = 1, 2) average over neutral IGM cells (x_HII < 0.5) when
    available so H II region interiors do not bias the metagalactic neutral-IGM LW background.
    """
    _validate_snapshot_arrays(
        snap.overdensity,
        snap.x_hii,
        snap.er_cgs,
        snap.box_cmpc,
        snap.redshift,
        f"snapshot(z={snap.redshift})",
    )
    delta_2mpc = compute_tophat_smoothed_overdensity(
        snap.overdensity, box_cmpc=snap.box_cmpc, r_smooth_cmpc=r_smooth_cmpc
    )
    env_masks = {
        "void": delta_2mpc < 0.7,
        "mean": (delta_2mpc >= 0.7) & (delta_2mpc <= 2.0),
        "overdense": delta_2mpc > 2.0,
        "global": np.ones_like(delta_2mpc, dtype=bool),
    }
    neutral_igm = snap.x_hii < 0.5
    ng = snap.er_cgs.shape[0]
    out: Dict[str, np.ndarray] = {}

    for env, emask in env_masks.items():
        active = emask if np.any(emask) else env_masks["global"]
        active_neu = (active & neutral_igm) if np.any(active & neutral_igm) else active
        vec = np.zeros(ng, dtype=np.float64)
        for g in range(ng):
            sel = active_neu if g in (1, 2) else active
            vec[g] = float(np.mean(snap.er_cgs[g][sel]))
        out[env] = vec
    return out


def write_lw_j21_table(
    dest_path: str,
    redshifts_asc: np.ndarray,
    j21_asc: np.ndarray,
    env: str,
) -> None:
    with open(dest_path, "w", encoding="utf-8") as fh:
        fh.write(
            f"# Pasta-Volume 8-band exported Lyman-Werner background ({env} environment)\n"
            "# Columns: redshift (descending, matching Enzo LW_J21.in)   "
            "J21 [1e-21 erg cm^-2 s^-1 Hz^-1 sr^-1]\n"
        )
        for z, j21 in zip(redshifts_asc[::-1], j21_asc[::-1]):
            fh.write(f"{z:14.8e}  {max(0.0, float(j21)):16.10e}\n")


def write_hm12_photorates_table(
    dest_path: str,
    redshifts_asc: np.ndarray,
    rows_asc: Sequence[Dict[str, float]],
    env: str,
) -> None:
    # Note: InitializeHM12Photorates.C takes log10() of all 7 rate columns, so floor zeros at 1e-99.
    floor_val = 1.0e-99
    with open(dest_path, "w", encoding="utf-8") as fh:
        fh.write(
            f"# Pasta-Volume 8-band exported UV/X-ray background ({env} environment)\n"
            "# Columns: z  HI_i[1/s]  HI_h[eV/s]  HeI_i[1/s]  HeI_h[eV/s]  "
            "HeII_i[1/s]  HeII_h[eV/s]  Compton[eV/s]\n"
        )
        for z, r in zip(redshifts_asc, rows_asc):
            fh.write(
                f"{z:13.7e} {max(floor_val, r['k24']):15.9e} {max(floor_val, r['piHI_eV_s']):15.9e} "
                f"{max(floor_val, r['k26']):15.9e} {max(floor_val, r['piHeI_eV_s']):15.9e} "
                f"{max(floor_val, r['k25']):15.9e} {max(floor_val, r['piHeII_eV_s']):15.9e} "
                f"{max(floor_val, r['compton_eV_s']):15.9e}\n"
            )


def write_grackle_cloudy_uvb_hdf5(
    dest_path: str,
    template_h5: str | None,
    redshifts_asc: np.ndarray,
    rows_asc: Sequence[Dict[str, float]],
    env: str,
) -> None:
    if template_h5 and os.path.isfile(template_h5):
        shutil.copy2(template_h5, dest_path)
        mode = "r+"
    else:
        mode = "w"

    with h5py.File(dest_path, mode) as h5f:
        if "UVBRates" in h5f:
            del h5f["UVBRates"]
        uvb = h5f.create_group("UVBRates")
        info_bytes = np.bytes_(f"Pasta-Volume 8-band UVB ({env} environment)")
        uvb.create_dataset("Info", data=info_bytes)
        uvb.create_dataset("z", data=np.asarray(redshifts_asc, dtype=np.float64))

        chem = uvb.create_group("Chemistry")
        for kname in ("k24", "k25", "k26", "k27", "k28", "k29", "k30", "k31"):
            arr = np.array([r[kname] for r in rows_asc], dtype=np.float64)
            chem.create_dataset(kname, data=arr)

        pheat = uvb.create_group("Photoheating")
        pheat.create_dataset(
            "piHI", data=np.array([r["piHI_eV_s"] for r in rows_asc], dtype=np.float64)
        )
        pheat.create_dataset(
            "piHeI", data=np.array([r["piHeI_eV_s"] for r in rows_asc], dtype=np.float64)
        )
        pheat.create_dataset(
            "piHeII", data=np.array([r["piHeII_eV_s"] for r in rows_asc], dtype=np.float64)
        )

        fuv = uvb.create_group("FUV")
        fuv.create_dataset(
            "G0_Habing", data=np.array([r["G0_Habing"] for r in rows_asc], dtype=np.float64)
        )


def export_pasta_uvb_series(
    snapshots: Sequence[PastaVolumeSnapshot],
    outdir: str,
    template_cloudy_h5: str | None = None,
    sed_cfg: ReferenceSEDConfig = ReferenceSEDConfig(),
    r_smooth_cmpc: float = 2.0,
    lw_j21_mode: str = "spectral",
    xray_sec_ion: bool = False,
) -> Dict[str, Dict[str, str]]:
    """Exports LW_J21_<env>.in, hm12_photorates_<env>.dat, and CloudyData_UVB=PastaVolume_<env>.h5.

    lw_j21_mode controls how the Lyman-Werner J21 column in LW_J21_<env>.in is derived:
      - "spectral" (default): physical group-mean J21 = c*E_{r,LW}/(4*pi*Delta_nu_LW*1e-21)
        matching Spec §4.2 for Enzo RadiationShield = 3 and Pasta; differs by ~3.9% from
        Enzo's fixed k31 = 1.42e-12 * J21 conversion.
      - "rate_matched_enzo": J21 = k31_pasta / 1.42e-12 for < 1e-6 single-zone k31 closure
        when Enzo evaluates k31 = 1.42e-12 * J21.
      - "rate_matched_pasta": J21 = k31_pasta / 1.38e-12 matching Pasta's LW rate prefactor.
    """
    if not snapshots:
        raise ValueError("At least one PastaVolumeSnapshot is required")

    j21_mode_map = {
        "spectral": "J21_spectral",
        "rate_matched_enzo": "J21_enzo_rate_matched",
        "rate_matched_pasta": "J21_pasta_rate_matched",
    }
    if lw_j21_mode not in j21_mode_map:
        raise ValueError(
            f"Unsupported lw_j21_mode={lw_j21_mode!r}; expected one of {tuple(j21_mode_map)}"
        )

    sorted_snaps = sorted(snapshots, key=lambda s: s.redshift)
    z_asc = np.array([s.redshift for s in sorted_snaps], dtype=np.float64)
    if np.any(~np.isfinite(z_asc)) or np.any(z_asc < 0.0):
        raise ValueError(f"Snapshot redshifts must be finite and >= 0, got {z_asc.tolist()}")
    if z_asc.size >= 2 and np.any(np.diff(z_asc) <= 0.0):
        raise ValueError(f"Snapshot redshifts must be strictly distinct, got {z_asc.tolist()}")
    pg_table = PastaPhotoChemGroupTable(cfg=sed_cfg)

    env_er_series: Dict[str, List[np.ndarray]] = {env: [] for env in ENVIRONMENTS}
    for snap in sorted_snaps:
        means = extract_environment_mean_er(snap, r_smooth_cmpc=r_smooth_cmpc)
        for env in ENVIRONMENTS:
            env_er_series[env].append(means[env])

    out_path = Path(outdir).resolve()
    out_path.mkdir(parents=True, exist_ok=True)
    written: Dict[str, Dict[str, str]] = {}

    j21_key = j21_mode_map[lw_j21_mode]

    for env in ENVIRONMENTS:
        rows = [
            pg_table.evaluate_rates_from_er_cgs(er_vec, xray_sec_ion=xray_sec_ion)
            for er_vec in env_er_series[env]
        ]
        j21_arr = np.array([r[j21_key] for r in rows], dtype=np.float64)

        lw_file = str(out_path / f"LW_J21_{env}.in")
        hm12_file = str(out_path / f"hm12_photorates_{env}.dat")
        h5_file = str(out_path / f"CloudyData_UVB=PastaVolume_{env}.h5")

        write_lw_j21_table(lw_file, z_asc, j21_arr, env=env)
        write_hm12_photorates_table(hm12_file, z_asc, rows, env=env)
        write_grackle_cloudy_uvb_hdf5(h5_file, template_cloudy_h5, z_asc, rows, env=env)

        written[env] = {"lw_j21": lw_file, "hm12": hm12_file, "cloudy_h5": h5_file}

    return written


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshots", nargs="+", required=True, help="Input Pasta-Volume .h5 snapshots")
    parser.add_argument("--outdir", required=True, help="Output directory for exported Enzo/Grackle tables")
    parser.add_argument("--template-cloudy-h5", default=None, help="Template CloudyData_UVB=HM2012.h5 to clone /CoolingRates")
    parser.add_argument("--sed-type", default="blackbody_xray_powerlaw", help="Reference SED weight model")
    parser.add_argument("--bb-temp-k", type=float, default=5.0e4, help="Reference blackbody temperature [K]")
    parser.add_argument("--pl-index", type=float, default=1.5, help="X-ray power-law spectral index")
    parser.add_argument("--smooth-cmpc", type=float, default=2.0, help="Top-hat environment smoothing radius [cMpc]")
    parser.add_argument(
        "--lw-j21-mode",
        choices=("spectral", "rate_matched_enzo", "rate_matched_pasta"),
        default="spectral",
        help=(
            "LW J21 conversion convention: 'spectral' (default, physical group-mean J21 "
            "matching Spec §4.2 for Enzo RadiationShield=3 and Pasta; differs by ~3.9%% "
            "from Enzo's k31=1.42e-12*J21), 'rate_matched_enzo' (<1e-6 single-zone k31 "
            "closure with Enzo's 1.42e-12 prefactor), or 'rate_matched_pasta'."
        ),
    )
    parser.add_argument("--xray-sec-ion", action="store_true", help="Include RGS02 X-ray secondary ionization")
    args = parser.parse_args(argv)

    snaps = [load_pasta_volume_hdf5_snapshot(p) for p in args.snapshots]
    cfg = ReferenceSEDConfig(
        sed_type=args.sed_type, blackbody_t_k=args.bb_temp_k, powerlaw_index=args.pl_index
    )
    written = export_pasta_uvb_series(
        snapshots=snaps,
        outdir=args.outdir,
        template_cloudy_h5=args.template_cloudy_h5,
        sed_cfg=cfg,
        r_smooth_cmpc=args.smooth_cmpc,
        lw_j21_mode=args.lw_j21_mode,
        xray_sec_ion=args.xray_sec_ion,
    )
    for env, paths in written.items():
        print(f"[{env}] LW={paths['lw_j21']}  HM12={paths['hm12']}  H5={paths['cloudy_h5']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
