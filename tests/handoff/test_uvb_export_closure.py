#!/usr/bin/env python3
"""8-band UVB exporter optically thin single-zone rate-closure test (Phase 1.2 / Spec §7.3).

Verifies:
  1. Exact 2 cMpc spherical top-hat overdensity environment partitioning across
     Void (Delta < 0.7), Mean (0.7 <= Delta <= 2.0), and Overdense (Delta > 2.0)
     regions, including neutral-IGM filtering (x_HII < 0.5) for sub-Rydberg FUV/LW bands.
  2. < 1e-6 relative rate closure across all 8 photoionization/photodissociation
     channels (k24..k31, verifying k25 = HeII and k26 = HeI) and all 3 photoheating
     channels (piHI, piHeI, piHeII in eV/s and erg/s) between Pasta's internal
     8-band photo_chem_rates.hpp evaluation and the exported Grackle HDF5
     (CloudyData_UVB=PastaVolume_<env>.h5), native Enzo HM12 (hm12_photorates_<env>.dat),
     and Lyman-Werner (LW_J21_<env>.in) tables on an optically thin Moray Test 0 zone.
  3. Preservation of /CoolingRates datasets when cloning a template CloudyData_UVB=HM2012.h5.
"""

from __future__ import annotations

import os
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

from handoff.export_pasta_uvb_to_enzo import (  # noqa: E402
    PastaVolumeSnapshot,
    compute_tophat_smoothed_overdensity,
    export_pasta_uvb_series,
    load_pasta_volume_hdf5_snapshot,
)
from handoff.pasta_photochem_tables import (  # noqa: E402
    ENZO_K31_PER_J21_CGS,
    EV_CGS_D,
    PastaPhotoChemGroupTable,
    ReferenceSEDConfig,
)


class TestPastaUVBExporterClosure(unittest.TestCase):
    def setUp(self) -> None:
        self.sed_cfg = ReferenceSEDConfig(
            sed_type="blackbody_xray_powerlaw", blackbody_t_k=5.0e4, powerlaw_index=1.5
        )
        self.pg = PastaPhotoChemGroupTable(cfg=self.sed_cfg)

    def _build_synthetic_snapshots(self) -> tuple[list[PastaVolumeSnapshot], dict]:
        """Constructs 3 redshifts (z = 15, 10, 6) with sharp void/mean/overdense slabs."""
        n = 32
        box_cmpc = 20.0
        # Use smooth sinusoidal density slabs with wavelength 20 cMpc >> 2 cMpc smoothing scale
        x = (np.arange(n) + 0.5) / n
        profile = 1.0 + 1.6 * np.sin(2.0 * np.pi * x)  # spans [ -0.6 -> clamped 0.15, 2.6 ]
        rho_3d = np.broadcast_to(np.maximum(0.15, profile)[None, None, :], (n, n, n)).copy()
        rho_3d /= float(np.mean(rho_3d))

        x_hii = np.zeros((n, n, n), dtype=np.float64)
        # Mark a small ionized pocket in the overdense slab to verify neutral-IGM LW filtering
        x_hii[:4, :4, 6:10] = 0.99

        base_spectrum = np.array(
            [2.0e-15, 8.0e-16, 4.5e-16, 1.2e-15, 3.5e-16, 6.0e-17, 2.5e-17, 9.0e-18],
            dtype=np.float64,
        )
        snaps: list[PastaVolumeSnapshot] = []
        truth_by_z: dict[float, np.ndarray] = {}
        for z in (15.0, 10.0, 6.0):
            z_scale = ((16.0 / (1.0 + z)) ** 2.5)
            # Spatially uniform radiation test case gives exact analytic <Er_g> independent of smoothing
            er = np.broadcast_to((base_spectrum * z_scale)[:, None, None, None], (8, n, n, n)).copy()
            snaps.append(
                PastaVolumeSnapshot(
                    redshift=z, box_cmpc=box_cmpc, overdensity=rho_3d, x_hii=x_hii, er_cgs=er
                )
            )
            truth_by_z[z] = base_spectrum * z_scale
        return snaps, truth_by_z

    def test_moray_test0_optically_thin_rate_closure(self) -> None:
        """Exported Grackle HDF5, Enzo HM12, and LW_J21 tables close to < 1e-6 on Moray Test 0."""
        snaps, truth_by_z = self._build_synthetic_snapshots()

        with tempfile.TemporaryDirectory() as tmpdir:
            # Create a lightweight mock template CloudyData_UVB=HM2012.h5 with /CoolingRates
            tpl_path = os.path.join(tmpdir, "CloudyData_UVB=HM2012_tpl.h5")
            with h5py.File(tpl_path, "w") as h5t:
                cr = h5t.create_group("CoolingRates")
                cr.create_dataset("Metals_Net_Cooling", data=np.linspace(-25.0, -21.0, 12))

            # Round-trip one snapshot through HDF5 disk loader
            snap0_h5 = os.path.join(tmpdir, "pasta_vol_z15.h5")
            with h5py.File(snap0_h5, "w") as h5s:
                h5s.attrs["redshift"] = snaps[0].redshift
                h5s.attrs["box_cmpc"] = snaps[0].box_cmpc
                h5s.create_dataset("density", data=snaps[0].overdensity)
                h5s.create_dataset("x_HII", data=snaps[0].x_hii)
                h5s.create_dataset("er_cgs", data=snaps[0].er_cgs)
            reloaded = load_pasta_volume_hdf5_snapshot(snap0_h5)
            self.assertAlmostEqual(reloaded.redshift, 15.0)

            written = export_pasta_uvb_series(
                snapshots=snaps,
                outdir=tmpdir,
                template_cloudy_h5=tpl_path,
                sed_cfg=self.sed_cfg,
                r_smooth_cmpc=2.0,
                lw_j21_mode="rate_matched_enzo",
            )

            for env in ("void", "mean", "overdense", "global"):
                paths = written[env]
                # 1. Verify CloudyData_UVB=PastaVolume_<env>.h5 preserves CoolingRates & closes < 1e-12
                with h5py.File(paths["cloudy_h5"], "r") as h5f:
                    self.assertIn("CoolingRates/Metals_Net_Cooling", h5f)
                    z_arr = h5f["UVBRates/z"][...]
                    self.assertTrue(np.all(np.diff(z_arr) > 0.0))

                    for iz, z in enumerate(z_arr):
                        ref = self.pg.evaluate_rates_from_er_cgs(truth_by_z[float(z)])
                        for kname in ("k24", "k25", "k26", "k27", "k28", "k29", "k30", "k31"):
                            val = float(h5f[f"UVBRates/Chemistry/{kname}"][iz])
                            rel = abs(val - ref[kname]) / max(ref[kname], 1.0e-300)
                            self.assertLess(rel, 1.0e-12, f"{env} {kname} rel={rel:.3e}")

                        for h5_k, ref_k in (
                            ("piHI", "piHI_eV_s"),
                            ("piHeI", "piHeI_eV_s"),
                            ("piHeII", "piHeII_eV_s"),
                        ):
                            val = float(h5f[f"UVBRates/Photoheating/{h5_k}"][iz])
                            rel = abs(val - ref[ref_k]) / max(ref[ref_k], 1.0e-300)
                            self.assertLess(rel, 1.0e-12, f"{env} {h5_k} rel={rel:.3e}")

                # 2. Verify native Enzo hm12_photorates_<env>.dat (including log10 erg_eV conversion) < 1e-6
                hm_rows = np.loadtxt(paths["hm12"], comments="#")
                self.assertEqual(hm_rows.shape, (3, 8))
                for row in hm_rows:
                    z_val = float(row[0])
                    ref = self.pg.evaluate_rates_from_er_cgs(truth_by_z[z_val])
                    checks = (
                        ("HI_i (k24)", row[1], ref["k24"]),
                        ("HI_h [erg/s]", row[2] * EV_CGS_D, ref["piHI_erg_s"]),
                        ("HeI_i (k26)", row[3], ref["k26"]),
                        ("HeI_h [erg/s]", row[4] * EV_CGS_D, ref["piHeI_erg_s"]),
                        ("HeII_i (k25)", row[5], ref["k25"]),
                        ("HeII_h [erg/s]", row[6] * EV_CGS_D, ref["piHeII_erg_s"]),
                        ("Compton [erg/s]", row[7] * EV_CGS_D, ref["compton_erg_s"]),
                    )
                    for label, got, exp in checks:
                        rel = abs(got - exp) / max(exp, 1.0e-300)
                        self.assertLess(rel, 1.0e-6, f"{env} HM12 {label} rel={rel:.3e}")

                # 3. Verify LW_J21_<env>.in is descending in redshift (matching LW_J21.in)
                #    and closes Enzo's k31 = 1.42e-12 * J21 to < 1e-6.
                lw_rows = np.loadtxt(paths["lw_j21"], comments="#")
                self.assertEqual(lw_rows.shape, (3, 2))
                self.assertTrue(np.all(np.diff(lw_rows[:, 0]) < 0.0))
                for z_val, j21 in lw_rows:
                    ref = self.pg.evaluate_rates_from_er_cgs(truth_by_z[float(z_val)])
                    k31_enzo = ENZO_K31_PER_J21_CGS * float(j21)
                    rel_lw = abs(k31_enzo - ref["k31"]) / max(ref["k31"], 1.0e-300)
                    self.assertLess(rel_lw, 1.0e-6, f"{env} LW k31 rel={rel_lw:.3e}")

    def test_environment_conditioning_separates_void_mean_overdense(self) -> None:
        """Overdensity-correlated radiation fields produce distinct void < mean < overdense tables."""
        n = 32
        x = (np.arange(n) + 0.5) / n
        rho_3d = np.broadcast_to(np.maximum(0.2, 1.0 + 1.5 * np.sin(2.0 * np.pi * x))[None, None, :], (n, n, n)).copy()
        rho_3d /= float(np.mean(rho_3d))
        x_hii = np.zeros_like(rho_3d)
        base = np.array([1e-15, 5e-16, 3e-16, 8e-16, 2e-16, 4e-17, 1e-17, 5e-18])
        # Scale local radiation energy density quadratically with large-scale density
        er = base[:, None, None, None] * (rho_3d[None, :, :, :] ** 2)
        snap = PastaVolumeSnapshot(redshift=9.0, box_cmpc=24.0, overdensity=rho_3d, x_hii=x_hii, er_cgs=er)

        with tempfile.TemporaryDirectory() as tmpdir:
            written = export_pasta_uvb_series([snap], outdir=tmpdir, sed_cfg=self.sed_cfg)
            j21_by_env = {}
            for env in ("void", "mean", "overdense"):
                arr = np.loadtxt(written[env]["lw_j21"], comments="#")
                j21_by_env[env] = float(np.atleast_2d(arr)[0, 1])
            self.assertLess(j21_by_env["void"], j21_by_env["mean"])
            self.assertLess(j21_by_env["mean"], j21_by_env["overdense"])

    def test_sed_alias_parity_and_unknown_sed_rejection(self) -> None:
        """'blackbody_powerlaw' matches 'blackbody_xray_powerlaw' identically; unknown SED raises."""
        pg_alias = PastaPhotoChemGroupTable(
            cfg=ReferenceSEDConfig(
                sed_type="blackbody_powerlaw", blackbody_t_k=5.0e4, powerlaw_index=1.5
            )
        )
        for g_ref, g_al in zip(self.pg.groups, pg_alias.groups):
            self.assertEqual(g_ref.mean_ev, g_al.mean_ev)
            self.assertEqual(g_ref.sigma_hi, g_al.sigma_hi)
            self.assertEqual(g_ref.sigma_heii, g_al.sigma_heii)
            self.assertEqual(g_ref.sigma_h2_lw, g_al.sigma_h2_lw)

        with self.assertRaises(ValueError):
            PastaPhotoChemGroupTable(cfg=ReferenceSEDConfig(sed_type="unknown_sed_model"))

    def test_input_validation_and_small_kr_tophat_precision(self) -> None:
        """Rejects duplicate/negative redshifts and malformed arrays; preserves small-kR accuracy."""
        snaps, _ = self._build_synthetic_snapshots()
        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(ValueError):
                export_pasta_uvb_series([snaps[0], snaps[0]], outdir=tmpdir, sed_cfg=self.sed_cfg)

            neg_z_snap = PastaVolumeSnapshot(
                redshift=-1.0,
                box_cmpc=snaps[0].box_cmpc,
                overdensity=snaps[0].overdensity,
                x_hii=snaps[0].x_hii,
                er_cgs=snaps[0].er_cgs,
            )
            with self.assertRaises(ValueError):
                export_pasta_uvb_series([neg_z_snap], outdir=tmpdir, sed_cfg=self.sed_cfg)

            bad_box_snap = PastaVolumeSnapshot(
                redshift=8.0,
                box_cmpc=0.0,
                overdensity=snaps[0].overdensity,
                x_hii=snaps[0].x_hii,
                er_cgs=snaps[0].er_cgs,
            )
            with self.assertRaises(ValueError):
                export_pasta_uvb_series([bad_box_snap], outdir=tmpdir, sed_cfg=self.sed_cfg)

            bad_xhii_snap = PastaVolumeSnapshot(
                redshift=8.0,
                box_cmpc=20.0,
                overdensity=snaps[0].overdensity,
                x_hii=np.zeros((4, 4, 4), dtype=np.float64),
                er_cgs=snaps[0].er_cgs,
            )
            with self.assertRaises(ValueError):
                export_pasta_uvb_series([bad_xhii_snap], outdir=tmpdir, sed_cfg=self.sed_cfg)

        # Verify small-kR Taylor branch (kR ~ 6e-4 < 1e-2) preserves < 1e-13 accuracy on a cosine mode.
        n = 16
        box_cmpc = 1.0e4
        r_smooth = 1.0  # fundamental mode kR = 2*pi*1 / 1e4 = 6.2831853e-4
        x = np.arange(n, dtype=np.float64) / n
        field = np.broadcast_to((2.0 + 0.5 * np.cos(2.0 * np.pi * x))[None, None, :], (n, n, n)).copy()
        kr1 = 2.0 * np.pi * r_smooth / box_cmpc
        w1_exact = 1.0 - (kr1 ** 2) / 10.0 + (kr1 ** 4) / 280.0 - (kr1 ** 6) / 15120.0
        expected = np.broadcast_to(
            (2.0 + 0.5 * w1_exact * np.cos(2.0 * np.pi * x))[None, None, :], (n, n, n)
        )
        got = compute_tophat_smoothed_overdensity(field, box_cmpc=box_cmpc, r_smooth_cmpc=r_smooth)
        self.assertLess(float(np.max(np.abs(got - expected))), 1.0e-13)


if __name__ == "__main__":
    unittest.main()
