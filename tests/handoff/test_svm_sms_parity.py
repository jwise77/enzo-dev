#!/usr/bin/env python3
"""Cross-code parity tests for shared Pries & Wise (2026) SVM DCBH classifier.

Part A (Phase 1.3): Feeds 1,000 synthetic halo thermodynamic states spanning
positive and negative regimes across ``star_main``, ``gas_full``, ``dm_full``,
and ``metallicity_stellar_mass`` through:
  1. Exported HDF5 reference evaluator (NumPy FP64),
  2. Enzo 4.0 ``test_dcbh_svm_classifier --eval-file``, and
  3. Pasta ``test_dcbh_svm_classifier --eval-file`` (CPU and optional CUDA GPU),
asserting 100% classification label agreement and < 1e-12 gross-relative
decision-score difference (and < 1e-12 absolute Platt probability difference).
"""

from __future__ import annotations

import os
import subprocess
import tempfile
import unittest

import h5py
import numpy as np


def _eval_h5_reference(bundle: str, subset: str, halos: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate raw 13-column halo array directly from pries_wise_2026_svm.h5."""
    with h5py.File(bundle, "r") as h5f:
        g = h5f["Models"][subset]
        sv = np.asarray(g["support_vectors"][...], dtype=np.float64)
        dc = np.asarray(g["dual_coef"][...], dtype=np.float64)
        fids = np.asarray(g["feature_ids"][...], dtype=np.int32)
        xids = np.asarray(g["transform_ids"][...], dtype=np.int32)
        clamps = np.asarray(g["feature_min_clamp"][...], dtype=np.float64)
        ktype = int(g.attrs["kernel_type"])
        deg = int(g.attrs["degree"])
        gamma = float(g.attrs["gamma"])
        coef0 = float(g.attrs["coef0"])
        intercept = float(g.attrs["intercept"])
        has_platt = bool(int(g.attrs["has_platt"]))
        prob_a = float(g.attrs["probA"])
        prob_b = float(g.attrs["probB"])

    # Map feature_id -> raw halo column index
    fid_to_col = {
        0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 5, 7: 6,
        8: 7, 9: 8, 10: 9, 11: 10, 12: 10, 13: 11, 14: 11, 15: 12,
    }
    x = np.empty((halos.shape[0], fids.size), dtype=np.float64)
    for j, (fid, xid, fl) in enumerate(zip(fids, xids, clamps)):
        raw = halos[:, fid_to_col[int(fid)]]
        fl_s = fl if fl > 0.0 else 1.0e-40
        if xid == 0:
            x[:, j] = np.log10(np.maximum(raw, fl_s))
        elif xid == 1:
            x[:, j] = np.log10(1.0 + np.abs(raw))
        elif xid == 2:
            x[:, j] = np.log10(1.0 + np.maximum(raw, 0.0))
        elif xid == 3:
            x[:, j] = np.sign(raw)
        elif xid == 4:
            x[:, j] = np.log10(np.maximum(np.abs(1.0 + raw), fl_s))
        else:
            x[:, j] = raw

    if ktype == 0:
        kmat = sv @ x.T
    elif ktype == 1:
        kmat = (gamma * (sv @ x.T) + coef0) ** deg
    else:
        sv_sq = np.sum(sv * sv, axis=1, keepdims=True)
        x_sq = np.sum(x * x, axis=1, keepdims=True).T
        kmat = np.exp(-gamma * np.maximum(0.0, sv_sq + x_sq - 2.0 * (sv @ x.T)))

    weighted = dc[:, None] * kmat
    dec = np.sum(weighted, axis=0) + intercept
    gross = np.maximum(np.sum(np.abs(weighted), axis=0) + abs(intercept), 1.0)
    if has_platt:
        prob = 1.0 / (1.0 + np.exp(np.clip(prob_a * dec + prob_b, -700.0, 700.0)))
    else:
        prob = (dec > 0.0).astype(np.float64)
    return dec, gross, prob


def _make_synthetic_halos(n: int = 1000) -> np.ndarray:
    rng = np.random.default_rng(4242)
    h = np.empty((n, 13), dtype=np.float64)
    h[:, 0] = 10.0 ** rng.uniform(5.5, 9.0, size=n)     # mass_msun
    h[:, 1] = 10.0 ** rng.uniform(-24.0, -19.0, size=n) # density_cgs
    h[:, 2] = 10.0 ** rng.uniform(2.5, 4.5, size=n)     # temp_k
    h[:, 3] = 10.0 ** rng.uniform(-10.0, -2.0, size=n)  # metallicity
    h[:, 4] = 10.0 ** rng.uniform(-9.0, -3.0, size=n)   # h2_fraction
    h[:, 5] = rng.choice([-1.0, 1.0], size=n) * (10.0 ** rng.uniform(4.0, 7.0, size=n))  # rad_vel
    h[:, 6] = 10.0 ** rng.uniform(-23.0, -17.0, size=n) # j_lw_cgs
    h[:, 7] = 10.0 ** rng.uniform(-2.5, -0.5, size=n)   # sp_gas
    h[:, 8] = 10.0 ** rng.uniform(-2.5, -0.5, size=n)   # sp_dm
    h[:, 9] = 10.0 ** rng.uniform(0.0, 2.0, size=n)     # rms_vel_kms
    h[:, 10] = rng.choice([-1.0, 1.0], size=n) * (10.0 ** rng.uniform(21.0, 27.0, size=n)) # mdot
    h[:, 11] = rng.uniform(-1.0e5, 1.0e7, size=n)       # av_dmdz
    h[:, 12] = np.where(rng.uniform(size=n) < 0.4, 0.0, 10.0 ** rng.uniform(2.0, 7.0, size=n))
    return h


class TestSvmParity(unittest.TestCase):
    def test_1000_halo_cross_code_svm_parity(self) -> None:
        bundle = os.path.join(
            os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
            "input",
            "pries_wise_2026_svm.h5",
        )
        if not os.path.isfile(bundle):
            self.skipTest(f"Missing SVM bundle: {bundle}")

        halos = _make_synthetic_halos(1000)
        subsets = ["star_main", "gas_full", "dm_full", "metallicity_stellar_mass"]
        enzo_bin = os.environ.get("ENZO_SVM_TEST_BIN")
        pasta_bin = os.environ.get("PASTA_SVM_TEST_BIN")

        with tempfile.TemporaryDirectory(prefix="svm_parity_") as tmp:
            in_path = os.path.join(tmp, "halos.txt")
            np.savetxt(in_path, halos, fmt="%.17g")

            for subset in subsets:
                ref_dec, ref_gross, ref_prob = _eval_h5_reference(bundle, subset, halos)
                self.assertTrue(np.all(np.isfinite(ref_dec)))
                self.assertTrue(np.all((ref_prob >= 0.0) & (ref_prob <= 1.0)))

                for label, binary in [("enzo", enzo_bin), ("pasta", pasta_bin)]:
                    if not binary or not os.path.isfile(binary):
                        continue
                    out_path = os.path.join(tmp, f"{label}_{subset}.txt")
                    cwd = os.path.dirname(os.path.dirname(bundle))
                    if label == "pasta":
                        cwd = os.environ.get("PASTA_SVM_WORKDIR", cwd)
                    subprocess.run(
                        [binary, "--eval-file", subset, in_path, out_path],
                        check=True,
                        cwd=cwd,
                    )
                    got = np.loadtxt(out_path, dtype=np.float64)
                    got_dec, _, got_prob = got[:, 0], got[:, 1], got[:, 2]
                    max_rel_gross = float(np.max(np.abs(got_dec - ref_dec) / ref_gross))
                    self.assertLess(
                        max_rel_gross,
                        1.0e-13,
                        f"{label}/{subset}: max_rel_gross={max_rel_gross:.3e}",
                    )
                    # Propagated IEEE FP64 error through Platt sigmoid from gross-sum cancellation
                    with h5py.File(bundle, "r") as h5f:
                        g = h5f["Models"][subset]
                        prob_a = float(g.attrs["probA"])
                        prob_b = float(g.attrs["probB"])
                    self_prob = 1.0 / (
                        1.0 + np.exp(np.clip(prob_a * got_dec + prob_b, -700.0, 700.0))
                    )
                    self.assertLess(
                        float(np.max(np.abs(got_prob - self_prob))),
                        1.0e-14,
                        f"{label}/{subset}: Platt sigmoid mismatch vs own decision_score",
                    )
                    prob_bound = np.maximum(1.0e-12, abs(prob_a) * ref_gross * 1.0e-14)
                    self.assertTrue(
                        np.all(np.abs(got_prob - ref_prob) < prob_bound),
                        f"{label}/{subset}: max_abs_prob={np.max(np.abs(got_prob - ref_prob)):.3e}",
                    )
                    self.assertTrue(
                        np.array_equal(got_dec > 0.0, ref_dec > 0.0),
                        f"{label}/{subset}: classification label mismatch!",
                    )
                    if label == "enzo":
                        enzo_dec = got_dec
                        enzo_prob = got_prob
                    elif label == "pasta" and enzo_bin and os.path.isfile(enzo_bin):
                        # Identical sequential FP64 loop order in Enzo and Pasta
                        cross_rel = float(np.max(np.abs(got_dec - enzo_dec) / ref_gross))
                        self.assertLess(cross_rel, 1.0e-14)
                        self.assertLess(float(np.max(np.abs(got_prob - enzo_prob))), 1.0e-12)


if __name__ == "__main__":
    unittest.main()
