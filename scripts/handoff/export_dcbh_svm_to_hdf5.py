#!/usr/bin/env python3
"""Export Pries & Wise (2026, arXiv:2511.08706) DCBH SVM models to HDF5.

Reads the 12 MIT-licensed scikit-learn ``SVC`` pickle models from
``bpries17/DCBH_SVM`` (https://github.com/bpries17/DCBH_SVM) via ``joblib``
and writes a single portable, rank-0-broadcastable HDF5 archive
(``pries_wise_2026_svm.h5``) consumed identically by Enzo 4.0 and Pasta.

Feature IDs, nonlinear transform IDs, and kernel IDs match the C++
evaluators in:
  - Enzo 4.0: ``src/enzo/star/DcbhSvmClassifier.{h,C}``
  - Pasta:    ``p_core/data_integrators/star_integrator/dcbh_svm_classifier.{hpp,cpp}``

Compatibility Note:
  Upstream pickles were trained with ``scikit-learn 1.5.1``. Re-exporting from
  the ``.pkl`` files requires ``scikit-learn < 1.11`` because ``scikit-learn >= 1.9``
  deprecates ``SVC.probA_`` and ``SVC.probB_`` for removal in ``1.11``.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import tempfile
from typing import Dict, List, Tuple

import h5py
import joblib
import numpy as np

# Exact feature schema matching bpries17/DCBH_SVM/grid_search/svm_grid_search_subset.py
FEATURE_SPECS: Dict[str, Tuple[int, int, float]] = {
    # name: (feature_id, transform_id, min_clamp)
    # transform_id:
    #   0 = log10(max(x, min_clamp))
    #   1 = log10(1 + |x|)
    #   2 = log10(1 + max(x, 0))
    #   3 = sign(x) in {-1, 0, +1}
    #   4 = log10(max(|1 + x|, min_clamp))
    "mass": (0, 0, 1.0e-20),
    "density": (1, 0, 1.0e-40),
    "temp": (2, 0, 1.0e-10),
    "metallicity": (3, 0, 1.0e-20),
    "H2_fraction": (4, 0, 1.0e-20),
    "rad_vel_sign": (5, 3, 0.0),
    "rad_vel": (6, 1, 0.0),
    "LW": (7, 0, 1.0e-40),
    "sp_gas": (8, 0, 1.0e-20),
    "sp_dm": (9, 0, 1.0e-20),
    "rms_vel": (10, 2, 0.0),
    "radial_mass_flux_sign": (11, 3, 0.0),
    "radial_mass_flux": (12, 1, 0.0),
    "av_dMdz_sign": (13, 3, 0.0),
    "av_dMdz": (14, 4, 1.0e-20),
    "stellar_mass": (15, 2, 0.0),
}

KERNEL_IDS: Dict[str, int] = {
    "linear": 0,
    "poly": 1,
    "rbf": 2,
}

DEFAULT_REPO_URL = "https://github.com/bpries17/DCBH_SVM.git"


def eval_exported_decision(
    x: np.ndarray,
    sv: np.ndarray,
    dual_coef: np.ndarray,
    kernel_type: int,
    degree: int,
    gamma: float,
    coef0: float,
    intercept: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Reference NumPy evaluation matching the C++ / Kokkos SVM evaluators.

    Returns ``(decision_score, gross_scale)`` where
    ``gross_scale = sum_i |dual_coef_i * K(s_i, x)| + |intercept|``.
    """
    if kernel_type == 0:  # linear
        kmat = sv @ x.T
    elif kernel_type == 1:  # poly: (gamma * (u . v) + coef0)^degree
        kmat = (gamma * (sv @ x.T) + coef0) ** degree
    elif kernel_type == 2:  # rbf: exp(-gamma * ||u - v||^2)
        sv_sq = np.sum(sv * sv, axis=1, keepdims=True)
        x_sq = np.sum(x * x, axis=1, keepdims=True).T
        dist_sq = np.maximum(0.0, sv_sq + x_sq - 2.0 * (sv @ x.T))
        kmat = np.exp(-gamma * dist_sq)
    else:
        raise ValueError(f"Unsupported kernel_type: {kernel_type}")
    weighted = dual_coef[:, None] * kmat
    dec = np.sum(weighted, axis=0) + intercept
    gross = np.sum(np.abs(weighted), axis=0) + abs(intercept)
    return dec, np.maximum(gross, 1.0)


def eval_exported_platt(dec: np.ndarray, prob_a: float, prob_b: float) -> np.ndarray:
    """LibSVM / scikit-learn Platt probability for class 1: 1 / (1 + exp(A*f + B))."""
    z = np.clip(prob_a * dec + prob_b, -700.0, 700.0)
    return 1.0 / (1.0 + np.exp(z))


def _resolve_models_dir(models_dir: str | None) -> tuple[str, str | None]:
    if models_dir is not None:
        if not os.path.isdir(models_dir):
            raise FileNotFoundError(f"Models directory does not exist: {models_dir}")
        return models_dir, None
    tmp_dir = tempfile.mkdtemp(prefix="dcbh_svm_export_")
    subprocess.run(
        ["git", "clone", "--depth", "1", DEFAULT_REPO_URL, tmp_dir],
        check=True,
    )
    return os.path.join(tmp_dir, "models"), tmp_dir


def export_models_to_hdf5(
    models_dir: str,
    out_path: str,
    verify_samples: int = 64,
    copy_to: List[str] | None = None,
) -> dict[str, dict[str, float]]:
    """Convert all model_*.pkl files in ``models_dir`` into one HDF5 bundle."""
    pkl_files = sorted(
        f for f in os.listdir(models_dir) if f.startswith("model_") and f.endswith(".pkl")
    )
    if not pkl_files:
        raise RuntimeError(f"No model_*.pkl files found in {models_dir}")

    out_dir = os.path.dirname(os.path.abspath(out_path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    rng = np.random.default_rng(20260101)
    stats: dict[str, dict[str, float]] = {}

    with h5py.File(out_path, "w") as h5f:
        h5f.attrs["source_paper"] = "Pries & Wise (2026), arXiv:2511.08706"
        h5f.attrs["source_repo"] = "https://github.com/bpries17/DCBH_SVM"
        h5f.attrs["license"] = "MIT"
        h5f.attrs["schema_version"] = np.int32(1)
        models_grp = h5f.create_group("Models")

        for fname in pkl_files:
            subset = fname[len("model_") : -len(".pkl")]
            full_path = os.path.join(models_dir, fname)
            clf = joblib.load(full_path)

            kernel_name = str(clf.kernel)
            if kernel_name not in KERNEL_IDS:
                raise ValueError(f"{fname}: unsupported kernel '{kernel_name}'")
            kernel_type = KERNEL_IDS[kernel_name]

            classes = np.asarray(clf.classes_)
            if classes.shape != (2,) or int(classes[0]) != 0 or int(classes[1]) != 1:
                raise ValueError(f"{fname}: expected binary classes [0, 1], got {classes}")

            feat_names = [str(n) for n in clf.feature_names_in_]
            feat_ids = np.empty(len(feat_names), dtype=np.int32)
            xform_ids = np.empty(len(feat_names), dtype=np.int32)
            min_clamps = np.empty(len(feat_names), dtype=np.float64)
            for idx, name in enumerate(feat_names):
                if name not in FEATURE_SPECS:
                    raise KeyError(f"{fname}: unknown feature '{name}'")
                fid, xid, clamp = FEATURE_SPECS[name]
                feat_ids[idx] = fid
                xform_ids[idx] = xid
                min_clamps[idx] = clamp

            sv = np.ascontiguousarray(clf.support_vectors_, dtype=np.float64)
            dual_coef = np.ascontiguousarray(clf.dual_coef_[0], dtype=np.float64)
            intercept = float(clf.intercept_[0])
            gamma = float(clf._gamma)
            coef0 = float(clf.coef0)
            degree = int(clf.degree) if kernel_type == 1 else 1
            has_platt = bool(getattr(clf, "probability", False))
            # scikit-learn >= 1.9 emits FutureWarning on probA_/probB_ (removal in 1.11);
            # re-export requires scikit-learn < 1.11 (upstream models trained with 1.5.1).
            prob_a = float(clf.probA_[0]) if has_platt else 0.0
            prob_b = float(clf.probB_[0]) if has_platt else 0.0

            # Sample realistic transformed test points around the support vectors
            sv_mean = np.mean(sv, axis=0)
            sv_std = np.maximum(np.std(sv, axis=0), 1.0e-3)
            x_test = sv_mean + rng.normal(0.0, 0.5, size=(verify_samples, sv.shape[1])) * sv_std
            # Ensure sign features remain strictly in {-1, +1}
            for j, xid in enumerate(xform_ids):
                if xid == 3:
                    x_test[:, j] = np.where(x_test[:, j] >= 0.0, 1.0, -1.0)

            sk_dec = np.asarray(clf.decision_function(x_test), dtype=np.float64)
            ex_dec, gross_scale = eval_exported_decision(
                x_test, sv, dual_coef, kernel_type, degree, gamma, coef0, intercept
            )
            max_abs_dec = float(np.max(np.abs(sk_dec - ex_dec)))
            max_rel_gross = float(np.max(np.abs(sk_dec - ex_dec) / gross_scale))
            if max_rel_gross >= 1.0e-13:
                raise RuntimeError(
                    f"{subset}: decision_function mismatch max_rel_gross={max_rel_gross:.3e} "
                    f"(max_abs={max_abs_dec:.3e})"
                )

            max_abs_prob = 0.0
            med_abs_prob = 0.0
            if has_platt:
                # For binary classes [0, 1], scikit-learn/libsvm stores (probA, probB)
                # for class 0 on -decision_function:
                #   P(class 0) = 1 / (1 + exp(-A * f + B))
                # so P(class 1) = 1 - P(class 0) = 1 / (1 + exp(A * f - B)).
                # Store (probA = A, probB = -B) so C++/Kokkos evaluates the single
                # formula P(DCBH) = 1 / (1 + exp(probA * f + probB)).
                # Note: libsvm's multiclass_probability / sigmoid_predict also uses
                # a ~0.0025 stopping tolerance and min_prob = 1e-7, so exact
                # analytical Platt agrees with predict_proba[:, 1] to median ~1e-7
                # and max ~3.5e-3.
                sk_prob = np.asarray(clf.predict_proba(x_test)[:, 1], dtype=np.float64)
                prob_b = -prob_b
                ex_prob = eval_exported_platt(ex_dec, prob_a, prob_b)
                abs_diff = np.abs(sk_prob - ex_prob)
                max_abs_prob = float(np.max(abs_diff))
                med_abs_prob = float(np.median(abs_diff))
                if max_abs_prob >= 5.0e-3:
                    raise RuntimeError(
                        f"{subset}: predict_proba mismatch max_abs={max_abs_prob:.3e} "
                        f"(median={med_abs_prob:.3e})"
                    )

            grp = models_grp.create_group(subset)
            grp.create_dataset("support_vectors", data=sv)
            grp.create_dataset("dual_coef", data=dual_coef)
            grp.create_dataset("feature_ids", data=feat_ids)
            grp.create_dataset("transform_ids", data=xform_ids)
            grp.create_dataset("feature_min_clamp", data=min_clamps)
            grp.create_dataset(
                "feature_names",
                data=np.array(feat_names, dtype=h5py.string_dtype(encoding="utf-8")),
            )
            grp.attrs["kernel_name"] = kernel_name
            grp.attrs["kernel_type"] = np.int32(kernel_type)
            grp.attrs["degree"] = np.int32(degree)
            grp.attrs["gamma"] = np.float64(gamma)
            grp.attrs["coef0"] = np.float64(coef0)
            grp.attrs["intercept"] = np.float64(intercept)
            grp.attrs["has_platt"] = np.int32(1 if has_platt else 0)
            grp.attrs["probA"] = np.float64(prob_a)
            grp.attrs["probB"] = np.float64(prob_b)
            grp.attrs["n_sv"] = np.int32(sv.shape[0])
            grp.attrs["n_features"] = np.int32(sv.shape[1])

            stats[subset] = {
                "n_sv": float(sv.shape[0]),
                "n_features": float(sv.shape[1]),
                "max_rel_gross": max_rel_gross,
                "max_abs_prob": max_abs_prob,
                "med_abs_prob": med_abs_prob,
            }

    if copy_to:
        for dst in copy_to:
            dst_dir = os.path.dirname(os.path.abspath(dst))
            if dst_dir:
                os.makedirs(dst_dir, exist_ok=True)
            shutil.copy2(out_path, dst)

    return stats


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Export Pries & Wise (2026) DCBH SVM models to HDF5."
    )
    parser.add_argument(
        "--models-dir",
        type=str,
        default=None,
        help="Path to bpries17/DCBH_SVM/models (clones upstream repo if omitted).",
    )
    parser.add_argument(
        "--out",
        type=str,
        default="input/pries_wise_2026_svm.h5",
        help="Output HDF5 bundle path.",
    )
    parser.add_argument(
        "--copy-to",
        type=str,
        nargs="*",
        default=None,
        help="Optional extra destination paths for identical copies.",
    )
    args = parser.parse_args()

    models_dir, tmp_dir = _resolve_models_dir(args.models_dir)
    try:
        stats = export_models_to_hdf5(models_dir, args.out, copy_to=args.copy_to)
    finally:
        if tmp_dir is not None:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    print(f"Exported {len(stats)} SVM models to {args.out}:")
    for name, info in stats.items():
        print(
            f"  {name:34s}  n_sv={int(info['n_sv']):4d}  n_feat={int(info['n_features']):2d}  "
            f"max_rel_gross={info['max_rel_gross']:.2e}  "
            f"med_prob={info['med_abs_prob']:.2e}  max_prob={info['max_abs_prob']:.2e}"
        )


if __name__ == "__main__":
    main()
