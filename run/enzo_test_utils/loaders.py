"""Dataset loaders, answer-testing helpers, and HDF5/parameter readers."""

import os
import shlex
import numpy as np


def resolve_test_paths(module_file, pf_name=None):
    """Return (dir_name, pf_name) for an Enzo test script."""
    dir_name = os.path.dirname(os.path.abspath(module_file))
    if pf_name is None:
        pf_name = os.path.basename(dir_name) + ".enzo"
    return dir_name, pf_name


def load_final_output(pf_name, dir_name, find_outputs=True):
    """Load the final dataset from an Enzo simulation time series."""
    from yt.utilities.answer_testing.framework import sim_dir_load

    sim = sim_dir_load(pf_name, path=dir_name, find_outputs=find_outputs)
    sim.get_time_series()
    return sim[-1]


def get_answer_tolerance():
    """Return yt's configured integer answer_testing_tolerance."""
    from yt.config import ytcfg

    return ytcfg.get("yt", "answer_testing_tolerance")


def get_answer_rtol():
    """Return relative tolerance 10**(-answer_testing_tolerance)."""
    return 10.0 ** (-get_answer_tolerance())


def compute_slice_frb_metrics(
    ds,
    field,
    axis=2,
    coord=0.5,
    bounds=(0.0, 1.0, 0.0, 1.0),
    resolution=(200, 200),
    antialias=True,
):
    """Return [mean, std, min, max] of a FixedResolutionBuffer slice."""
    import yt

    sl = ds.slice(axis, coord)
    frb = yt.FixedResolutionBuffer(sl, bounds, resolution, antialias=antialias)
    data = frb[field]
    return np.array([data.mean(), data.std(), data.min(), data.max()])


def parse_enzo_param_file(path, vector_keys=()):
    """Parse key = value lines from an Enzo parameter or .rtmodule file.

    Returns a dict mapping parameter names to float (scalar) or list of floats
    (for keys in vector_keys or lines with multiple trailing values).
    """
    vector_set = set(vector_keys)
    params = {}
    with open(path, "r") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or "=" not in stripped:
                continue
            lhs, rhs = stripped.split("=", 1)
            key = lhs.strip()
            tokens = shlex.split(rhs)
            if not tokens:
                continue
            if key in vector_set or len(tokens) > 1:
                try:
                    params[key] = [float(tok) for tok in tokens]
                except ValueError:
                    params[key] = tokens
            else:
                try:
                    params[key] = float(tokens[0])
                except ValueError:
                    params[key] = tokens[0]
    return params


def load_hdf5_grid_field(hfile, field, grid="Grid00000001"):
    """Load a 3D dataset as a NumPy array from an Enzo HDF5 cpu file."""
    import h5py

    with h5py.File(hfile, "r") as fh:
        dset = fh.get(f"/{grid}/{field}")
        if dset is None:
            raise KeyError(f"Dataset /{grid}/{field} not found in {hfile}")
        return np.array(dset)
