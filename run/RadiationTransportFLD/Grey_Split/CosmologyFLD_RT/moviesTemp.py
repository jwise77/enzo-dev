import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_cosmology_fld_movie

if __name__ == "__main__":
    run_cosmology_fld_movie(
        "Temperature",
        "Log Temp (K)",
        clim=(1.0, 7.0),
    )
