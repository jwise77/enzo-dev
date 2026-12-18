import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_shapiro_giroux

if __name__ == "__main__":
    run_shapiro_giroux(q0=0.05, te=17, tol=0.01, backend="yt", make_plots=False)
