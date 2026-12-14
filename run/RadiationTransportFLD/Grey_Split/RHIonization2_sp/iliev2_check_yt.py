import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_iliev

if __name__ == "__main__":
    run_iliev(
        test_num=2, te=50, tol=0.003,
        backend="yt", make_plots=False, energy_field="Total_Energy",
    )
