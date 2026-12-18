import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_kelvin_helmholtz

if __name__ == "__main__":
    plot_kelvin_helmholtz(annotate_grids=False)
