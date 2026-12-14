import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_cooling_curve_suite

if __name__ == "__main__":
    plot_cooling_curve_suite("Cloudy", sort_by_temperature=False)
