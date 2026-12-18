import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_zeldovich_pancake

if __name__ == "__main__":
    plot_zeldovich_pancake(
        "AMRZeldovichPancake.png",
        include_by=False,
        xlim=None,
        velocity_km_s=True,
    )
