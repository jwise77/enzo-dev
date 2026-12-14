import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_mhd_sedov_2d

if __name__ == "__main__":
    plot_mhd_sedov_2d(
        "SedovBlast-MHD-2D-Fryxell",
        dumpid="0011",
        fields=('Density', 'Pressure'),
        center=[0.5, 0.5, 0.5],
        add_ray=True,
    )
