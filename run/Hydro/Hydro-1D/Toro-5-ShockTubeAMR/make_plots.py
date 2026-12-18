import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_shock_tube_comparison

PROBLEM_NAME = "Toro-5-ShockTubeAMR"
EXACT_SOLUTION = "./Toro-5-ShockTube_t=0.012_exact.txt"
PANEL_AXES = {'Density': [0, 1, 0.0, 7.0], 'x-velocity': [0, 1, -25.0, 5.0], 'Pressure': [0, 1, -100.0, 1100.0], 'InternalEnergy': [0, 1, -100.0, 2600.0]}
ERROR_POSITIONS = {'Density': (0.1, 6.5), 'x-velocity': (0.3, -15.0), 'Pressure': (0.4, 1000.0), 'InternalEnergy': (0.1, 800.0)}

if __name__ == "__main__":
    plot_shock_tube_comparison(
        PROBLEM_NAME, EXACT_SOLUTION, PANEL_AXES, ERROR_POSITIONS
    )
