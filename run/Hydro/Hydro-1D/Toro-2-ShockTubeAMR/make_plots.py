import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_shock_tube_comparison

PROBLEM_NAME = "Toro-2-ShockTubeAMR"
EXACT_SOLUTION = "./Toro-2-ShockTube_t=0.15_exact.txt"
PANEL_AXES = {'Density': [0, 1, -0.1, 1.1], 'x-velocity': [0, 1, -2.1, 2.1], 'Pressure': [0, 1, -0.1, 0.5], 'InternalEnergy': [0, 1, 0.0, 1.2]}
ERROR_POSITIONS = {'Density': (0.3, 1.0), 'x-velocity': (0.1, 1.7), 'Pressure': (0.25, 0.45), 'InternalEnergy': (0.25, 1.1)}

if __name__ == "__main__":
    plot_shock_tube_comparison(
        PROBLEM_NAME, EXACT_SOLUTION, PANEL_AXES, ERROR_POSITIONS
    )
