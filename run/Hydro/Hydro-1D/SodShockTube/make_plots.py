import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_shock_tube_comparison

PROBLEM_NAME = "SodShockTube"
EXACT_SOLUTION = "./SodShockTube_t=0.25_exact.txt"
PANEL_AXES = {'Density': [0, 1, 0, 1.1], 'x-velocity': [0, 1, -0.1, 1.1], 'Pressure': [0, 1, 0, 1.1], 'InternalEnergy': [0, 1, 1.5, 3.1]}
ERROR_POSITIONS = {'Density': (0.45, 1.0), 'x-velocity': (0.4, 0.3), 'Pressure': (0.45, 1.0), 'InternalEnergy': (0.1, 2.95)}

if __name__ == "__main__":
    plot_shock_tube_comparison(
        PROBLEM_NAME, EXACT_SOLUTION, PANEL_AXES, ERROR_POSITIONS
    )
