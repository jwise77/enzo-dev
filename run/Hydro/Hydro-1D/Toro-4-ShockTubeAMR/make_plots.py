import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_shock_tube_comparison

PROBLEM_NAME = "Toro-4-ShockTubeAMR"
EXACT_SOLUTION = "./Toro-4-ShockTube_t=0.035_exact.txt"
PANEL_AXES = {'Density': [0, 1, 0.0, 35.0], 'x-velocity': [0, 1, -10.0, 25.0], 'Pressure': [0, 1, 0.0, 1800.0], 'InternalEnergy': [0, 1, 0.0, 350.0]}
ERROR_POSITIONS = {'Density': (0.1, 30.0), 'x-velocity': (0.5, 22.0), 'Pressure': (0.05, 1600.0), 'InternalEnergy': (0.1, 100.0)}

if __name__ == "__main__":
    plot_shock_tube_comparison(
        PROBLEM_NAME, EXACT_SOLUTION, PANEL_AXES, ERROR_POSITIONS
    )
