import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.plotting import plot_shock_tube_comparison

PROBLEM_NAME = "Toro-6-ShockTube"
EXACT_SOLUTION = "./Toro-6-ShockTube_t=2.0_exact.txt"
PANEL_AXES = {'Density': [0, 1, 0.9, 1.5], 'x-velocity': [0, 1, -0.1, 0.1], 'Pressure': [0, 1, 0.9, 1.1], 'InternalEnergy': [0, 1, 1.6, 2.6]}
ERROR_POSITIONS = {'Density': (0.51, 1.45), 'x-velocity': (0.1, 0.08), 'Pressure': (0.1, 1.08), 'InternalEnergy': (0.51, 1.9)}

if __name__ == "__main__":
    plot_shock_tube_comparison(
        PROBLEM_NAME, EXACT_SOLUTION, PANEL_AXES, ERROR_POSITIONS
    )
