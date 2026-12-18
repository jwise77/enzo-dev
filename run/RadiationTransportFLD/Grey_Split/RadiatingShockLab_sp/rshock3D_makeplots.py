import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_rshock_makeplots

if __name__ == "__main__":
    run_rshock_makeplots(is_1d=False, energy_field="TotalEnergy")
