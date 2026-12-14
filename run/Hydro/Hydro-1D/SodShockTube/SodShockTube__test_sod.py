import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_shock_tube_test

test_sod = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="SodShockTube_t=0.25_exact.txt",
    fields=[("gas", "density"), ("gas", "specific_thermal_energy")],
    les=[0.25, 0.85],
    res=[0.4, 0.9],
    rtol=0.01,
    atol=1e-07,
    func_name="test_sod",
    module_name=__name__,
)
