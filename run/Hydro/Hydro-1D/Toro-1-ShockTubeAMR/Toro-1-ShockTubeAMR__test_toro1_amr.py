import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_shock_tube_test

test_toro1_amr = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="Toro-1-ShockTube_t=0.2_exact.txt",
    les=[0.0, 0.65],
    res=[0.25, 0.7],
    rtol=0.03,
    atol=1e-07,
    func_name="test_toro1_amr",
    module_name=__name__,
)
