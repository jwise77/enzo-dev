import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_shock_tube_test

test_toro3_amr = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="Toro-3-ShockTube_t=0.012_exact.txt",
    les=[0.1, 0.6],
    res=[0.25, 0.7],
    rtol=0.001,
    atol=1e-07,
    func_name="test_toro3_amr",
    module_name=__name__,
)
