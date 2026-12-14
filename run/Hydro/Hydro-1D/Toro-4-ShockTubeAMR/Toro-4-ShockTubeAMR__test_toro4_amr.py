import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_shock_tube_test

test_toro4_amr = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="Toro-4-ShockTube_t=0.035_exact.txt",
    les=[0.5, 0.78],
    res=[0.65, 0.8],
    rtol=0.03,
    atol=1e-07,
    func_name="test_toro4_amr",
    module_name=__name__,
)
