import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_shock_tube_test

test_toro2 = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="Toro-2-ShockTube_t=0.15_exact.txt",
    fields=[("gas", "density"), ("gas", "pressure")],
    les=[0.2, 0.7],
    res=[0.3, 0.8],
    rtol=0.1,
    atol=1e-07,
    func_name="test_toro2",
    module_name=__name__,
)
