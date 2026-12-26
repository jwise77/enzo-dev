import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_riemann2d_rarefaction_test

test_riemann2d_rarefaction_amr = make_riemann2d_rarefaction_test(
    __file__,
    resolution=(400, 400),
    sym_tol=1e-3,
    edge_vy_tol=3e-3,
    func_name="test_riemann2d_rarefaction_amr",
    module_name=__name__,
)
