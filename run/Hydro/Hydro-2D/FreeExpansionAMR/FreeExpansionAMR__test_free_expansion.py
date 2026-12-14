import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_free_expansion_test

TestFreeExpansionDistance, test_collapse_max_value = make_free_expansion_test(
    __file__,
    start=[0.0, 0.0, 0.5],
    end=[1.0, 1.0, 0.5],
    func_name="test_collapse_max_value",
    module_name=__name__,
)
