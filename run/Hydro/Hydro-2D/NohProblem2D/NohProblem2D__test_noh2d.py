import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_noh_tests

TestShockImage, TestRadialDensity, test_noh2d = make_noh_tests(
    __file__,
    dim=2,
    type_prefix="noh2d",
    resolution=(400, 400),
    func_name="test_noh2d",
    module_name=__name__,
)
