import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_almost_standard_tests

globals().update(
    make_almost_standard_tests(
        __file__,
        sim_path="./MHD/2D/MHDCTOrszagTangAMR",
        base_fields=("density", "pressure", "velocity_x", "velocity_y", "magnetic_field_x", "magnetic_field_y"),
        field_list_prefix=("enzo",),
        test_func_name="test_standard",
        include_divb=True,
        module_name=__name__,
    )
)
