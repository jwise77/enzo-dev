import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_almost_standard_tests

globals().update(
    make_almost_standard_tests(
        __file__,
        sim_path="./MHD/2D/MHD2DRotorTest",
        base_fields=("Density", "z-velocity", "Gas_Energy", "particle_position_x", "particle_position_y", "particle_position_z"),
        field_list_prefix=("enzo",),
        test_func_name="test_standard",
        include_divb=False,
        module_name=__name__,
    )
)
