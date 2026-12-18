import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_field_values_test

test_orbit = make_field_values_test(
    __file__,
    fields=[("io", "particle_position_x"), ("io", "particle_position_y")],
    test_cls="AllFieldValuesTest",
    func_name="test_orbit",
    module_name=__name__,
)
