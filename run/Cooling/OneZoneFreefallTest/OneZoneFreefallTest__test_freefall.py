import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_field_values_test

test_freefall = make_field_values_test(
    __file__,
    fields=("Temperature", "Dust_Temperature"),
    test_cls="FieldValuesTest",
    func_name="test_freefall",
    module_name=__name__,
)
