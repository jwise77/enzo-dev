import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_slice_frb_image_test

TestRotorImage, test_rotor = make_slice_frb_image_test(
    __file__,
    fields=("Density", "Bx", "pressure"),
    type_name="mhd_rotor_image",
    func_name="test_rotor",
    class_name="TestRotorImage",
    module_name=__name__,
)
