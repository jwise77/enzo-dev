import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_slice_frb_image_test

TestFryxellImage, test_fryxell = make_slice_frb_image_test(
    __file__,
    fields=("Density", "pressure"),
    type_name="fryxell_image",
    func_name="test_fryxell",
    class_name="TestFryxellImage",
    module_name=__name__,
)
