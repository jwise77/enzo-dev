import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_slice_frb_image_test

TestPhotonTest, test_photon_test = make_slice_frb_image_test(
    __file__,
    fields=("HI_Density", "HII_Density", "HI_kph"),
    type_name="photon_shadowing_image",
    func_name="test_photon_test",
    class_name="TestPhotonTest",
    module_name=__name__,
)
