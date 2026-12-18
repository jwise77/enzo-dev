import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_slice_frb_image_test

TestPhotonShadowing, test_photon_shadowing = make_slice_frb_image_test(
    __file__,
    fields=("HI_Density", "HII_Density", "Temperature", "HI_kph"),
    type_name="photon_shadowing_image",
    func_name="test_photon_shadowing",
    class_name="TestPhotonShadowing",
    module_name=__name__,
)
