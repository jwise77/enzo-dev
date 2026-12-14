import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_slice_frb_image_test

TestAMRPhotonTest, test_amr_photon_test = make_slice_frb_image_test(
    __file__,
    fields=("Density", "H_p0_fraction", "H_p1_fraction", "HI_kph"),
    type_name="photon_shadowing_image",
    func_name="test_amr_photon_test",
    class_name="TestAMRPhotonTest",
    module_name=__name__,
)
