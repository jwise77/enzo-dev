import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import (
    make_almost_standard_tests,
    make_shock_tube_test,
)

globals().update(
    make_almost_standard_tests(
        __file__,
        sim_path="./Hydro/Hydro-1D/Toro-6-ShockTube",
        base_fields=("Density", "Gas_Energy"),
        field_list_prefix=("enzo",),
        test_func_name="test_almost_standard",
        module_name=__name__,
    )
)

test_toro6 = make_shock_tube_test(
    __file__,
    data_file="DD0001/data0001",
    solution_file="Toro-6-ShockTube_t=2.0_exact.txt",
    les=[0.0],
    res=[1.0],
    rtol=1.0e-6,
    atol=1.0e-7,
    func_name="test_toro6",
    use_requires_outputlog=False,
    module_name=__name__,
)
