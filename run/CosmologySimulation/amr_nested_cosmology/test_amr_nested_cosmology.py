import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.factories import make_cosmology_sim_suite

globals().update(
    make_cosmology_sim_suite(
        __file__,
        include_baryons=True,
        max_density_dump="DD0013/DD0013",
        module_name=__name__,
    )
)
