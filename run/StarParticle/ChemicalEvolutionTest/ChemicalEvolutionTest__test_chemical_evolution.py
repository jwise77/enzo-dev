import os
import sys

_this_dir = os.path.dirname(os.path.abspath(__file__))
if _this_dir not in sys.path:
    sys.path.insert(0, _this_dir)

from yt.frontends.enzo.answer_testing_support import requires_outputlog
from verify_chemical_evolution import verify_run


@requires_outputlog(os.path.dirname(__file__), "ChemicalEvolutionTest.enzo")
def test_chemical_evolution():
    verify_run(_this_dir)
