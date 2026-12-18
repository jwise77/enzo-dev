import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_rstream_check

if __name__ == "__main__":
    run_rstream_check(direction=-1, tol=0.15, is_1d=False)
