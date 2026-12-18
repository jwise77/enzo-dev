import os
import sys

_run_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if _run_dir not in sys.path:
    sys.path.append(_run_dir)

from enzo_test_utils.fld import run_cosmology_fld_movie

def _ionization_fraction(field, data):
    return data[("enzo", "HII_Density")] / data[("enzo", "Density")]

if __name__ == "__main__":
    run_cosmology_fld_movie(
        "IonizationFraction",
        r"Log $\rho_{HII}/\rho$",
        clim=(-4.0, 0.0),
        derived_field_fn=_ionization_fraction,
    )
