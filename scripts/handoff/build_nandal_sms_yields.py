#!/usr/bin/env python3
"""Build shared HDF5 SMS CNO wind & envelope yield bundle from Nandal et al. (2025b, 2026).

Encodes Table 1 of Nandal, Whalen, Latif & Heger (2025b, arXiv:2502.04435v4, p. 13)
verbatim for 10 Pop III SMS models (1001.04 - 10023.87 Msun) across all three envelope
mass-loss prescriptions:
  - /SMS_10pct   : 10% of Mtot ejected
  - /SMS_50pct   : 50% of Mtot ejected
  - /SMS_COcore  : Envelope above CO core ejected

Output schema matches Enzo 4.0's `YieldGrid2D` HDF5 layout (`src/enzo/star/StellarYieldTables.C`):
  - M [Nm] (float64, Msun)
  - Z [Nz] (float64, mass fraction; Z = [0.0] for Pop III Table 1)
  - atomic_numbers [10] (int32: [-1, 0, 1, 2, 6, 7, 8, 10, 11, 12])
  - yields [Nm, Nz, 10] (float64, Msun)
  - Mtot [Nm, Nz] (float64, Msun, total ejected mass Mej)
  - Metal_Mtot [Nm, Nz] (float64, Msun, exact sum C + N + O + Ne)
  - M_cont [Nm, Nz] (float64, Msun, remnant mass kept at collapse)

Exact mass closure is enforced per row by rescaling (MH1, MHe4) proportionally so
MH1 + MHe4 + Metal_Mtot == Mej to IEEE FP64 precision while preserving all published
metal yields (C12+C13, N14, O16, Ne20+Ne22) identically.
"""

from __future__ import annotations

import argparse
import os
import h5py
import numpy as np

# atomic_numbers layout compatible with Enzo YieldGrid2D (-1=Mtot, 0=Metal_Mtot, Z>=1=elements)
ATOMIC_NUMBERS = np.array([-1, 0, 1, 2, 6, 7, 8, 10, 11, 12], dtype=np.int32)

# Table 1 of Nandal et al. (2025b, arXiv:2502.04435v4, p. 13).
# Columns: (Mtot, Mcont, Mej, MH1, MHe4, MC12, MC13, MN14, MO16, MNe20, MNe22) [Msun]
NANDAL_2025B_TABLE1 = {
    "SMS_10pct": [
        (1001.04, 900.00, 101.04, 29.19, 70.53, 0.07, 0.01, 1.85, 0.11, 0.00, 0.00),
        (2006.89, 1803.99, 202.90, 20.65, 174.12, 0.13, 0.04, 6.36, 0.50, 0.00, 0.01),
        (3026.37, 2723.74, 302.64, 57.82, 216.07, 0.28, 0.07, 13.88, 1.90, 0.00, 0.01),
        (3816.99, 3434.99, 382.00, 46.10, 314.13, 0.47, 0.12, 23.45, 4.78, 0.19, 0.03),
        (5237.93, 4713.00, 524.93, 91.52, 415.83, 0.35, 0.08, 13.91, 0.65, 0.00, 0.04),
        (6094.62, 5485.00, 609.62, 114.36, 551.71, 0.11, 0.03, 5.37, 0.13, 0.00, 0.35),
        (7079.48, 6371.00, 708.48, 119.50, 576.65, 0.24, 0.06, 11.90, 0.91, 0.00, 0.05),
        (8075.33, 7257.00, 818.33, 80.69, 682.79, 0.87, 0.23, 45.68, 12.98, 0.36, 0.00),
        (9062.10, 8155.00, 907.10, 76.81, 804.94, 0.87, 0.23, 45.09, 10.68, 0.52, 0.00),
        (10023.87, 9020.83, 1003.04, 104.69, 843.73, 0.94, 0.26, 44.45, 20.39, 4.79, 0.13),
    ],
    "SMS_50pct": [
        (1001.04, 500.54, 500.50, 80.50, 403.04, 0.72, 0.11, 16.07, 0.92, 0.00, 0.00),
        (2006.89, 1003.89, 1003.00, 96.33, 870.41, 0.78, 0.18, 32.15, 5.02, 0.62, 0.06),
        (3026.37, 1528.37, 1498.00, 191.46, 1216.13, 1.73, 0.47, 93.03, 12.31, 0.01, 0.07),
        (3816.99, 1908.99, 1908.00, 220.40, 1538.07, 2.45, 0.59, 115.46, 27.43, 2.14, 0.15),
        (5237.93, 2619.93, 2618.00, 182.80, 2350.52, 2.08, 0.56, 91.53, 3.67, 0.00, 0.51),
        (6094.62, 3046.62, 3048.00, 203.63, 2845.21, 0.72, 0.20, 34.39, 0.42, 0.00, 2.00),
        (7079.48, 3540.48, 3539.00, 274.06, 3177.47, 1.67, 0.46, 84.70, 4.53, 0.02, 0.33),
        (8075.33, 4038.33, 4037.00, 381.23, 3337.78, 4.82, 1.15, 225.00, 74.97, 5.99, 0.02),
        (9062.10, 4531.10, 4531.00, 337.23, 3822.03, 5.62, 1.13, 217.05, 93.42, 19.44, 0.01),
        (10023.87, 5012.87, 5011.00, 201.49, 4252.59, 6.32, 1.75, 274.42, 158.13, 50.13, 1.06),
    ],
    "SMS_COcore": [
        (1001.04, 298.30, 702.74, 104.29, 561.61, 1.64, 0.15, 22.88, 8.54, 1.40, 0.00),
        (2006.89, 482.29, 1524.60, 123.64, 1319.53, 2.20, 0.28, 49.82, 28.02, 5.88, 0.10),
        (3026.37, 867.43, 2158.94, 227.86, 1740.31, 4.14, 0.69, 138.10, 44.35, 7.59, 0.10),
        (3816.99, 959.29, 2857.70, 262.15, 2224.26, 7.26, 0.88, 173.51, 124.79, 28.99, 0.23),
        (5237.93, 1204.70, 4033.23, 202.86, 3654.76, 3.27, 0.89, 145.31, 5.75, 0.00, 0.87),
        (6094.62, 1619.30, 4475.32, 218.68, 4199.44, 1.85, 0.30, 51.95, 14.84, 5.25, 2.99),
        (7079.48, 2023.50, 5055.98, 315.53, 4578.28, 2.47, 0.68, 125.58, 6.29, 0.03, 0.48),
        (8075.33, 2298.90, 5776.43, 444.48, 4576.65, 13.39, 1.63, 318.27, 244.26, 60.99, 0.04),
        (9062.10, 2866.80, 6195.30, 385.41, 5019.54, 11.72, 1.52, 291.23, 248.86, 75.86, 0.01),
        (10023.87, 2761.90, 7261.97, 202.45, 6119.60, 9.67, 2.67, 408.68, 242.53, 80.25, 1.66),
    ],
}


def build_bundle(output_path: str) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    with h5py.File(output_path, "w") as h5f:
        h5f.attrs["source_paper"] = "Nandal, Whalen, Latif & Heger (2025b), arXiv:2502.04435v4 Table 1"
        h5f.attrs["context_paper"] = "Nandal et al. (2026), arXiv:2612.08195v1"
        h5f.attrs["schema_version"] = 1
        h5f.attrs["mass_closure_note"] = (
            "MH1 and MHe4 are rescaled proportionally per row so MH1 + MHe4 + Metal_Mtot == Mej "
            "while preserving published C, N, O, and Ne metal yields verbatim."
        )
        h5f.create_dataset("StellarYieldsAtomicNumbers", data=ATOMIC_NUMBERS)

        for grp_name, rows in NANDAL_2025B_TABLE1.items():
            nm = len(rows)
            nz = 1
            m_grid = np.zeros(nm, dtype=np.float64)
            z_grid = np.array([0.0], dtype=np.float64)
            yields = np.zeros((nm, nz, len(ATOMIC_NUMBERS)), dtype=np.float64)
            mtot_arr = np.zeros((nm, nz), dtype=np.float64)
            metal_arr = np.zeros((nm, nz), dtype=np.float64)
            mcont_arr = np.zeros((nm, nz), dtype=np.float64)

            max_closure_err = 0.0
            for i, row in enumerate(rows):
                m_tot, m_cont, m_ej, mh1, mhe4, mc12, mc13, mn14, mo16, mne20, mne22 = row
                c_tot = mc12 + mc13
                n_tot = mn14
                o_tot = mo16
                ne_tot = mne20 + mne22
                metal_tot = c_tot + n_tot + o_tot + ne_tot
                assert m_ej > metal_tot > 0.0, f"{grp_name} M={m_tot}: invalid metal_tot={metal_tot}"

                # Preserve exact metal yields; rescale H+He to enforce exact MH+MHe+Metal_Mtot == Mej.
                h_he_raw = mh1 + mhe4
                h_he_target = m_ej - metal_tot
                mh_closed = mh1 * (h_he_target / h_he_raw)
                mhe_closed = h_he_target - mh_closed
                closure_err = abs((mh_closed + mhe_closed + metal_tot) - m_ej) / m_ej
                max_closure_err = max(max_closure_err, closure_err)

                m_grid[i] = m_tot
                mtot_arr[i, 0] = m_ej
                metal_arr[i, 0] = metal_tot
                mcont_arr[i, 0] = m_tot - m_ej
                yields[i, 0, :] = [
                    m_ej,       # -1: total ejected mass Mej
                    metal_tot,  #  0: total metal mass (C+N+O+Ne)
                    mh_closed,  #  1: H
                    mhe_closed, #  2: He
                    c_tot,      #  6: C (12C + 13C)
                    n_tot,      #  7: N (14N)
                    o_tot,      #  8: O (16O)
                    ne_tot,     # 10: Ne (20Ne + 22Ne)
                    0.0,        # 11: Na (unmodeled in Table 1)
                    0.0,        # 12: Mg (unmodeled in Table 1)
                ]

            grp = h5f.create_group(grp_name)
            grp.create_dataset("M", data=m_grid)
            grp.create_dataset("Z", data=z_grid)
            grp.create_dataset("atomic_numbers", data=ATOMIC_NUMBERS)
            grp.create_dataset("yields", data=yields)
            grp.create_dataset("Mtot", data=mtot_arr)
            grp.create_dataset("Metal_Mtot", data=metal_arr)
            grp.create_dataset("M_cont", data=mcont_arr)
            # Sample log10(N/O) at M=3026.37 Msun (row 2)
            c_3k, n_3k, o_3k = yields[2, 0, 4], yields[2, 0, 5], yields[2, 0, 6]
            log_no_3k = np.log10((n_3k / 14.0) / (o_3k / 16.0))
            print(
                f"{grp_name:11s}: Nm={nm} M=[{m_grid[0]:.2f}, {m_grid[-1]:.2f}] Msun "
                f"max_closure_err={max_closure_err:.2e} log10(N/O)@3026Msun={log_no_3k:+.3f}"
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default="input/nandal_2026_sms_yields.h5",
        help="Output HDF5 bundle path",
    )
    args = parser.parse_args()
    build_bundle(args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
