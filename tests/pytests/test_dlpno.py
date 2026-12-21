import pytest

from utils import compare_values

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dlpno, pytest.mark.quick]


# Four active occupied orbitals per water give 16 unique intermolecular pairs.
_water_dimer_10A = """
0 1
O    0.000000    0.000000    0.000000
H    0.757000    0.586000    0.000000
H   -0.757000    0.586000    0.000000
--
0 1
O    0.000000    0.000000   10.000000
H    0.000000    0.757000   10.586000
H    0.000000   -0.757000   10.586000
symmetry c1
"""


def test_dlpno_dipole_pair_correction():
    """Compare the dipole and semicanonical MP2 energies of the same distant pairs."""

    dimer = psi4.geometry(_water_dimer_10A)

    psi4.set_options({
        "basis": "cc-pvdz",
        "freeze_core": True,
        "scf_type": "df",
        "d_convergence": 1.0e-10,
        "e_convergence": 1.0e-10,
        "r_convergence": 1.0e-9,
        "t_cut_pairs_mp2": 1.0e-6,
        "t_cut_pre": 1.0e-3,
    })

    # All intermolecular pairs are screened before the SC-LMP2 step.
    psi4.energy("dlpno-ccsd", molecule=dimer)
    dipole = psi4.variable("DLPNO DIPOLE ENERGY")
    assert compare_values(0.0, psi4.variable("DLPNO SC-LMP2 PAIR ENERGY"), 12, "no SC-LMP2 pairs with screening")
    assert compare_values(0.0, psi4.variable("DLPNO LMP2 WEAK PAIR ENERGY"), 12, "no weak pairs with screening")

    psi4.core.clean()

    # Retain those pairs through dipole screening, then eliminate them at
    # SC-LMP2 so neither calculation couples them into the CCSD equations.
    psi4.set_options({"t_cut_pre": 0.0})
    psi4.energy("dlpno-ccsd", molecule=dimer)
    sc_lmp2 = psi4.variable("DLPNO SC-LMP2 PAIR ENERGY")
    assert compare_values(0.0, psi4.variable("DLPNO DIPOLE ENERGY"), 12, "no dipole pairs with T_CUT_PRE = 0")
    assert compare_values(0.0, psi4.variable("DLPNO LMP2 WEAK PAIR ENERGY"), 12, "no weak pairs with T_CUT_PRE = 0")

    # The dipole approximation and explicit SC-LMP2 differ by about 4% here.
    # Double counting the dipole contribution gives a discrepancy over 100%.
    assert sc_lmp2 < -1.0e-8, f"Expected a nonzero distant-pair energy, got {sc_lmp2}"
    assert compare_values(sc_lmp2, dipole, 0.10 * abs(sc_lmp2), "dipole vs. SC-LMP2 distant-pair energy")
