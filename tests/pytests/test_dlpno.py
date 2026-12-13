import pytest

import psi4
from addons import uusing

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dlpno]


@uusing("einsums")
def test_dlpno_no_triplets():
    """Frozen-core LiH has one active occupied orbital and no triples or quadruples."""
    lih = psi4.geometry("""
        Li
        H 1 1.60
        symmetry c1
    """)
    psi4.set_options({
        "basis": "cc-pvdz",
        "freeze_core": True,
        "scf_type": "df",
        "cc_type": "df",
        # Match the post-CCSD(T) domains at every level.
        "pno_convergence": "very_tight",
        "t_cut_pairs": 1.0e-8,
        "t_cut_pairs_mp2": 1.0e-8,
        "e_convergence": 1.0e-9,
        "r_convergence": 1.0e-9,
    })
    expected = psi4.energy("dlpno-ccsd", molecule=lih)
    for method in ("ccsd(t0)", "ccsd(t)", "ccsdt", "ccsdt(q0)", "ccsdt(q)", "ccsdtq"):
        energy = psi4.energy("dlpno-" + method, molecule=lih)
        assert energy == pytest.approx(expected, abs=1.0e-8), method
