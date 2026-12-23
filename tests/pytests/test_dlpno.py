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


@uusing("einsums")
def test_dlpno_post_ccsd_t_has_no_weak_pairs():
    """A pair can pass the crude prescreening and still have an iterated LMP2 energy below T_CUT_PAIRS.
    The post-CCSD(T) methods must treat it as a strong pair. The cutoff is chosen to give such pairs."""
    dimer = psi4.geometry("""
        O -1.551007 -0.114520 0.0
        H -1.934259 0.762503 0.0
        H -0.599677 0.040712 0.0
        O 1.350625 0.111469 0.0
        H 1.680398 -0.373741 -0.758561
        H 1.680398 -0.373741 0.758561
        symmetry c1
    """)
    psi4.set_options({
        "basis": "sto-3g",
        "freeze_core": True,
        "scf_type": "df",
        "cc_type": "df",
        "e_convergence": 1.0e-6,
        "r_convergence": 1.0e-5,
        "t_cut_pairs": 2.4113e-6,
    })
    energy, wfn = psi4.energy("dlpno-ccsdt(q)", molecule=dimer, return_wfn=True)
    assert wfn.variable("DLPNO LMP2 WEAK PAIR ENERGY") == 0.0
    assert energy == wfn.variable("CCSDT(Q) TOTAL ENERGY")


def test_dlpno_rejects_open_shell_reference():
    """The SCF-specific REFERENCE and user-supplied wavefunctions must be checked, not just the global option."""
    cation = psi4.geometry("""
        1 2
        O
        H 1 0.96
        H 1 0.96 2 104.5
        symmetry c1
    """)
    psi4.set_options({"basis": "sto-3g", "scf_type": "df", "mp2_type": "df"})
    psi4.set_options({"scf__reference": "uhf"})
    with pytest.raises(psi4.ValidationError, match="not available for UHF"):
        psi4.energy("dlpno-mp2", molecule=cation)

    _, uhf = psi4.energy("scf", molecule=cation, return_wfn=True)
    with pytest.raises(psi4.ValidationError, match="closed-shell"):
        psi4.energy("dlpno-mp2", molecule=cation, ref_wfn=uhf)


@uusing("einsums")
def test_dlpno_post_ccsd_t_memory_checks_always_enforced():
    """DLPNO_TOGGLE_MEMORY = false turns off storage changes, but not the memory checks of CCSDT and higher."""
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
        "dlpno_toggle_memory": False,
    })
    _, ref_wfn = psi4.energy("scf", molecule=lih, return_wfn=True)
    memory = psi4.core.get_memory()
    try:
        psi4.core.set_memory_bytes(20000, True)
        with pytest.raises(RuntimeError, match="PNO-LMP2 Algorithm"):
            psi4.energy("dlpno-ccsdt", molecule=lih, ref_wfn=ref_wfn)
    finally:
        psi4.core.set_memory_bytes(memory, True)
