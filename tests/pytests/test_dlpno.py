import pytest

import psi4
from addons import uusing
from utils import compare_values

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
        energy, wfn = psi4.energy("dlpno-" + method, molecule=lih, return_wfn=True)
        assert energy == pytest.approx(expected, abs=1.0e-8), method
        for obj in (wfn, psi4.core):
            assert obj.variable(method.upper() + " TOTAL ENERGY") == pytest.approx(energy, abs=1.0e-8)
            if method == "ccsd(t0)":
                assert not obj.has_variable("CCSD(T) TOTAL ENERGY")
                assert not obj.has_variable("(T) CORRECTION ENERGY")
            if method.startswith("ccsdt"):
                for label in ("MP2", "CCSD", "CCSD(T)"):
                    assert not obj.has_variable(label + " TOTAL ENERGY")
                    assert not obj.has_variable(label + " CORRELATION ENERGY")
                    stage = obj.variable(f"DLPNO {label} STAGE CORRELATION ENERGY")
                    assert obj.variable(f"DLPNO {label} STAGE TOTAL ENERGY") == pytest.approx(
                        obj.variable("SCF TOTAL ENERGY") + stage, abs=1.e-12)
                assert not obj.has_variable("(T) CORRECTION ENERGY")
            if method in ("ccsdt(q0)", "ccsdt(q)", "ccsdtq"):
                assert not obj.has_variable("CCSDT TOTAL ENERGY")
                assert obj.variable("DLPNO SEMICANONICAL (Q0) ENERGY") == 0.0
                assert obj.variable("DLPNO SCREENED QUADRUPLETS ENERGY") == 0.0
                if method != "ccsdt(q)":
                    assert not obj.has_variable("CCSDT(Q) TOTAL ENERGY")
                    assert not obj.has_variable("(Q) CORRECTION ENERGY")
                if method != "ccsdt(q0)":
                    assert obj.variable("DLPNO CCSDT(Q0) STAGE TOTAL ENERGY") == pytest.approx(energy, abs=1.0e-8)
                    assert not obj.has_variable("CCSDT(Q0) TOTAL ENERGY")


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
    cutoff = 2.4113e-6
    psi4.set_options({
        "basis": "sto-3g",
        "freeze_core": True,
        "scf_type": "df",
        "cc_type": "df",
        "e_convergence": 1.0e-6,
        "r_convergence": 1.0e-5,
        "pno_convergence": "very_tight",
        "t_cut_pairs_mp2": cutoff,
        "t_cut_pairs": cutoff,
    })
    # With identical cutoffs a weak CCSD pair must have crossed the threshold during LMP2.
    _, ccsd_wfn = psi4.energy("dlpno-ccsd", molecule=dimer, return_wfn=True)
    assert abs(ccsd_wfn.variable("DLPNO LMP2 WEAK PAIR ENERGY")) > 1.0e-12

    energy, wfn = psi4.energy("dlpno-ccsdt(q)", molecule=dimer, return_wfn=True)
    assert wfn.variable("DLPNO LMP2 WEAK PAIR ENERGY") == 0.0
    assert energy == wfn.variable("CCSDT(Q) TOTAL ENERGY")


@uusing("einsums")
def test_dlpno_ccsdtq_disk_storage(tmp_path):
    """Keep disk-backed PNO, TNO and QNO integrals available through the full CCSDTQ iterations."""
    water = psi4.geometry("""
        O
        H 1 0.957
        H 1 0.957 2 104.5
        symmetry c1
    """)
    psi4.set_options({
        "basis": "6-31g",
        "freeze_core": True,
        "scf_type": "df",
        "cc_type": "df",
        "e_convergence": 1.0e-9,
        "r_convergence": 1.0e-9,
    })
    _, ref = psi4.energy("scf", molecule=water, return_wfn=True)
    # The CCSDT DIIS upper bound (~0.56 GiB) fits only the first budget.
    # Both calculations use the same history length and allocate vectors as needed.
    psi4.set_options({"diis_max_vecs": 4096})
    default_out = tmp_path / "ccsdtq_default.dat"
    disk_out = tmp_path / "ccsdtq_disk.dat"
    try:
        psi4.core.set_output_file(str(default_out), False)
        psi4.set_memory("1 GiB")
        expected, wfn = psi4.energy("dlpno-ccsdtq", ref_wfn=ref, return_wfn=True)

        psi4.core.set_output_file(str(disk_out), False)
        psi4.set_memory("256 MiB")
        psi4.set_options({
            "write_qia_pno": True,
            "write_qab_pno": True,
            "dlpno_ccsdt_disk_ints": True,
            "dlpno_ccsdtq_disk_ints": True,
        })
        energy, disk_wfn = psi4.energy("dlpno-ccsdtq", ref_wfn=ref, return_wfn=True)
    finally:
        psi4.set_output_file("pytest_output.dat", True)
    default_text = default_out.read_text()
    assert "Writing the largest TNO-basis DF integrals to disk" in default_text
    assert "Switching CCSDT DIIS history to disk" not in default_text
    assert "Switching CCSDT DIIS history to disk" in disk_out.read_text()
    assert disk_wfn.variable("DLPNO CCSDT STAGE TOTAL ENERGY") == pytest.approx(
        wfn.variable("DLPNO CCSDT STAGE TOTAL ENERGY"), abs=1.0e-8)
    assert energy == pytest.approx(expected, abs=1.0e-8)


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

    # Reuse the same interpreter and reference, without clean() between attempts.
    psi4.set_options({"dlpno_maxiter": 1})
    with pytest.raises(RuntimeError, match="could not converge"):
        psi4.energy("dlpno-ccsdt", molecule=lih, ref_wfn=ref_wfn)
    psi4.set_options({"dlpno_maxiter": 50})
    energy = psi4.energy("dlpno-ccsdt", molecule=lih, ref_wfn=ref_wfn)
    assert energy == psi4.variable("CCSDT TOTAL ENERGY")


def test_dlpno_cbs_stages():
    from psi4.driver.driver_cbs import VARH

    for method in ("dlpno-ccsdt", "dlpno-ccsdt(q0)", "dlpno-ccsdt(q)", "dlpno-ccsdtq"):
        assert set(VARH[method]) == {"hf", method}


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


@pytest.mark.quick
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
    assert sc_lmp2 < -1.0e-8, f"Expected a nonzero distant-pair energy, got {sc_lmp2}"
    assert compare_values(sc_lmp2, dipole, 0.10 * abs(sc_lmp2), "dipole vs. SC-LMP2 distant-pair energy")


@pytest.mark.quick
@pytest.mark.parametrize("write_amplitudes", [False, True], ids=["core", "disk"])
def test_dlpno_t_thread_independence(write_amplitudes):
    """The iterative (T) energy must not depend on the number of threads, even far from convergence."""

    water = psi4.geometry("""
        O
        H 1 0.957
        H 1 0.957 2 104.5
        symmetry c1
    """)

    psi4.set_options({
        "basis": "6-31g",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "freeze_core": True,
        "scf_type": "df",
        "cc_type": "df",
        "d_convergence": 1.0e-10,
        # Tight thresholds hide the order of the T3 updates, since every order converges to the same energy.
        "e_convergence": 1.0e-5,
        "r_convergence": 1.0e-5,
        "dlpno_toggle_memory": False,
        "write_triples_amplitudes": write_amplitudes,
    })

    nthreads = psi4.core.get_num_threads()
    correction = {}
    try:
        for n in (1, 4):
            psi4.set_num_threads(n)
            psi4.energy("dlpno-ccsd(t)", molecule=water)
            correction[n] = psi4.variable("(T) CORRECTION ENERGY")
            psi4.core.clean()
    finally:
        psi4.set_num_threads(nthreads)

    assert compare_values(correction[1], correction[4], 10, "(T) correction: 1 vs. 4 threads")
