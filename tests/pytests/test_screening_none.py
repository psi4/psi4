import numpy as np
import pytest
import psi4
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api]

_water = """
    0 1
    O  0.000000  0.000000  0.117790
    H  0.000000  0.755453 -0.471161
    H  0.000000 -0.755453 -0.471161
    symmetry c1
"""


def _schwarz_and_none(compute, options):
    results = {}
    for screening in ["schwarz", "none"]:
        psi4.core.clean_options()
        psi4.set_options({"screening": screening, "basis": "cc-pvdz", "df_scf_guess": False, "d_convergence": 1e-10,
                          **options})
        results[screening] = compute()
    return results["schwarz"], results["none"]


def test_none_ignores_ints_tolerance():
    """DISK_DF: SCREENING NONE with INTS_TOLERANCE 1e-6 gives the SCHWARZ energy at INTS_TOLERANCE 0."""

    mol = psi4.geometry("""
        0 1
        O  -1.551007  -0.114520   0.000000
        H  -1.934259   0.762503   0.000000
        H  -0.599677   0.040712   0.000000
        O   1.350625   0.111469   0.000000
        H   1.680398  -0.373741  -0.758561
        H   1.680398  -0.373741   0.758561
        symmetry c1
    """)
    energies = {}
    for screening, tolerance in [("schwarz", 0.0), ("none", 1.0e-6)]:
        psi4.core.clean_options()
        psi4.set_options({"scf_type": "disk_df", "screening": screening, "ints_tolerance": tolerance,
                          "basis": "aug-cc-pvdz", "df_scf_guess": False, "d_convergence": 1e-10})
        energies[screening] = psi4.energy("hf", molecule=mol)

    assert compare_values(energies["schwarz"], energies["none"], 10, 'DISK_DF energy, NONE vs SCHWARZ')


def test_none_mixed_basis_eri():
    """SCREENING NONE: ERIs over two different basis objects equal the single-basis ERIs."""

    mol = psi4.geometry(_water)
    psi4.set_options({"screening": "none"})
    b = psi4.core.BasisSet.build(mol, target="cc-pvdz")
    c = psi4.core.BasisSet.build(mol, target="cc-pvdz")
    mints = psi4.core.MintsHelper(b)
    reference = mints.ao_eri().np

    for bases in [(b, b, b, c), (b, c, b, b), (b, b, c, c)]:
        assert compare_values(reference, mints.ao_eri(*bases).np, 12, 'mixed-basis ERI')


@pytest.mark.parametrize("scf_type, reference, method", [
    ("PK", "rhf", "hf"), ("DIRECT", "rhf", "hf"), ("OUT_OF_CORE", "rhf", "hf"), ("DISK_DF", "rhf", "hf"),
    ("MEM_DF", "rhf", "hf"), ("PK", "uhf", "hf"), ("MEM_DF", "uhf", "hf"), ("PK", "rks", "b3lyp"),
    ("MEM_DF", "rks", "b3lyp"),
])
def test_none_scf_gradient(scf_type, reference, method):
    """SCREENING NONE gives the SCHWARZ analytic SCF gradient."""

    mol = psi4.geometry(_water if reference != "uhf" else _water.replace("0 1", "1 2"))
    schwarz, none = _schwarz_and_none(lambda: psi4.gradient(method, molecule=mol),
                                      {"scf_type": scf_type, "reference": reference})

    assert compare_values(schwarz, none, 8, f'{scf_type} {reference} {method} gradient, NONE vs SCHWARZ')


@pytest.mark.parametrize("kind", ["hessian", "dfmp2_gradient", "dfomp2_gradient", "dfccsd_energy"])
def test_none_post_scf(kind):
    """SCREENING NONE gives the SCHWARZ RHF Hessian, DF-MP2 and DF-OMP2 gradients, and DF-CCSD energy."""

    mol = psi4.geometry(_water)
    compute = {
        "hessian": lambda: psi4.hessian("hf", molecule=mol),
        "dfmp2_gradient": lambda: psi4.gradient("mp2", molecule=mol),
        "dfomp2_gradient": lambda: psi4.gradient("omp2", molecule=mol),
        "dfccsd_energy": lambda: psi4.energy("ccsd", molecule=mol),
    }[kind]
    options = {"scf_type": "pk"} if kind == "hessian" else {"scf_type": "df", "mp2_type": "df", "cc_type": "df",
                                                            "r_convergence": 1e-9}
    schwarz, none = _schwarz_and_none(compute, options)

    assert compare_values(np.asarray(schwarz), np.asarray(none), 8, f'{kind}, NONE vs SCHWARZ')
