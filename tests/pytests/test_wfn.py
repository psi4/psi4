import pytest

import numpy as np
import psi4

from utils import compare_arrays

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


def test_fock_subset_mo():
    h2o = psi4.geometry("""
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)

    rhf_e, wfn = psi4.energy('SCF/cc-pVDZ', molecule=h2o, return_wfn=True)

    F_diagonals = []
    for h in wfn.epsilon_a().nph:
        F_diagonals.append(np.diag(h))
    F_expected = psi4.core.Matrix.from_array(F_diagonals)
    assert psi4.compare_matrices(F_expected, wfn.Fa_subset("MO"), 8, "Alpha Fock Matrix")
    assert psi4.compare_matrices(F_expected, wfn.Fb_subset("MO"), 8, "Beta Fock Matrix")


def test_module_roles():
    """set_module/module are the "qc_module" entry of the role map, and other roles ride along."""
    h2o = psi4.geometry("""
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)

    _, wfn = psi4.energy('SCF/cc-pVDZ', molecule=h2o, return_wfn=True)

    # set_module/module are a view on one role, so the two agree and neither loses the other
    assert wfn.module() == "scf"
    assert wfn.module_roles()["qc_module"] == "scf"
    assert wfn.module_role("qc_module") == "scf"

    # an unfilled role is empty rather than a lookup error
    assert wfn.module_role("no_such_role") == ""

    wfn.set_module_role("widget_maker", "acme")
    assert wfn.module_role("widget_maker") == "acme"
    assert wfn.module() == "scf"

    wfn.set_module("dfmp2")
    assert wfn.module() == "dfmp2"
    assert wfn.module_role("widget_maker") == "acme"

    # roles survive a file round trip, which carries them flattened under a prefix
    reloaded = psi4.core.Wavefunction.from_file(wfn.to_file())
    assert reloaded.module() == "dfmp2"
    assert reloaded.module_role("widget_maker") == "acme"


@pytest.mark.quick
@pytest.mark.parametrize(
    "reference, charge, multiplicity",
    [
        pytest.param("rhf", 1, 1, id="rhf"),
        pytest.param("uhf", 0, 2, id="uhf"),
        pytest.param("cuhf", 0, 2, id="cuhf"),
    ],
)
def test_scf_lagrangian(reference, charge, multiplicity):
    """The final SO Lagrangian matches its occupied-orbital definition."""
    nh2 = psi4.geometry(
        f"""
        {charge} {multiplicity}
        N
        H 1 1.02
        H 1 1.02 2 103.0
        symmetry c2v
        """
    )
    psi4.set_options(
        {
            "basis": "cc-pvdz",
            "reference": reference,
            "scf_type": "pk",
            "e_convergence": 10,
            "d_convergence": 10,
        }
    )

    _, wfn = psi4.energy("scf", molecule=nh2, return_wfn=True)

    lagrangian = wfn.lagrangian().to_array(dense=False)
    ca = wfn.Ca().to_array(dense=False)
    cb = wfn.Cb().to_array(dense=False)
    epsilon_a = wfn.epsilon_a().to_array(dense=False)
    epsilon_b = wfn.epsilon_b().to_array(dense=False)
    nalpha = tuple(wfn.nalphapi())
    nbeta = tuple(wfn.nbetapi())
    nso = tuple(wfn.nsopi())

    # Keep the symmetry/occupation pattern that exercises an entirely empty
    # irrep and, for the unrestricted cases, an alpha-only occupied irrep.
    assert any(nso[h] and nalpha[h] == 0 and nbeta[h] == 0 for h in range(wfn.nirrep()))
    if reference != "rhf":
        assert any(nalpha[h] and nbeta[h] == 0 for h in range(wfn.nirrep()))

    for h, actual in enumerate(lagrangian):
        expected = np.zeros_like(actual)
        ca_occ = ca[h][:, : nalpha[h]]
        expected += (ca_occ * epsilon_a[h][: nalpha[h]]) @ ca_occ.T
        if reference != "rhf":
            cb_occ = cb[h][:, : nbeta[h]]
            expected += (cb_occ * epsilon_b[h][: nbeta[h]]) @ cb_occ.T
        np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1.0e-12)
