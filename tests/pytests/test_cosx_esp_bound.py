"""COSX screens its one-electron (ESP) integrals (mu| 1/|r - g| |nu) with a per-shell-pair bound that must hold
at every point g. Check the bound against the integrals at points scattered around a molecule."""
import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

_MOL = """
O  0.0  0.00  0.00
H  0.0  0.76  0.59
H  0.0 -0.76  0.59
Cl 0.0  0.00 -3.00
H  0.0  0.00 -4.30
symmetry c1
no_com
no_reorient
"""


def _max_esp_integrals(basis, points):
    """Largest |(mu| 1/|r - g| |nu)| over the points, per basis function pair."""
    vmax = np.zeros((basis.nbf(), basis.nbf()))
    for g in points:
        ext = psi4.core.ExternalPotential()
        ext.addCharge(1.0, *g)
        vmax = np.maximum(vmax, np.abs(ext.computePotentialMatrix(basis).np))
    return vmax


# cc-pVTZ has generally contracted s shells, whose contraction coefficients of either sign made the old bound
# cancel and undershoot the integrals by more than an order of magnitude; def2-QZVP reaches g functions on Cl
@pytest.mark.parametrize("basis_name", ["cc-pvtz", "def2-qzvp"])
def test_cosx_esp_bound_holds(basis_name):
    mol = psi4.geometry(_MOL)
    mol.update_geometry()
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", basis_name, quiet=True)
    bound = psi4.core.cosx_esp_bound(basis).np

    rng = np.random.default_rng(7)
    center = mol.geometry().np.mean(axis=0)
    points = np.concatenate([center + rng.normal(scale=s, size=(40, 3)) for s in (0.3, 1.0, 2.5, 5.0)])
    points = np.concatenate([points, mol.geometry().np])  # the nuclei themselves
    vmax = _max_esp_integrals(basis, points)

    ratios = []
    for P in range(basis.nshell()):
        sP = basis.shell(P)
        for Q in range(basis.nshell()):
            sQ = basis.shell(Q)
            block = vmax[sP.function_index:sP.function_index + sP.nfunction,
                         sQ.function_index:sQ.function_index + sQ.nfunction]
            actual = block.max()
            assert actual <= bound[P, Q] * (1 + 1e-10), \
                f"shells ({P}, {Q}), l = ({sP.am}, {sQ.am}): integral {actual:.3e} exceeds bound {bound[P, Q]:.3e}"
            if actual > 1e-10:
                ratios.append(bound[P, Q] / actual)

    # The bound should stay useful for screening, not just valid
    assert np.median(ratios) < 20.0
