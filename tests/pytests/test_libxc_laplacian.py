"""Psi4 does not compute the Laplacian of the density, so LibXC functionals that
depend on it must be rejected instead of being evaluated with a zero Laplacian."""
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.mark.parametrize("name", ["MGGA_X_BR89", "MGGA_X_TB09", "MGGA_X_R2SCANL", "MGGA_C_R2SCANL", "HYB_MGGA_XC_B98"])
@pytest.mark.parametrize("unpolarized", [True, False])
def test_laplacian_functional_raises(name, unpolarized):
    with pytest.raises(Exception, match="Laplacian"):
        psi4.core.LibXCFunctional(name, unpolarized)


@pytest.mark.parametrize("name", ["MGGA_X_R2SCAN", "MGGA_C_R2SCAN", "MGGA_X_TPSS", "HYB_MGGA_XC_TPSSH"])
def test_tau_functional_builds(name):
    psi4.core.LibXCFunctional(name, True)


def test_laplacian_dictionary_functional_raises():
    psi4.geometry("""
    He
    symmetry c1
    """)
    psi4.set_options({"basis": "cc-pvdz", "scf_type": "pk"})
    r2scanl = {"name": "r2SCAN-L", "x_functionals": {"MGGA_X_R2SCANL": {}},
               "c_functionals": {"MGGA_C_R2SCANL": {}}}
    with pytest.raises(Exception, match="Laplacian"):
        psi4.energy("scf", dft_functional=r2scanl)
