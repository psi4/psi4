"""PERTURB_WITH SPHERE adds the constant SHELL_POTENTIAL on the spherical shell
RADIUS <= r < RADIUS + THICKNESS, and nothing elsewhere."""
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

_WATER = """
O  0.000000000000  0.000000000000 -0.075791843589
H  0.000000000000 -0.866811828967  0.601435779270
H  0.000000000000  0.866811828967  0.601435779270
symmetry c1
no_reorient
no_com
"""


def _energy(**extra):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.geometry(_WATER)
    psi4.set_options({"basis": "cc-pvdz", "scf_type": "pk", "e_convergence": 1e-10, "d_convergence": 1e-8,
                      "radius": 1.5, "thickness": 0.5, "r_points": 4, "theta_points": 12, "phi_points": 12,
                      **extra})
    return psi4.energy("scf")


def test_shell_potential_is_used():
    e_plain = _energy()
    # A zero shell potential leaves the Hamiltonian untouched
    e_zero = _energy(perturb_h=True, perturb_with="sphere", shell_potential=0.0)
    assert psi4.compare_values(e_plain, e_zero, 10, "zero shell potential")
    # A well lowers the energy and a barrier raises it
    e_well = _energy(perturb_h=True, perturb_with="sphere", shell_potential=-0.1)
    e_barrier = _energy(perturb_h=True, perturb_with="sphere", shell_potential=0.1)
    assert e_well < e_plain - 1.0e-4
    assert e_barrier > e_plain + 1.0e-4
