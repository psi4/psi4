import numpy as np
import pytest

import psi4


pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


def test_integrator_manager_input_guards_and_finalize():
    """Invalid densities do not change manager state; finalized grids report no cache size."""

    molecule = psi4.geometry(
        """
        0 1
        O
        H 1 0.96
        H 1 0.96 2 104.5
        symmetry c2v
        """
    )
    _, wfn = psi4.energy("svwn/sto-3g", molecule=molecule, return_wfn=True)
    manager = wfn.V_potential().manager("internal")

    assert hasattr(manager, "compute_hessian")
    assert hasattr(manager, "compute_hessain")  # Deprecated compatibility alias.

    stored_densities = [np.array(density).copy() for density in manager.Dao()]
    assert len(stored_densities) == 1
    assert manager.collocation_size() > 0

    with pytest.raises(RuntimeError, match="Expected 1 or 2 D matrices"):
        manager.set_D([])
    with pytest.raises(RuntimeError, match="Null D matrix"):
        manager.set_D([None])
    with pytest.raises(RuntimeError, match="dimensions do not match AO basis"):
        manager.set_D([psi4.core.Matrix(2, 2)])

    # The second matrix is invalid. The valid first matrix must not be installed
    # and the stored spin count must not change before the exception is raised.
    with pytest.raises(RuntimeError, match="dimensions do not match AO basis"):
        manager.set_D([wfn.Da(), psi4.core.Matrix(2, 2)])

    assert len(manager.Dao()) == len(stored_densities)
    for actual, expected in zip(manager.Dao(), stored_densities):
        assert np.array_equal(np.array(actual), expected)

    manager.finalize()
    assert manager.collocation_size() == 0
