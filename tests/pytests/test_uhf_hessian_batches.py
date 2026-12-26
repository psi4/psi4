import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.mark.d2ints
def test_uhf_hessian_batches():
    """The UHF Hessian must not depend on how many perturbations fit in memory."""
    mol = psi4.geometry("""
    0 2
    N  0.00  0.03  0.14
    H  0.05  0.80 -0.49
    H  0.00 -0.76 -0.51
    symmetry c1
    no_reorient
    no_com
    """)
    psi4.set_options({
        "basis": "6-31g",
        "reference": "uhf",
        "scf_type": "direct",
        # The guesses must not use density fitting, which needs more memory than we give below
        "df_scf_guess": False,
        "sad_scf_type": "direct",
        "e_convergence": 1e-10,
        "d_convergence": 1e-9,
        "solver_convergence": 1e-9,
    })

    memory = psi4.core.get_memory()
    hessians = []
    try:
        # With 65 kB, the CPHF equations are solved for 6 of the 9 perturbations at a time.
        for nbytes in (memory, 65000):
            psi4.core.clean()
            psi4.core.set_memory_bytes(nbytes, True)
            hessians.append(np.array(psi4.hessian("hf", molecule=mol, dertype=2)))
    finally:
        psi4.core.set_memory_bytes(memory, True)

    assert np.max(np.abs(hessians[0])) > 0.1
    assert np.max(np.abs(hessians[0] - hessians[1])) < 1e-8
