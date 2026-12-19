"""The nuclear attraction integrals must use the shell pairs that the ERI sieve keeps.

A shell pair dropped from the electron repulsion integrals but kept in the nuclear
attraction integrals feels the nuclei without the electron repulsion that cancels it.
"""
import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

# Two He atoms far enough apart that the cross-atom shell pairs fall below the
# Schwarz cutoff at a loose INTS_TOLERANCE, yet close enough that their nuclear
# attraction integrals are far from zero
_HE2 = """
He 0.0 0.0 0.0
He 0.0 0.0 6.0
symmetry c1
no_reorient
no_com
"""
_TOL = 1.0e-6


def _setup(screening):
    psi4.core.clean_options()
    mol = psi4.geometry(_HE2)
    psi4.set_options({"basis": "cc-pvdz", "ints_tolerance": _TOL, "screening": screening})
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "CC-PVDZ")
    return basis, psi4.core.MintsHelper(basis)


def _dropped_pairs(basis, mints):
    """Shell pairs (P, Q) that TwoBodyAOInt::create_sieve_pair_info drops."""
    nsh = basis.nshell()
    diag = np.zeros((nsh, nsh))
    for P in range(nsh):
        for Q in range(P + 1):
            diag[P, Q] = diag[Q, P] = np.abs(np.einsum("pqpq->pq", mints.ao_eri_shell(P, Q, P, Q).np)).max()
    cutoff = _TOL * _TOL / diag.max()
    return [(P, Q) for P in range(nsh) for Q in range(P + 1) if diag[P, Q] < cutoff]


def _block(basis, V, P, Q):
    sP, sQ = basis.shell(P), basis.shell(Q)
    oP, oQ = sP.function_index, sQ.function_index
    return V[oP:oP + sP.nfunction, oQ:oQ + sQ.nfunction]


def test_potential_drops_eri_screened_pairs():
    basis, mints = _setup("SCHWARZ")
    dropped = _dropped_pairs(basis, mints)
    assert dropped, "test geometry no longer has any screened shell pairs"
    V = mints.ao_potential().np
    for P, Q in dropped:
        assert np.all(_block(basis, V, P, Q) == 0.0), f"shell pair ({P}, {Q}) dropped from ERIs but not from V"
        assert np.all(_block(basis, V, Q, P) == 0.0), f"shell pair ({Q}, {P}) dropped from ERIs but not from V"

    # Without screening the very same blocks are nonzero, so the check above can fail
    basis, mints = _setup("NONE")
    V = mints.ao_potential().np
    assert max(np.abs(_block(basis, V, P, Q)).max() for P, Q in dropped) > 1.0e-10


def test_external_and_mixed_basis_potentials_keep_all_pairs():
    """Only the molecule's own nuclear attraction is screened.

    Nothing in the ERIs cancels the attraction to external charges, and the explicit
    two-basis overload (used by F12) is left unscreened for every basis combination.
    """
    basis, mints = _setup("SCHWARZ")
    dropped = _dropped_pairs(basis, mints)
    assert dropped, "test geometry no longer has any screened shell pairs"

    V_mixed = mints.ao_potential(basis, basis).np
    assert max(np.abs(_block(basis, V_mixed, P, Q)).max() for P, Q in dropped) > 1.0e-10

    ext = psi4.core.ExternalPotential()
    ext.addCharge(1.0, 0.0, 0.0, 3.0)
    V_ext = ext.computePotentialMatrix(basis).np
    assert max(np.abs(_block(basis, V_ext, P, Q)).max() for P, Q in dropped) > 1.0e-10

