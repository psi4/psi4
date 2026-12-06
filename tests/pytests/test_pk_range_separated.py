import pytest
import psi4
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

# wB97X/cc-pVDZ water, SCF_TYPE PK, SCF_SUBTYPE INCORE (RKS and UKS agree)
EREF_WB97X = -76.400407871369


@pytest.mark.parametrize("scf_subtype", ["INCORE", "OUT_OF_CORE", "REORDER_OUT_OF_CORE", "YOSHIMINE_OUT_OF_CORE"])
@pytest.mark.parametrize("reference", ["RKS", "UKS"])
def test_pk_range_separated(scf_subtype, reference):
    """All PK subalgorithms give the same energy for a range-separated functional (wK integrals)."""
    psi4.geometry("""
        0 1
        O
        H 1 0.96
        H 1 0.96 2 104.5
    """)
    psi4.set_options({
        "basis": "cc-pvdz",
        "scf_type": "pk",
        "scf_subtype": scf_subtype,
        "reference": reference,
        "e_convergence": 1e-10,
        "d_convergence": 1e-8,
    })
    E = psi4.energy("wb97x")
    assert compare_values(EREF_WB97X, E, 8, f"wB97X energy, PK {scf_subtype}, {reference}")
