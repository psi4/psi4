from pathlib import Path

import pytest

import psi4

from addons import using, uusing

pytestmark = [pytest.mark.psi, pytest.mark.api]

# GauXC ships TorchScript models of traditional functionals, registered as onedft-pbe and onedft-tpss. They
#   are analytic, but with float32 parameters (e.g., PBE beta = 0.066725 vs LibXC's 0.06672455...), unscreened
#   low densities, and autograd potentials, so they track LibXC closely but not to the usual 1e-6.
GRID = {"dft_radial_points": 80, "dft_spherical_points": 590}


@pytest.fixture
def h2o():
    return psi4.geometry("""
        0 1
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)


@pytest.fixture
def h2o_cation():
    return psi4.geometry("""
        1 2
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)


def test_onedft_registration():
    """Learned functionals are methods only when this build can run them."""
    available = psi4.addons("gauxc_onedft")
    procedures = psi4.driver.procedures
    assert ("skala" in procedures["energy"]) == available
    assert ("skala" in procedures["gradient"]) == available
    assert "td-skala" not in procedures["energy"]
    assert "skala" not in procedures["hessian"]
    for name in ["onedft-pbe", "onedft-tpss"]:
        assert (name in procedures["gradient"]) == available
    # the GauXC models must not shadow the LibXC functionals
    assert "td-pbe" in procedures["energy"]
    assert "td-tpss" in procedures["energy"]


@pytest.mark.parametrize("reference", ["rks", "uks"])
@pytest.mark.quick
@uusing("gauxc_onedft")
def test_onedft_requires_gauxc_integrator(h2o, reference):
    psi4.set_options({"basis": "sto-3g", "reference": reference})
    with pytest.raises(Exception, match="No DensityFunctionalIntegratorManager managed to initialize"):
        psi4.energy("onedft-pbe")
    # the dispatcher's per-integrator reasons go to the output file
    psi4.core.flush_outfile()
    assert "evaluated only by GauXC" in Path("pytest_output.dat").read_text(errors="replace")


@pytest.mark.parametrize("functional", ["pbe", "tpss"])
@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o", id="uks-closed"),
    pytest.param("uks", "h2o_cation", id="uks-open"),
])
@pytest.mark.parametrize("gauxc_exec", [
    pytest.param(False, id="cpu", marks=[*using("gauxc_onedft"), *using("gauxc_cpu")]),
    pytest.param(True, id="gpu", marks=[*using("gauxc_onedft"), *using("gauxc_gpu"), *using("cuda")]),
])
def test_onedft_energy(functional, reference, mol, gauxc_exec, request):
    """The GauXC OneDFT model of a functional tracks the LibXC functional, both through GauXC."""
    request.getfixturevalue(mol)
    psi4.set_options({
        "basis": "cc-pvdz",
        "reference": reference,
        "d_convergence": 8,
        "dft_xc_integrator_packages": ["gauxc"],
        "gauxc_use_gpu": gauxc_exec,
        **GRID,
    })
    e_libxc = psi4.energy(functional)
    e_onedft = psi4.energy(f"onedft-{functional}")
    # measured for H2O/cc-pVDZ: PBE ~3.5e-6 Eh
    assert psi4.compare_values(e_libxc, e_onedft, 5, f"{reference} OneDFT {functional} model vs LibXC")


@uusing("gauxc_onedft")
def test_onedft_rks_matches_uks(h2o):
    """RKS enters GauXC's UKS-only OneDFT path as Ds = 2 Da, Dz = 0, so must equal UKS on a closed shell."""
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "dft_xc_integrator_packages": ["gauxc"], **GRID})
    psi4.set_options({"reference": "rks"})
    e_rks = psi4.energy("onedft-pbe")
    psi4.set_options({"reference": "uks"})
    e_uks = psi4.energy("onedft-pbe")
    assert psi4.compare_values(e_rks, e_uks, 8, "OneDFT PBE model RKS vs UKS")


@pytest.mark.parametrize("functional", ["pbe", "tpss"])
@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o_cation", id="uks"),
])
@pytest.mark.slow
@uusing("gauxc_onedft")
def test_onedft_gradient(functional, reference, mol, request):
    """Analytic OneDFT gradient against finite differences of OneDFT energies."""
    request.getfixturevalue(mol)
    psi4.set_options({
        "basis": "cc-pvdz",
        "reference": reference,
        "d_convergence": 10,
        "points": 5,
        "dft_xc_integrator_packages": ["gauxc"],
        **GRID,
    })
    analytic = psi4.gradient(f"onedft-{functional}")
    findif = psi4.gradient(f"onedft-{functional}", dertype=0)
    # grid-weight derivatives may be absent from the analytic gradient, hence the loose tolerance
    assert psi4.compare_values(findif, analytic, 5, f"{reference} OneDFT {functional} model gradient")
