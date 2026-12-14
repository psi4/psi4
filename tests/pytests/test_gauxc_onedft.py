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


# GauXC v1.1-r73+skala host (CPU) OneDFT gradients misassign the per-point energy density between grid batches of
#   the same atom (exc_grad_local_work_onedft_ sorts tasks by workload before distributing eps_on_grid), so the
#   grid-weight-derivative term is slightly wrong: ~1e-6 at 80/590, varying with batch size and screening. Energies
#   and SCF are unaffected. Gradient checks below are sharp but xfail when the error is in that bug's range.
GAUXC_EPS_ORDER_BUG = (1.e-9, 1.e-5)


def _compare_gradient_or_xfail(expected, computed, atol, label):
    err = abs(expected.np - computed.np).max()
    if atol < err < GAUXC_EPS_ORDER_BUG[1] and not psi4.core.get_option("SCF", "GAUXC_USE_GPU"):
        pytest.xfail(f"{label}: max error {err:.1e}; GauXC host OneDFT gradient eps-ordering bug")
    assert psi4.compare_values(expected, computed, label, atol=atol)


@uusing("gauxc_onedft")
def test_onedft_lda_gradient_matches_libxc(h2o):
    """GauXC's lda.fun is Slater exchange, so its energy and gradient must match LibXC LDA_X through GauXC."""
    libxc_x = {"name": "LibXC-X", "x_functionals": {"LDA_X": {}}, "c_functionals": {}}
    onedft_x = {"name": "OneDFT-X", "onedft": {"model": "lda.fun"}}
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "dft_xc_integrator_packages": ["gauxc"], **GRID})
    e_libxc, wfn_libxc = psi4.energy("scf", dft_functional=libxc_x, return_wfn=True)
    e_onedft, wfn_onedft = psi4.energy("scf", dft_functional=onedft_x, return_wfn=True)
    assert psi4.compare_values(e_libxc, e_onedft, "OneDFT LDA-x vs LibXC LDA_X energy", atol=1.e-9)
    g_libxc = psi4.gradient("scf", dft_functional=libxc_x, ref_wfn=wfn_libxc)
    g_onedft = psi4.gradient("scf", dft_functional=onedft_x, ref_wfn=wfn_onedft)
    _compare_gradient_or_xfail(g_libxc, g_onedft, 1.e-9, "OneDFT LDA-x vs LibXC LDA_X gradient")


# Synthetic model reading GauXC's nonlocal features (grid and atomic coordinates, per-atom grid weights and sizes),
#   which Skala needs and the bundled lda/pbe/tpss.fun do not. See test_gauxc_onedft/make_nonlocal_test_model.py.
NONLOCAL = {
    "name": "OneDFT-nonlocal-test",
    "onedft": {"model": str(Path(__file__).parent / "test_gauxc_onedft" / "nonlocal_test.fun")},
}


@pytest.mark.parametrize("gauxc_exec", [
    pytest.param(False, id="cpu", marks=[*using("gauxc_onedft"), *using("gauxc_cpu")]),
    pytest.param(True, id="gpu", marks=[*using("gauxc_onedft"), *using("gauxc_gpu"), *using("cuda")]),
])
def test_onedft_nonlocal_energy(h2o, gauxc_exec):
    psi4.set_options({
        "basis": "cc-pvdz",
        "d_convergence": 10,
        "dft_xc_integrator_packages": ["gauxc"],
        "gauxc_use_gpu": gauxc_exec,
        **GRID,
    })
    e_rks = psi4.energy("scf", dft_functional=NONLOCAL)
    # regression value (CPU); guards the feature plumbing (layout, units, atom ordering) against silent change
    assert psi4.compare_values(-76.7650063756, e_rks, "nonlocal model RKS energy", atol=1.e-6)

    psi4.set_options({"reference": "uks"})
    e_uks = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_rks, e_uks, "nonlocal model RKS vs UKS", atol=1.e-8)


@uusing("gauxc_onedft")
def test_onedft_nonlocal_invariance():
    """Coordinate-dependent features must not depend on point-group symmetry, Psi4's frame, or placement."""
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "dft_xc_integrator_packages": ["gauxc"], **GRID})
    zmat = "0 1\nO\nH 1 1.0\nH 1 1.0 2 101.5\n"
    psi4.geometry(zmat)
    e_sym = psi4.energy("scf", dft_functional=NONLOCAL)
    psi4.geometry(zmat + "symmetry c1\n")
    e_c1 = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_sym, e_c1, "nonlocal model C2v vs C1", atol=1.e-8)
    # off-origin, off-axis molecule: kept where placed vs moved to Psi4's standard frame
    placed = """
        0 1
        O 1.3 -0.7 2.1
        H 2.3 -0.7 2.1
        H 1.1 0.28 2.1
    """
    psi4.geometry(placed)
    e_reoriented = psi4.energy("scf", dft_functional=NONLOCAL)
    psi4.geometry(placed + "no_com\nno_reorient\n")
    e_placed = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_reoriented, e_placed, "nonlocal model reoriented vs placed", atol=1.e-8)


@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o_cation", id="uks"),
])
@pytest.mark.slow
@uusing("gauxc_onedft")
def test_onedft_nonlocal_gradient(reference, mol, request):
    """Analytic gradient, including derivatives through grid and atomic coordinates, against finite differences."""
    request.getfixturevalue(mol)
    psi4.set_options({
        "basis": "cc-pvdz",
        "reference": reference,
        "d_convergence": 10,
        "points": 5,
        "disp_size": 0.0025,  # the model's high derivatives leave ~2e-7 5-point error at the default 0.005
        "dft_xc_integrator_packages": ["gauxc"],
        **GRID,
    })
    analytic = psi4.gradient("scf", dft_functional=NONLOCAL)
    findif = psi4.gradient("scf", dft_functional=NONLOCAL, dertype=0)
    _compare_gradient_or_xfail(findif, analytic, 1.e-7, f"{reference} nonlocal model gradient")
