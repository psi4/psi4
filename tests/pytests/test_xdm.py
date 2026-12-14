import re
import numpy as np
import psi4
import pytest
from addons import uusing
from qcengine.exceptions import InputError

from psi4.driver import task_planner as planner
from psi4.driver.procrouting import dft, proc, xdm_params

pytestmark = [pytest.mark.psi, pytest.mark.api]


@pytest.mark.xdm
def test_water_xdm():
    """Verify XDM energy bookkeeping for a single water molecule.

    Checks that the reported dispersion correction equals the difference between
    `b3lyp-xdm` and plain `b3lyp`, and that wavefunction variables are
    internally consistent.
    """
    mol = psi4.geometry("""
0 1
O    -1.55100700  -0.11452000   0.00000000
H    -1.93425900   0.76250300   0.00000000
H    -0.59967700   0.04071200   0.00000000
units angstrom
    """)
    psi4.set_options({
        "basis": "cc-pvdz",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
    })
    e_reg, wfn = psi4.energy("b3lyp", molecule=mol, return_wfn=True)
    psi4.set_options({"BASIS_GUESS": "sto-3g"})
    e, wfn = psi4.energy("b3lyp-xdm", molecule=mol, return_wfn=True)
    psi4.set_options({"BASIS_GUESS": False})
    wfn_vars = wfn.variables()
    assert np.isclose(wfn.energy(), e, rtol=0.0, atol=1.0e-12)
    direct_xdm = psi4.core.XDMDispersion.build("b3lyp", 0.5, 1.0)
    for hf_fraction in (-0.1, 1.1):
        with pytest.raises(ValueError, match="exact-exchange fraction must be between 0 and 1"):
            direct_xdm.compute_energy(wfn, hf_fraction)
    for functional_name, hf_fraction in (("lc-wpbe", 0.20), ("cam-b3lyp", 0.20), ("hse06", 0.20)):
        range_xdm = psi4.core.XDMDispersion.build(functional_name, 0.5, 1.0)
        with pytest.raises(ValueError, match="modified exact exchange is unsupported for range-separated functional"):
            range_xdm.compute_energy(wfn, hf_fraction)
    assert "DISPERSION CORRECTION ENERGY" in wfn_vars
    assert np.isclose(wfn_vars["DISPERSION CORRECTION ENERGY"], e - e_reg, rtol=0.0, atol=1e-6)
    assert np.isclose(
        wfn_vars["DFT TOTAL ENERGY"] - wfn_vars["DISPERSION CORRECTION ENERGY"],
        e_reg,
        rtol=0.0,
        atol=1e-6,
    )

    psi4.set_options({"REFERENCE": "UKS"})
    e_uks = psi4.energy("b3lyp-xdm", molecule=mol)
    assert psi4.compare_values(e, e_uks, 8, "RKS and UKS XDM energies")
    psi4.set_options({"REFERENCE": "RKS"})


@pytest.mark.xdm
@pytest.mark.parametrize("alias,canonical", [("bhahlyp-xdm", "bhandhlyp-xdm"), ("b971-xdm", "b97-1-xdm")])
def test_xdm_basis_guess_alias(alias, canonical):
    """The small-basis SCF needs the registered parent functional, without XDM."""
    mol = psi4.geometry("H 0 0 0\nH 0 0 0.74")
    psi4.set_options({"basis": "aug-cc-pvdz"})
    reference = psi4.energy(canonical, molecule=mol)
    psi4.set_options({"basis_guess": "3-21g"})
    assert psi4.energy(alias, molecule=mol) == pytest.approx(reference, abs=1.e-8)


@pytest.mark.xdm
def test_h2o_ghosts():
    """Ghost atoms enter the Hirshfeld promolecule but not the pair sum.

    The pairwise outputs of a counterpoise monomer are sized by its real atoms;
    see test_xdm_counterpoise_ghost_superposition for the CP interaction energy.
    """

    m = psi4.geometry("""
0 1
Gh(O)    -1.55100700  -0.11452000   0.00000000
Gh(H)    -1.93425900   0.76250300   0.00000000
Gh(H)    -0.59967700   0.04071200   0.00000000
--
0 1
O    1.35062500   0.11146900   0.00000000
H    1.68039800  -0.37374100  -0.75856100
H    1.68039800  -0.37374100   0.75856100
units angstrom
    """)
    psi4.set_options({
        "basis": "sto-3g",
        "XDM_DISPERSION_PARAMETERS": [0.5, 1.0],
    })
    e_m, wfn_m = psi4.energy("b3lyp-xdm", molecule=m, return_wfn=True)
    disp_corr = wfn_m.variables()["DISPERSION CORRECTION ENERGY"]
    # Ghosts are in the Hirshfeld promolecule; only the pair sum excludes them.
    ref_disp_corr = -0.004840010759573224
    assert np.isclose(disp_corr, ref_disp_corr,
                      atol=1e-6), (f"Expected dispersion correction {ref_disp_corr}, got {disp_corr}")
    assert wfn_m.variables()["XDM C6 COEFFICIENTS"].shape == (3, 3)
    for variable in (
            "XDM C6 COEFFICIENTS",
            "XDM C8 COEFFICIENTS",
            "XDM C10 COEFFICIENTS",
            "XDM RC COEFFICIENTS",
    ):
        coefficients = wfn_m.variables()[variable].np
        assert np.all(np.isfinite(coefficients))
        assert np.all(np.diag(coefficients) > 0.0)
    pairwise_energy = wfn_m.variables()["XDM PAIRWISE ENERGY"].np
    assert np.allclose(np.diag(pairwise_energy), 0.0, atol=0.0)
    assert np.isclose(pairwise_energy.sum(), disp_corr, atol=1.0e-12)
    m = psi4.geometry("""
0 1
O    1.35062500   0.11146900   0.00000000
H    1.68039800  -0.37374100  -0.75856100
H    1.68039800  -0.37374100   0.75856100

units angstrom
    """)
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
        "XDM_DISPERSION_PARAMETERS": [0.5, 1.0],
    })
    e_m, wfn_m = psi4.energy("b3lyp-xdm", molecule=m, return_wfn=True)
    assert wfn_m.variables()["XDM C6 COEFFICIENTS"].shape == (3, 3)
    disp_corr = wfn_m.variables()["DISPERSION CORRECTION ENERGY"]
    ref_disp_corr = -0.004982082759239244
    assert np.isclose(disp_corr, ref_disp_corr,
                      atol=1e-6), (f"Expected dispersion correction {ref_disp_corr}, got {disp_corr}")


@pytest.mark.xdm
@uusing("qcmanybody")
def test_h2o_nh3_xdm_nocp():
    """Validate no-CP energies, CP parameter routing, and unsupported CP/CBS combinations."""

    dimer = psi4.geometry("""0 1
N -1.578718 -0.046611 0.000000
H -2.158621 0.136396 -0.809565
H -2.158621 0.136396 0.809565
H -0.849471 0.658193 0.000000
--
0 1
O    2.35062500   0.11146900   0.00000000
H    2.68039800  -0.37374100  -0.75856100
H    2.68039800  -0.37374100   0.75856100

units angstrom
    """)
    psi4.set_options({"basis": "cc-pvdz"})

    for bsse_type, counterpoise in [("cp", True), ("vmfc", True), ("nocp", False)]:
        plan = planner.task_planner("energy", "b3lyp-xdm", dimer, bsse_type=bsse_type)
        assert isinstance(plan, planner.ManyBodyComputer)
        assert all(task.keywords["XDM_COUNTERPOISE"] is counterpoise for task in plan.task_list.values())
    # CP and noCP take different damping parameters but share the dimer task.
    with pytest.raises(psi4.ValidationError, match="run bsse_type='nocp' separately"):
        planner.task_planner("energy", "b3lyp-xdm", dimer, bsse_type=["nocp", "vmfc"])
    # KB49 has no counterpoise fit for Pople bases; the subtask's error reaches the driver through QCEngine.
    with pytest.raises(InputError, match=re.escape("No fitted BJ parameters for b3lyp/6-31+g* with model kb49 (counterpoise)")):
        psi4.energy("b3lyp-xdm/6-31+g*", molecule=dimer, bsse_type="cp")
    psi4.set_options({"basis": "cc-pvdz"})  # the slash basis above persists
    with pytest.raises(psi4.ValidationError, match="XDM is not supported in CBS composites"):
        planner.task_planner("energy", "b3lyp-xdm/cc-pv[d,t]z", dimer, bsse_type="cp")

    # Match the input-frame grids used for these reference energies and the KB49 no-CP fit.
    psi4.set_options({"dft_grid_orientation": "input"})
    e_kb49 = psi4.energy("b3lyp-xdm", molecule=dimer, bsse_type="nocp")
    assert psi4.compare_values(e_kb49, -0.002128165643654256, 8, "No-CP XDM/cc-pVDZ energy")

    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
        "XDM_DISPERSION_PARAMETERS": [0.5, 1.0],
    })
    e_nocp = psi4.energy("b3lyp-xdm", molecule=dimer, bsse_type="nocp")
    assert psi4.compare_values(e_nocp, -0.0006344356, 8, "No-CP XDM energy")


@pytest.mark.xdm
def test_xdm_models_and_alias():
    """Check XDM model aliasing and explicit LOS-II selection.

    Verifies that ``-xdm`` and ``-xdm(kb49)`` are equivalent, and that
    ``-xdm(los-ii)`` selects the LoS-II parameter table. LoS-II has no cc-pVDZ
    fit, so its selection is checked without an SCF calculation.
    """

    mol = psi4.geometry("""
0 1
O    -1.55100700  -0.11452000   0.00000000
H    -1.93425900   0.76250300   0.00000000
H    -0.59967700   0.04071200   0.00000000
units angstrom
    """)
    psi4.set_options({
        "basis": "cc-pvdz",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
    })

    e_alias = psi4.energy("b3lyp-xdm", molecule=mol)
    e_kb49 = psi4.energy("b3lyp-xdm(kb49)", molecule=mol)

    assert psi4.compare_values(e_alias, e_kb49, 10, "-XDM alias equals -XDM(KB49)")
    _, los_ii_dispersion = dft.build_superfunctional("b3lyp-xdm(los-ii)", True)
    assert los_ii_dispersion["params"]["xdm_model"] == "los-ii"

    # Missing counterpoise fits must fail rather than fall back to no-CP.
    psi4.set_options({"XDM_COUNTERPOISE": True})
    with pytest.raises(psi4.ValidationError, match=re.escape("b3lyp/6-31+g* with model kb49 (counterpoise)")):
        psi4.energy("b3lyp-xdm/6-31+g*", molecule=mol)

    assert xdm_params.get_xdm_bj_params("b3lyp", "aug-cc-pvdz", model="los-ii") == (0.362043, 2.452093)
    assert xdm_params.get_xdm_bj_params("b3lyp", "aug-cc-pvdz", model="los-ii", counterpoise=True) == (0.3880, 2.1781)
    assert xdm_params.get_xdm_bj_params("pbe0", "aug-cc-pvdz", model="LOS-II", counterpoise=True) == (0.1592, 3.3865)
    # psi4-1.12 KB49 refits
    assert xdm_params.get_xdm_bj_params("b3lyp", "cc-pvdz") == (0.0000, 3.8589)
    assert xdm_params.get_xdm_bj_params("pbe0", "cc-pvtz", model="kb49") == (0.0000, 4.1133)
    assert xdm_params.get_xdm_bj_params("b3lyp", "cc-pvdz", counterpoise=True) == (0.6541, 1.2844)
    assert xdm_params.get_xdm_bj_params("cam-b3lyp", "aug-cc-pvtz", counterpoise=True) == (0.2880, 2.9175)
    with pytest.raises(KeyError):
        xdm_params.get_xdm_bj_params("b3lyp", "6-31+g*", counterpoise=True)


@pytest.mark.xdm
def test_xdm_unsupported_functional():
    """Ensure unsupported functionals fail unless parameters are provided."""

    mol = psi4.geometry("""
0 1
O    -1.55100700  -0.11452000   0.00000000
H    -1.93425900   0.76250300   0.00000000
H    -0.59967700   0.04071200   0.00000000
units angstrom
    """)
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
    })
    err_msg = ("XDMDispersion: No fitted BJ parameters for hf/sto-3g with model kb49 (no-CP). "
               "Provide [a1, a2] through XDM_DISPERSION_PARAMETERS.")
    with pytest.raises(
            psi4.ValidationError,
            match=re.escape(err_msg),
    ):
        psi4.energy("hf-xdm", molecule=mol)
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 590,
        "DFT_RADIAL_POINTS": 99,
        "XDM_DISPERSION_PARAMETERS": [0.5, 1.0],
    })
    e_ref = -74.9690725681
    e = psi4.energy("hf-xdm", molecule=mol)
    assert psi4.compare_values(e, e_ref, 8, "HF-XDM energy with custom parameters")


@pytest.mark.xdm
def test_xdm_rejects_unknown_parameter_keys():
    bad_functional = {
        "name": "TYPO-XDM",
        "xc_functionals": {
            "HYB_GGA_XC_B3LYP": {}
        },
        "dispersion": {
            "type": "xdm",
            "params": {
                "xdm_modle": "los-ii"
            }
        },
    }
    with pytest.raises(psi4.ValidationError, match="Unsupported XDM dispersion params.*xdm_modle"):
        dft.build_superfunctional(bad_functional, True)


@pytest.mark.xdm
@uusing("qcmanybody")
def test_xdm_mixed_levels_preserve_analytic_gradients():
    """Only the ``levels`` entries that actually use XDM are planned as finite differences."""

    dimer = psi4.geometry("""0 1
N -1.578718 -0.046611 0.000000
H -2.158621 0.136396 -0.809565
H -2.158621 0.136396 0.809565
H -0.849471 0.658193 0.000000
--
0 1
O    2.35062500   0.11146900   0.00000000
H    2.68039800  -0.37374100  -0.75856100
H    2.68039800  -0.37374100   0.75856100
units angstrom
    """)
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 302,
        "DFT_RADIAL_POINTS": 75,
        "XDM_DISPERSION_PARAMETERS": [0.5, 1.0],
    })
    findif_kwargs = dict(findif_verbose=1, findif_stencil_size=3, findif_step_size=0.005)

    plan = planner.task_planner("gradient",
                        "b3lyp",
                        dimer,
                        bsse_type="nocp",
                        levels={
                            1: "b3lyp-xdm",
                            2: "b3lyp"
                        },
                        **findif_kwargs)
    assert isinstance(plan, planner.ManyBodyComputer)

    planned = {}
    for task in plan.task_list.values():
        planned.setdefault(task.method.lower(), set()).add(type(task))

    assert planned["b3lyp-xdm"] == {planner.FiniteDifferenceComputer}
    assert planned["b3lyp"] == {planner.AtomicComputer}

    with pytest.raises(psi4.ValidationError, match="XDM is not supported in CBS composites"):
        planner.task_planner("gradient", "b3lyp", dimer, bsse_type="nocp",
                             levels={1: "b3lyp-xdm/cc-pv[d,t]z", 2: "b3lyp"})

    # Separate fixed-basis XDM and non-XDM CBS levels are not an XDM composite.
    plan = planner.task_planner("energy", "hf", dimer, bsse_type="nocp",
                                levels={1: "hf/cc-pv[d,t]z", 2: "b3lyp-xdm/sto-3g"})
    assert {type(task) for task in plan.task_list.values()} == {planner.CompositeComputer, planner.AtomicComputer}

    # A user-requested analytic gradient is still refused because one level needs XDM.
    with pytest.raises(NotImplementedError, match="Analytic XDM gradients are not implemented"):
        planner.task_planner("gradient",
                     "b3lyp",
                     dimer,
                     bsse_type="nocp",
                     dertype=1,
                     levels={
                         1: "b3lyp-xdm",
                         2: "b3lyp"
                     },
                     **findif_kwargs)


@pytest.mark.xdm
@pytest.mark.parametrize("driver,method,spec", [
    ("energy", "b3lyp-xdm/cc-pv[d,t]z", {}),
    ("gradient", "cbs", {"scf_wfn": "b3lyp-xdm", "scf_basis": "sto-3g"}),
    ("energy", "cbs", {"cbs_metadata": [{"wfn": "hf", "basis": "sto-3g"},
                                        {"wfn": "mp2", "wfn_lo": "pbe0-xdm(los-ii)", "basis": "sto-3g"}]}),
    ("energy", "scf/cc-pv[d,t]z", {"dft_functional": {"dispersion": {"type": "xdm"}}}),
])
def test_xdm_rejects_cbs(driver, method, spec):
    mol = psi4.geometry("He")
    with pytest.raises(psi4.ValidationError, match="XDM is not supported in CBS composites"):
        planner.task_planner(driver, method, mol, **spec)


@pytest.mark.xdm
def test_xdm_runtime_exchange_changes_free_volume():
    """Check the fitted B3LYP volume and interpolation at a modified exchange fraction."""
    mol = psi4.geometry("0 1\nH 0 0 0\nH 0 0 1.5\nunits angstrom")
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 110,
        "DFT_RADIAL_POINTS": 50,
    })
    _, wfn = psi4.energy("b3lyp", molecule=mol, return_wfn=True)
    xdm = psi4.core.XDMDispersion.build("b3lyp", 0.5, 1.0)

    # H reference data from xdm_data.cc: free polarizability [angstrom^3],
    # B3LYP volume, and the midpoint of the 25%/50% exchange volumes [bohr^3].
    # Use the data table's legacy bohr conversion rather than a newer constant.
    alpha_free = 0.6668 / 0.52917720859**3
    for fraction, free_volume in (
        (0.20, 8.3489695345990036),
        (0.375, (8.2794385587230224 + 7.9275669093485428) / 2),
    ):
        xdm.compute_energy(wfn, fraction)
        props = wfn.array_variable("XDM ATOMIC PROPERTIES").np
        # alpha_atom / volume_atom = alpha_free / volume_free.
        np.testing.assert_allclose(props[:, 7] / props[:, 3], alpha_free / free_volume,
                                   rtol=1.0e-12, atol=0.0)


@pytest.mark.xdm
def test_xdm_modified_exchange_heavy_elements_use_lsda_volumes():
    """Beyond Ne, a modified or unknown global exact-exchange fraction uses the LSDA/UGBS free-atom
    volumes (the postg convention) instead of raising."""
    mol = psi4.geometry("0 1\nCl 0 0 0\nCl 0 0 2.0\nunits angstrom")
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 110,
        "DFT_RADIAL_POINTS": 50,
    })
    _, wfn = psi4.energy("b3lyp", molecule=mol, return_wfn=True)
    xdm = psi4.core.XDMDispersion.build("b3lyp", 0.5, 1.0)

    unknown_xdm = psi4.core.XDMDispersion.build("m06-2x", 0.5, 1.0)
    # Cl reference data from xdm_data.cc, with the table's legacy bohr conversion.
    # Both fallback routes must use the actual LSDA volume, not just agree.
    alpha_free = 2.1800 / 0.52917720859**3
    for model, fraction, free_volume in (
        (xdm, 0.20, 66.225085507692555),  # fitted B3LYP
        (xdm, 0.50, 66.372),  # modified exchange: LSDA/UGBS
        (unknown_xdm, 0.50, 66.372),  # unknown functional: LSDA/UGBS
    ):
        assert np.isfinite(model.compute_energy(wfn, fraction))
        props = wfn.array_variable("XDM ATOMIC PROPERTIES").np
        np.testing.assert_allclose(props[:, 7] / props[:, 3], alpha_free / free_volume,
                                   rtol=1.0e-12, atol=0.0)


@pytest.mark.xdm
def test_xdm_b86bpbe25x_uses_pbe0_free_volumes():
    """B86bPBE-25X: fitted parameter lookup, PBE0 free-atom volumes for all elements, energy bookkeeping."""

    a1, a2 = xdm_params.get_xdm_bj_params("b86bpbe-25x", "def2-tzvp_d-split")
    assert (a1, a2) == pytest.approx((0.7262, 1.5175))

    mol = psi4.geometry("0 1\nCl 0 0 0\nCl 0 0 2.0\nunits angstrom")
    psi4.set_options({
        "basis": "sto-3g",
        "DFT_SPHERICAL_POINTS": 110,
        "DFT_RADIAL_POINTS": 50,
        "XDM_DISPERSION_PARAMETERS": [a1, a2],
    })
    e_dft, wfn = psi4.energy("b86bpbe-25x", molecule=mol, return_wfn=True)
    assert wfn.functional().x_alpha() == pytest.approx(0.25)

    e_named = psi4.core.XDMDispersion.build("b86bpbe-25x", a1, a2).compute_energy(wfn, 0.25)
    c6_named = wfn.array_variable("XDM C6 COEFFICIENTS").np[0, 1]
    e_pbe0 = psi4.core.XDMDispersion.build("pbe0", a1, a2).compute_energy(wfn, 0.25)
    c6_pbe0 = wfn.array_variable("XDM C6 COEFFICIENTS").np[0, 1]
    assert psi4.compare_values(e_pbe0, e_named, 12, "B86bPBE-25X XDM energy with PBE0 free-atom volumes")
    assert psi4.compare_values(c6_pbe0, c6_named, 10, "B86bPBE-25X C6 with PBE0 free-atom volumes")
    e_generic = psi4.core.XDMDispersion.build("m06-2x", a1, a2).compute_energy(wfn, 0.25)
    assert not np.isclose(e_generic, e_named, rtol=1.0e-10, atol=1.0e-12)

    e_xdm = psi4.energy("b86bpbe-25x-xdm", molecule=mol)
    assert psi4.compare_values(e_dft + e_named, e_xdm, 8, "B86bPBE-25X-XDM total energy")
    assert psi4.compare_values(e_named, psi4.variable("DISPERSION CORRECTION ENERGY"), 8, "B86bPBE-25X-XDM dispersion energy")


@pytest.mark.xdm
def test_xdm_rejects_double_dispersion():
    """Reject adding XDM to either nonlocal correlation or an existing pair correction."""
    psi4.set_options({"basis": "cc-pvdz", "XDM_DISPERSION_PARAMETERS": [0.5, 1.0]})
    with pytest.raises(psi4.ValidationError, match="XDM cannot be combined.*VV10"):
        proc.build_functional_and_disp("wb97m-v-xdm", True)
    with pytest.raises(psi4.ValidationError, match="XDM cannot be combined.*'d3bj(?:2b)?'.*dispersion"):
        proc.build_functional_and_disp("b3lyp-d3bj-xdm", True)


@pytest.mark.xdm
def test_xdm_gradient_functional_inputs():
    """Displacements can carry a functional definition, but not a Python function."""
    mol = psi4.geometry("H 0 0 0\nH 0 0 0.74")
    psi4.set_options({"basis": "aug-cc-pvdz", "dft_radial_points": 50, "dft_spherical_points": 110})
    definition = dft.dft_builder.functionals["b3lyp-xdm"]

    def factory(name, npoints, deriv, restricted):
        return dft.build_superfunctional(definition, restricted, npoints, deriv)

    with pytest.raises(psi4.ValidationError, match="callable dft_functional.*named.*dictionary"):
        psi4.gradient("scf", molecule=mol, dft_functional=factory, return_plan=True)

    direct = psi4.energy("scf", molecule=mol, dft_functional=factory)
    assert direct == pytest.approx(psi4.energy("b3lyp-xdm", molecule=mol), abs=1.e-8)
    named = psi4.gradient("b3lyp-xdm", molecule=mol)
    structured = psi4.gradient("scf", molecule=mol, dft_functional=definition)
    np.testing.assert_allclose(structured.np, named.np, atol=1.e-8, rtol=0)


@pytest.mark.xdm
def test_xdm_gradient_produces_attraction():
    """The XDM gradient must add real intermolecular attraction.

    A broken or silently omitted XDM gradient leaves the dispersion-free DFT gradient,
    which does not pull a stretched closed-shell dimer together. At a stretched Ne2
    separation the XDM gradient must point inward (dE/dR > 0, so the energy falls as the
    atoms approach) and must exceed the plain-B3LYP gradient by the finite-difference
    derivative of :psivar:`DISPERSION CORRECTION ENERGY`.
    """
    BOHR = 0.52917721067
    R, step = 4.0, 0.01

    psi4.set_options({
        "basis": "cc-pvdz",
        "DFT_SPHERICAL_POINTS": 302,
        "DFT_RADIAL_POINTS": 75,
        "scf__e_convergence": 1e-11,
        "scf__d_convergence": 1e-10,
    })

    def dimer(r):
        return psi4.geometry(f"0 1\nNe 0 0 0\nNe 0 0 {r}\nunits angstrom")

    def dEdR(method, r):
        # z-gradient of the second atom is dE/dR for this collinear dimer, in Eh/bohr
        return np.asarray(psi4.gradient(method, molecule=dimer(r)))[1, 2]

    def edisp(r):
        psi4.energy("b3lyp-xdm", molecule=dimer(r))
        return psi4.variable("DISPERSION CORRECTION ENERGY")

    d_xdm = dEdR("b3lyp-xdm", R)
    d_b3lyp = dEdR("b3lyp", R)

    assert d_xdm > 0.0, f"XDM gradient is not attractive at {R} A: dE/dR = {d_xdm:.3e}"
    assert d_xdm > d_b3lyp, (f"XDM gradient ({d_xdm:.3e}) is not more attractive than B3LYP ({d_b3lyp:.3e})")

    fd_disp = (edisp(R + step) - edisp(R - step)) / (2 * step) * BOHR
    assert np.isclose(d_xdm - d_b3lyp, fd_disp,
                      atol=5e-6), (f"XDM-minus-B3LYP gradient {d_xdm - d_b3lyp:.4e} does not match "
                                   f"d(DISPERSION CORRECTION ENERGY)/dR {fd_disp:.4e}")


def _water_dimer_8a(ghost=None):
    """Water dimer from the S22 geometry with monomer B pushed to R(O-O) = 8 A.

    ``ghost`` = "A" or "B" makes that monomer ghost atoms.
    """
    a = [("O", -1.551007, -0.114520, 0.0), ("H", -1.934259, 0.762503, 0.0), ("H", -0.599677, 0.040712, 0.0)]
    b = [("O", 1.350625, 0.111469, 0.0), ("H", 1.680398, -0.373741, -0.758561),
         ("H", 1.680398, -0.373741, 0.758561)]
    xa, xb = np.array([x[1:] for x in a]), np.array([x[1:] for x in b])
    u = (xb[0] - xa[0]) / np.linalg.norm(xb[0] - xa[0])
    xb = xb - xb[0] + xa[0] + 8.0 * u

    def block(atoms, xyz, as_ghost):
        return "\n".join(f"{'Gh(' + s + ')' if as_ghost else s} {x:.8f} {y:.8f} {z:.8f}"
                         for (s, *_), (x, y, z) in zip(atoms, xyz))

    tail = "\nunits angstrom\nno_com\nno_reorient\nsymmetry c1\n"
    return ("0 1\n" + block(a, xa, ghost == "A") + "\n--\n0 1\n" + block(b, xb, ghost == "B") + tail)


@pytest.mark.xdm
@uusing("qcmanybody")
def test_xdm_counterpoise_ghost_superposition():
    """
    Counterpoise XDM keeps ghosts in the Hirshfeld promolecule and superposes
    partner moments.

    Long-range regression for the CP ghost treatment (see xdm.rst, "Ghost
    Atoms"). Uses the large-a1 (0.7259, 1.3140 A) of the retired KB49 noCP
    B3LYP/aug-cc-pVDZ fit, where the superposition artefact is largest.
    Retain these explicit damping parameters with cc-pVDZ to test the
    superposition algorithm, not the quality of a fitted interaction energy.
    Check the many-body CP subtraction against explicit partner-moment
    superposition, without assuming agreement with no-CP or pair-only energies.
    """
    psi4.set_options({
        "basis": "cc-pvdz",
        "scf_type": "df",
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-8,
        "XDM_DISPERSION_PARAMETERS": [0.7259, 1.3140],
    })
    kj = psi4.constants.hartree2kJmol

    def run(ghost):
        mol = psi4.geometry(_water_dimer_8a(ghost))
        _, wfn = psi4.energy("b3lyp-xdm", molecule=mol, return_wfn=True)
        return mol, wfn

    mol_cp, wfn_cp = run("B")
    _, wfn_cpb = run("A")
    _, wfn_dim = run(None)

    props_cp = wfn_cp.variable("XDM ATOMIC PROPERTIES").np
    props_cpb = wfn_cpb.variable("XDM ATOMIC PROPERTIES").np
    assert props_cp.shape == (6, 8)
    assert np.array_equal(props_cp[:, 1], [1, 1, 1, 0, 0, 0])
    # The ghost centres hold part of the monomer's density tail: they are in the promolecule.
    assert np.all(props_cp[3:, 2] > 0.0)
    assert psi4.compare_values(10.0, props_cp[:, 2].sum(), 4, "CP monomer electrons over real + ghost centres")

    # Re-evaluating the stored properties reproduces the job's own XDM energy.
    xdm = psi4.core.XDMDispersion(0.7259, 1.3140 / psi4.constants.bohr2angstroms, "b3lyp")
    coords = psi4.core.Matrix.from_array(mol_cp.geometry().np)
    assert psi4.compare_values(wfn_cp.variable("DISPERSION CORRECTION ENERGY"),
                          xdm.energy_from_properties(coords, psi4.core.Matrix.from_array(props_cp)), 12,
                          "energy_from_properties reproduces the CP monomer XDM energy")

    # Superposing the partner's ghost-centre moments onto each CP monomer, by hand.
    e_superposed = 0.0
    for own, partner in ((props_cp, props_cpb), (props_cpb, props_cp)):
        superposed = own.copy()
        superposed[:, 2:] += partner[:, 2:]
        e_superposed += xdm.energy_from_properties(coords, psi4.core.Matrix.from_array(superposed))
    disp_by_hand = (wfn_dim.variable("DISPERSION CORRECTION ENERGY") - e_superposed) * kj

    # Many-body driver: CP XDM interaction energy, with the B3LYP part removed.
    dimer = psi4.geometry(_water_dimer_8a())
    psi4.energy("b3lyp-xdm", molecule=dimer, bsse_type="cp")
    ie_xdm_cp = psi4.variable("CP-CORRECTED INTERACTION ENERGY")
    psi4.energy("b3lyp", molecule=dimer, bsse_type="cp")
    disp_cp = (ie_xdm_cp - psi4.variable("CP-CORRECTED INTERACTION ENERGY")) * kj

    # The many-body CP subtraction uses the superposed monomer energies.
    assert psi4.compare_values(disp_by_hand, disp_cp, 4, "many-body CP XDM IE vs hand superposition [kJ/mol]")
    assert disp_cp < 0.0


_xdm_grid_cases = {
    # open shell
    "uks": ("0 2\nO 0 0 0\nH 0 0 0.97", "cc-pvdz"),
    # Cartesian d functions
    "cartesian": ("0 1\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467", "6-31g*"),
}


def _xdm_grid_wfn(case):
    geom, basis = _xdm_grid_cases[case]
    mol = psi4.geometry(geom + "\nsymmetry c1\nno_com\nno_reorient")
    psi4.set_options({
        "basis": basis,
        "reference": "uks" if case == "uks" else "rks",
        "dft_radial_points": 75,
        "dft_spherical_points": 302,
        "XDM_DISPERSION_PARAMETERS": [0.6, 1.4],
    })
    _, wfn = psi4.energy("b3lyp-xdm", molecule=mol, return_wfn=True)
    return wfn


def _xdm_again(wfn, **options):
    psi4.set_options(options)
    energy = wfn._disp_functor.compute_energy(wfn.molecule(), wfn)
    return energy, psi4.core.array_variable("XDM ATOMIC PROPERTIES").np.copy()


def _grid_origins(text):
    """Each XDM call's grid line: kind, plus ", the SCF's" when it integrated on the SCF's grid."""
    return re.findall(r"XDM grid: (psi4(?:, the SCF's)?),", text)


@pytest.mark.xdm
def test_xdm_reuses_scf_grid(tmp_path):
    """XDM reuses the SCF's XC grid when it matches the current basis and DFT grid options.

    XDM does not independently choose a grid. With unchanged DFT options,
    XDM_GRID_REUSE=False rebuilds an equivalent grid rather than selecting a
    different one; its energy and atomic properties must match to rounding.
    """
    out = tmp_path / "reuse.dat"
    psi4.set_output_file(str(out), False)
    try:
        wfn = _xdm_grid_wfn("uks")
        e_scf, p_scf = wfn.variable("XDM ENERGY"), psi4.core.array_variable("XDM ATOMIC PROPERTIES").np.copy()
        e_own, p_own = _xdm_again(wfn, XDM_GRID_REUSE=False)
        e_again, _ = _xdm_again(wfn, XDM_GRID_REUSE=True)
    finally:
        psi4.set_output_file("pytest_output.dat", True)
    assert _grid_origins(out.read_text()) == ["psi4, the SCF's", "psi4", "psi4, the SCF's"]
    assert abs(e_own - e_scf) < 1.0e-12 and abs(e_again - e_scf) < 1.0e-12
    np.testing.assert_allclose(p_own[:, 2:], p_scf[:, 2:], rtol=1.0e-12, atol=1.0e-14)
    np.testing.assert_array_equal(p_own[:, :2], p_scf[:, :2])


@pytest.mark.xdm
def test_xdm_rebuilds_grid_after_option_change(tmp_path):
    """XDM builds a grid from current DFT options when they differ from the SCF grid.

    Changing DFT_SPHERICAL_POINTS after SCF requests a different integration
    grid for the same density. The no-XC-grid fallback is covered by the
    HF-XDM reference-energy test.
    """
    out = tmp_path / "own.dat"
    psi4.set_output_file(str(out), False)
    try:
        wfn = _xdm_grid_wfn("cartesian")
        e_scf = wfn.variable("XDM ENERGY")
        # The saved SCF grid has 302 angular points; only XDM uses the new setting.
        e_434, _ = _xdm_again(wfn, DFT_SPHERICAL_POINTS=434)
    finally:
        psi4.set_output_file("pytest_output.dat", True)
    assert _grid_origins(out.read_text()) == ["psi4, the SCF's", "psi4"]
    assert abs(e_434 - e_scf) > 1.0e-10
