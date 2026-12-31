"""Regression tests for MemDFJK / DFHelper wcombine and half-metric wK builds."""

import numpy as np
import pytest
import psi4
from utils import *

pytestmark = [pytest.mark.psi, pytest.mark.api]


def _make_water(symmetry="c1"):
    return psi4.geometry(f"O\nH 1 1.00\nH 1 1.00 2 103.1\nsymmetry {symmetry}")


def _build_df_jk(basis, aux, *, jk_type="MEM_DF", wcombine=False, omega=0.3, alpha=0.15, beta=0.85, memory=None, hold_met=None):
    jk = psi4.core.JK.build(basis, aux=aux, jk_type=jk_type)
    jk.set_do_wK(True)
    jk.set_omega(omega)
    if jk_type == "MEM_DF":
        jk.set_wcombine(wcombine)
        jk.set_omega_alpha(alpha)
        jk.set_omega_beta(beta)
        if hold_met is not None:
            jk.dfh().hold_met(hold_met)
    if memory is not None:
        jk.set_memory(memory)
    jk.initialize()
    return jk


def _eval_jk(basis, aux, c_left, c_right=None, **kwargs):
    jk = _build_df_jk(basis, aux, **kwargs)
    jk.C_left_add(c_left)
    if c_right is not None:
        jk.C_right_add(c_right)
    jk.compute()
    j_mat = jk.J()[0].np.copy()
    wk_mat = jk.wK()[0].np.copy()
    wcomb = kwargs.get("wcombine", False) and kwargs.get("jk_type", "MEM_DF") == "MEM_DF"
    kw_mat = wk_mat if wcomb else (kwargs.get("alpha", 0.15) * jk.K()[0].np + kwargs.get("beta", 0.85) * wk_mat)
    jk.finalize()
    return j_mat, kw_mat, wk_mat


@pytest.mark.parametrize("memory_doubles,hold_met", [(40_000, False), (2_160, False), (2_160, True)])
def test_wcombine_helium_blocking_and_hold_met(memory_doubles, hold_met):
    """Multi-block J/wK and hold_met(True) metric caching match between wcombine modes."""
    mol = psi4.geometry("0 1\n" + "\n".join(f"He 0 0 {5 * i}" for i in range(12)) + "\nsymmetry c1\nunits angstrom")
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "sto-3g")
    lam, vec = np.linalg.eigh(psi4.core.MintsHelper(basis).ao_overlap().np)
    c_occ = psi4.core.Matrix.from_array((vec / np.sqrt(lam)) @ vec.T)

    j0, kw0, _ = _eval_jk(basis, basis, c_occ, wcombine=False, memory=memory_doubles, hold_met=hold_met)
    j1, kw1, _ = _eval_jk(basis, basis, c_occ, wcombine=True, memory=memory_doubles, hold_met=hold_met)
    assert compare_arrays(j0, j1, 13, f"He J (mem={memory_doubles}, hold={hold_met})")
    assert compare_arrays(kw0, kw1, 13, f"He K_w (mem={memory_doubles}, hold={hold_met})")


@pytest.mark.parametrize("memory_doubles", [4_000_000, 400_000])
@pytest.mark.parametrize("symmetric_lr", [True, False])
def test_wcombine_water_blocking_and_nonsymmetric(memory_doubles, symmetric_lr):
    """Blocked and unblocked builds match for symmetric and non-symmetric C_left/C_right."""
    mol = _make_water("c1")
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    aux = psi4.core.BasisSet.build(mol, "ORBITAL", "cc-pvdz-jkfit")
    rng = np.random.default_rng(2279)
    repeats = 40
    c_left = psi4.core.Matrix.from_array(np.tile(rng.normal(size=(basis.nbf(), 5)) / 5.0, repeats) / np.sqrt(repeats))
    c_right = None if symmetric_lr else psi4.core.Matrix.from_array(
        np.tile(rng.normal(size=(basis.nbf(), 5)) / 5.0, repeats) / np.sqrt(repeats)
    )

    j0, kw0, _ = _eval_jk(basis, aux, c_left, c_right, wcombine=False, memory=memory_doubles)
    j1, kw1, _ = _eval_jk(basis, aux, c_left, c_right, wcombine=True, memory=memory_doubles)
    assert compare_arrays(j0, j1, 13, f"H2O J (mem={memory_doubles}, sym={symmetric_lr})")
    assert compare_arrays(kw0, kw1, 13, f"H2O K_w (mem={memory_doubles}, sym={symmetric_lr})")


@pytest.fixture(scope="module")
def _ill_conditioned_ref():
    mol = psi4.geometry("0 1\nH 0 0 0\nH 0 0 0.74\n@H 0 0 0.37\n@H 0 0.37 0.37\nsymmetry c1\nunits angstrom")
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "d-aug-cc-pvdz")
    aux = psi4.core.BasisSet.build(mol, "DF_BASIS_SCF", "aug-cc-pvdz-jkfit")
    zero = psi4.core.BasisSet.zero_ao_basis_set()
    mints = psi4.core.MintsHelper(basis)

    evS, vecS = np.linalg.eigh(mints.ao_overlap().np)
    keepS = evS > 1e-7
    X_S = vecS[:, keepS] / np.sqrt(evS[keepS])
    _, U = np.linalg.eigh(X_S.T @ (mints.ao_kinetic().np + mints.ao_potential().np) @ X_S)
    C = X_S @ U[:, :1]

    evV, vecV = np.linalg.eigh(mints.ao_eri(aux, zero, aux, zero).np.squeeze())
    keepV = evV > 1e-10 * evV[-1]
    assert evV[-1] / evV[keepV][0] > 1e8 and evS[keepS][0] < 1e-6

    naux, nbf = aux.nbf(), basis.nbf()
    omega, alpha, beta = 0.3, 0.15, 0.85
    I = mints.ao_eri(aux, zero, basis, basis).np.reshape(naux, nbf, nbf)
    W = mints.ao_erf_eri(omega, psi4.core.IntegralFactory(aux, zero, basis, basis)).np.reshape(naux, nbf, nbf)

    q_ref = vecV[:, keepV] @ ((vecV[:, keepV].T @ (I.reshape(naux, -1) @ (C @ C.T).ravel())) / evV[keepV])
    J_ref = (I.reshape(naux, -1).T @ q_ref).reshape(nbf, nbf)
    I_eig = np.einsum("qk,qmi->kmi", vecV[:, keepV], np.einsum("qmn,ni->qmi", I, C))
    W_eig = np.einsum("qk,qmi->kmi", vecV[:, keepV], np.einsum("qmn,ni->qmi", W, C))
    K_ref = np.einsum("k,kmi,kni->mn", 1.0 / evV[keepV], I_eig, I_eig)
    wK_ref = np.einsum("k,kmi,kni->mn", 1.0 / evV[keepV], I_eig, W_eig)
    wK_ref = 0.5 * (wK_ref + wK_ref.T)
    return basis, aux, psi4.core.Matrix.from_array(C), X_S, J_ref, K_ref, wK_ref, omega, alpha, beta


@pytest.mark.parametrize("jk_type,subtype,wcombine", [
    ("MEM_DF", "AUTO", False),
    ("MEM_DF", "AUTO", True),
    ("DISK_DF", "INCORE", False),
    ("DISK_DF", "OUT_OF_CORE", False),
])
def test_dfjk_ill_conditioned_metric_and_overlap(_ill_conditioned_ref, jk_type, subtype, wcombine):
    """Ill-conditioned fitting metric + diffuse overlap (#2279) stays accurate for MemDFJK and DiskDFJK."""
    basis, aux, C_mat, X_S, J_ref, K_ref, wK_ref, omega, alpha, beta = _ill_conditioned_ref
    psi4.core.clean_options()
    psi4.set_options({"SCF_SUBTYPE": subtype})
    j_got, _, wk_got = _eval_jk(basis, aux, C_mat, jk_type=jk_type, wcombine=wcombine, omega=omega, alpha=alpha, beta=beta)
    assert np.abs(j_got - J_ref).max() < 1e-10
    assert np.abs(np.linalg.eigvalsh(X_S.T @ (2.0 * (j_got - J_ref)) @ X_S)).max() < 1e-5
    expected_wK = (alpha * K_ref + beta * wK_ref) if (jk_type == "MEM_DF" and wcombine) else wK_ref
    assert np.abs(wk_got - expected_wK).max() < 1e-10


@pytest.mark.parametrize("subtype", ["INCORE", "OUT_OF_CORE"])
def test_diskdf_wk_save_load_and_omega_rebuild(subtype):
    """DiskDFJK SAVE/LOAD reuses half-metric wK on matching omega and rebuilds on changed omega."""
    mol = _make_water("c1")
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    aux = psi4.core.BasisSet.build(mol, "DF_BASIS_SCF", "cc-pvdz-jkfit")
    c_mat = psi4.core.Matrix.from_array(np.random.default_rng(7).normal(size=(basis.nbf(), 5)) / 5.0)

    def _run(st, io_mode, om):
        psi4.core.clean_options()
        psi4.set_options({"SCF_SUBTYPE": st, "DF_INTS_IO": io_mode})
        return _eval_jk(basis, aux, c_mat, jk_type="DISK_DF", omega=om)

    j0, _, wk0 = _run(subtype, "SAVE", 0.3)
    j1, _, wk1 = _run(subtype, "LOAD", 0.3)
    assert compare_arrays(j0, j1, 13, f"DiskDFJK LOAD J ({subtype})")
    assert compare_arrays(wk0, wk1, 13, f"DiskDFJK LOAD wK ({subtype})")
    j2, _, wk2 = _run(subtype, "LOAD", 0.5)
    jref, _, wkref = _run("INCORE", "NONE", 0.5)
    assert compare_arrays(j2, jref, 12, f"DiskDFJK rebuild J ({subtype})")
    assert compare_arrays(wk2, wkref, 12, f"DiskDFJK rebuild wK ({subtype})")


def test_wcombine_blocking_overflow_raises():
    """Single Q-shell exceeding memory raises PSIEXCEPTION instead of infinite-looping."""
    mol = _make_water("c1")
    basis = psi4.core.BasisSet.build(mol, "ORBITAL", "cc-pvdz")
    aux = psi4.core.BasisSet.build(mol, "ORBITAL", "cc-pvdz-jkfit")
    jk = psi4.core.JK.build(basis, aux=aux, jk_type="MEM_DF")
    jk.set_do_wK(True)
    jk.set_wcombine(True)
    jk.set_omega(0.3)
    jk.set_memory(jk.memory_estimate() + 1000)
    jk.initialize()
    jk.C_left_add(psi4.core.Matrix(basis.nbf(), 50000))
    with pytest.raises(RuntimeError, match="not enough memory for JK blocking"):
        jk.compute()
    jk.finalize()


@pytest.mark.parametrize("functional,symmetry", [("wb97x", "c2v"), ("wb97", "c2v"), ("hse06", "c1"), ("b3lyp", "c2v")])
def test_wcombine_rks_energies(functional, symmetry):
    """RKS SCF energies match between wcombine=False and wcombine=True across functional classes."""
    mol = _make_water(symmetry)
    energies = {}
    for wcombine in (False, True):
        psi4.core.clean_options()
        psi4.set_options({
            "basis": "cc-pvdz", "scf_type": "mem_df", "reference": "rks",
            "wcombine": wcombine, "e_convergence": 1e-10, "d_convergence": 1e-10, "save_jk": True,
        })
        energies[wcombine], wfn = psi4.energy(functional, molecule=mol, return_wfn=True)
        assert wfn.jk().get_wcombine() is (wcombine if wfn.functional().is_x_lrc() else False)
    assert compare_values(energies[False], energies[True], 10, f"RKS {functional} ({symmetry})")


def test_wcombine_uks_energy_and_response():
    """UKS SCF energy and UHF::twoel_Hx (combine=True/False) match between wcombine modes."""
    mol = psi4.geometry("0 2\nO 0 0 0\nH 0 0 0.97\nsymmetry c1")
    energies, wfn_ref = {}, None
    for wcombine in (False, True):
        psi4.core.clean_options()
        psi4.set_options({
            "basis": "cc-pvdz", "scf_type": "mem_df", "reference": "uks",
            "wcombine": wcombine, "e_convergence": 1e-10, "d_convergence": 1e-10, "save_jk": True,
        })
        energies[wcombine], wfn = psi4.energy("wb97x", molecule=mol, return_wfn=True)
        assert wfn.jk().get_wcombine() is wcombine
        if not wcombine:
            wfn_ref = wfn
    assert compare_values(energies[False], energies[True], 10, "UKS wB97X energy")

    rng = np.random.default_rng(2279)
    rot_a = psi4.core.Matrix.from_array(rng.normal(size=(wfn_ref.nalpha(), wfn_ref.nmo() - wfn_ref.nalpha())))
    rot_b = psi4.core.Matrix.from_array(rng.normal(size=(wfn_ref.nbeta(), wfn_ref.nmo() - wfn_ref.nbeta())))
    ref = {c: [m.np.copy() for m in wfn_ref.twoel_Hx([rot_a, rot_b], c, "MO" if c else "SO")] for c in (True, False)}

    ojk = wfn_ref.jk()
    wfn_ref.set_jk(_build_df_jk(
        wfn_ref.basisset(), wfn_ref.get_basisset("DF_BASIS_SCF"), wcombine=True,
        omega=ojk.get_omega(), alpha=ojk.get_omega_alpha(), beta=ojk.get_omega_beta(), memory=10_000_000,
    ))
    for c in (True, False):
        got = [m.np.copy() for m in wfn_ref.twoel_Hx([rot_a, rot_b], c, "MO" if c else "SO")]
        assert len(got) == len(ref[c])
        for i, (r, g) in enumerate(zip(ref[c], got)):
            assert compare_arrays(r, g, 10, f"UKS twoel_Hx combine={c} [{i}]")


@pytest.mark.parametrize("combine,singlet", [(True, True), (True, False), (False, True), (False, False)])
def test_wcombine_rks_twoel_hx(combine, singlet):
    """RHF::twoel_Hx_full matches between wcombine modes for singlet/triplet and combine=True/False."""
    psi4.core.clean_options()
    psi4.set_options({
        "basis": "cc-pvdz", "scf_type": "mem_df", "reference": "rks",
        "wcombine": False, "e_convergence": 1e-10, "d_convergence": 1e-10, "save_jk": True,
    })
    _, wfn = psi4.energy("wb97x", molecule=_make_water("c2v"), return_wfn=True)
    occpi, virpi = wfn.nalphapi(), wfn.nmopi() - wfn.nalphapi()
    rot = psi4.core.Matrix("rot", occpi, virpi, 0)
    rng = np.random.default_rng(2279)
    for h in range(wfn.nirrep()):
        if occpi[h] and virpi[h]:
            rot.nph[h][:] = rng.normal(size=(occpi[h], virpi[h]))

    ref = [[b.copy() for b in m.nph] for m in wfn.twoel_Hx_full([rot], combine, "SO", singlet)]
    ojk = wfn.jk()
    wfn.set_jk(_build_df_jk(
        wfn.basisset(), wfn.get_basisset("DF_BASIS_SCF"), wcombine=True,
        omega=ojk.get_omega(), alpha=ojk.get_omega_alpha(), beta=ojk.get_omega_beta(), memory=10_000_000,
    ))
    got = [[b.copy() for b in m.nph] for m in wfn.twoel_Hx_full([rot], combine, "SO", singlet)]
    assert len(got) == len(ref)
    for idx, (r_mat, g_mat) in enumerate(zip(ref, got)):
        for h, (rb, gb) in enumerate(zip(r_mat, g_mat)):
            assert compare_arrays(rb, gb, 10, f"RKS twoel_Hx_full c={combine} s={singlet} [{idx}][{h}]")


def test_wcombine_tdscf_and_sapt_dft():
    """TD-DFT excitations and SAPT(DFT) with LRC functionals match between wcombine modes."""
    from psi4.driver.procrouting.response.scf_response import tdscf_excitations

    td_res = {}
    for wcombine in (False, True):
        psi4.core.clean_options()
        psi4.set_options({
            "basis": "cc-pvdz", "scf_type": "mem_df", "reference": "rks",
            "wcombine": wcombine, "save_jk": True, "e_convergence": 1e-10, "d_convergence": 1e-10,
        })
        _, wfn = psi4.energy("wb97x", molecule=_make_water("c1"), return_wfn=True)
        td_res[wcombine] = [r["EXCITATION ENERGY"] for r in tdscf_excitations(wfn, states=2, r_convergence=1e-4)]
    for i in range(2):
        assert compare_values(td_res[False][i], td_res[True][i], 6, f"TD-wB97X state {i}")

    dimer = psi4.geometry("0 1\nHe 0 0 0\n--\n0 1\nHe 0 0 3.0\nunits angstrom\nsymmetry c1")
    sapt_keys = ("SAPT ELST ENERGY", "SAPT EXCH ENERGY", "SAPT IND ENERGY", "SAPT TOTAL ENERGY")
    sapt_res = {}
    for wcombine in (False, True):
        psi4.core.clean_options()
        psi4.set_options({
            "basis": "aug-cc-pvdz", "scf_type": "mem_df", "sapt_dft_functional": "wb97x",
            "sapt_dft_grac_shift_a": 0.0, "sapt_dft_grac_shift_b": 0.0,
            "wcombine": wcombine, "e_convergence": 1e-10, "d_convergence": 1e-10,
        })
        psi4.energy("sapt(dft)", molecule=dimer)
        sapt_res[wcombine] = {k: psi4.variable(k) for k in sapt_keys}
    for k in sapt_keys:
        assert compare_values(sapt_res[False][k], sapt_res[True][k], 8, f"SAPT(DFT) wB97X {k}")
