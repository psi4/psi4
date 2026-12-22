import pytest
import psi4
import numpy as np
import re
from ast import literal_eval
import os
from shutil import copytree

pytestmark = [pytest.mark.psi, pytest.mark.api]

# checks for
# - correct HF density
# - principal execution 
# - comparison against reference file

@pytest.fixture
def datadir(tmpdir, request):
    """
    from: https://stackoverflow.com/a/29631801
    Fixture responsible for searching a folder with the same name of test
    module and, if available, moving all contents to a temporary directory so
    tests can use them freely.
    """
    filename = request.module.__file__
    test_dir, _ = os.path.splitext(filename)

    if os.path.isdir(test_dir):
        copytree(test_dir, str(tmpdir), dirs_exist_ok=True)

    return tmpdir


def calcD(wfn):
    Ca_occ = wfn.Ca_subset("AO", "OCC").np
    Cb_occ = wfn.Cb_subset("AO", "OCC").np
    Da = np.dot(Ca_occ, Ca_occ.T)
    Db = np.dot(Cb_occ, Cb_occ.T)
    return Da + Db

@pytest.mark.parametrize('inp2', [
    pytest.param({'name': 'hf', 'options': {'scf_type': 'df'} }, id='df-uhf'),
    pytest.param({'name': 'pbe', 'options': {'scf_type': 'df'} }, id='df-uhf-dft'), 
    pytest.param({'name': 'mp2', 'options': {'scf_type': 'df','qc_module': 'occ'} }, id='df-uhf-mp2'),
    pytest.param({'name': 'ccsd', 'options': {'scf_type': 'pk','cc_type':'conv'} }, id='conv-uhf-ccsd') 
    ])
def test_uhf_fchk(inp2, datadir):
    """  FCHK UHF """
    mol = psi4.geometry("""
  no_reorient
  0 2
  O
  O 1 1.46
  H 2 0.97 1 104.6
  """)
    psi4.set_options({
        "BASIS": "pcseg-0",
        'reference': 'uhf',
        'e_convergence': 1e-12,
        'd_convergence': 1e-12,
        'r_convergence': 1e-10,
        'pcg_convergence': 1e-10,
    })
    if psi4.core.get_option("scf", "orbital_optimizer_package") == "INTERNAL":  # KP-TOL
        dens_tol = 9
        fchk_tol = 1.e-8
    else:
        dens_tol = 3.e-8
        fchk_tol = 2.e-7
    FCHK_file = f"uhf-{inp2['name']}.fchk"
    reference_file = datadir.join(f"uhf-{inp2['name']}.ref")
    psi4.set_options(inp2['options'])
    e, wfn = psi4.gradient(inp2['name'], return_wfn=True, molecule=mol)
    ret = psi4.driver.fchk(wfn, FCHK_file, debug=True)
    assert psi4.compare_arrays(ret["Total SCF Density"], calcD(wfn), dens_tol, "FCHK UHF Density")
    assert psi4.compare_fchkfiles(reference_file, FCHK_file, fchk_tol, f" File comparison: {FCHK_file}")

@pytest.mark.parametrize('inp', [
    pytest.param({'name': 'hf', 'options': {'scf_type': 'df'} }, id='df-rhf)'),
    pytest.param({'name': 'pbe', 'options': {'scf_type': 'df'} }, id='df-rhf-dft)'),
    pytest.param({'name': 'mp2', 'options': {'scf_type': 'df','mp2_type':'df'} }, id='df-rhf-mp2'),
    pytest.param({'name': 'omp2', 'options': {'scf_type': 'df','mp2_type':'df'} }, id='df-rhf-omp2'),
    pytest.param({'name': 'cc2', 'options': {'scf_type': 'pk','cc_type':'conv'}}, id='conv-rhf-cc2'),
    pytest.param({'name': 'ccsd', 'options': {'scf_type': 'pk','cc_type':'conv'}}, id='conv-rhf-ccsd'),
    pytest.param({'name': 'dct', 'options': {'scf_type': 'pk','dct_type':'conv'}}, id='conv-rhf-dct'),
    pytest.param({'name': 'mp2', 'options': {'scf_type': 'pk','mp2_type':'conv','qc_module':'occ'}}, marks=pytest.mark.xfail(reason="OCC not allowed in FCHK"), id='conv-rhf-mp2(occ)'),
    ])
def test_rhf_fchk(inp, datadir):
    """  FCHK RHF """
    mol = psi4.geometry("""
  no_reorient
  0 1
  O
  H 1 1.01
  H 1 1.0 2 104.5
  """)
    psi4.set_options({
        "BASIS": "pcseg-0",
        'e_convergence': 1e-12,
        'd_convergence': 1e-12,
        'r_convergence': 1e-10,
        'pcg_convergence': 1e-10,
    })
    if psi4.core.get_option("scf", "orbital_optimizer_package") == "INTERNAL":  # KP-TOL
        dens_tol = 9
        fchk_tol = 1.e-8
    else:
        dens_tol = 3.e-8
        fchk_tol = 2.e-7
    FCHK_file = f"rhf-{inp['name']}.fchk"
    reference_file = datadir.join(f"rhf-{inp['name']}.ref")
    psi4.set_options(inp['options'])
    e, wfn = psi4.gradient(inp['name'], return_wfn=True, molecule=mol)
    ret = psi4.driver.fchk(wfn, FCHK_file, debug=True)
    if inp['name'] in ['mp2', 'dct', 'omp2']:
        refwfn = wfn.reference_wavefunction()
        expected = calcD(refwfn)
    else:
        expected = calcD(wfn)
    assert psi4.compare_arrays(ret["Total SCF Density"], expected, dens_tol, "FCHK RHF Density")
    assert psi4.compare_fchkfiles(reference_file, FCHK_file, fchk_tol, f" File comparison: {FCHK_file}")



def _read_fchk(filename):
    """Minimal FCHK reader: scalars and arrays by label."""
    data = {}
    with open(filename) as fp:
        lines = fp.read().splitlines()[2:]
    i = 0
    while i < len(lines):
        label, kind, rest = lines[i][:43].strip(), lines[i][43], lines[i][44:].split()
        i += 1
        conv = int if kind == "I" else float
        if rest[0] != "N=":
            data[label] = conv(rest[0])
            continue
        n, vals = int(rest[1]), []
        while len(vals) < n:
            vals += [conv(x) for x in lines[i].split()]
            i += 1
        data[label] = np.array(vals)
    return data


def _fchk_cartesians(l):
    """FCHK order of the Cartesian (lx, ly, lz) in a shell, as in Gaussian: special orders for
    d and f; for l >= 4, lx and then ly ascending (z^l first)."""
    special = {
        0: [(0, 0, 0)],
        1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
        3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 2, 0), (2, 1, 0), (2, 0, 1), (1, 0, 2), (0, 1, 2), (0, 2, 1), (1, 1, 1)],
    }
    if l in special:
        return special[l]
    return [(lx, ly, l - lx - ly) for lx in range(l + 1) for ly in range(l + 1 - lx)]


@pytest.mark.parametrize("puream", [
    pytest.param(False, id="cartesian"),
    pytest.param(True, id="spherical"),
])
def test_fchk_high_am(puream, tmpdir):
    """FCHK with h and i shells: the orbitals in the file must be orthonormal in the FCHK
    basis, i.e., Psi4's overlap brought to FCHK order with each function normalized."""
    mol = psi4.geometry("""
  0 1
  N  0.00  0.05  0.12
  H  0.95  0.10 -0.20
  H -0.40  0.85 -0.31
  H -0.35 -0.90 -0.22
  symmetry c1
  no_reorient
  no_com
  """)
    # N: cc-pVDZ plus one f, g, h, and i primitive each, so that every special and
    # general ordering case is exercised
    psi4.basis_helper("""
  assign cc-pvdz
  assign N n_high_am
  [ n_high_am ]
  ****
  N     0
  S   8   1.00
     9046.0000000              0.0007000
     1357.0000000              0.0053890
      309.3000000              0.0274060
       87.7300000              0.1032070
       28.5600000              0.2787230
       10.2100000              0.4485400
        3.8380000              0.2782380
        0.7466000              0.0154400
  S   8   1.00
     9046.0000000             -0.0001530
     1357.0000000             -0.0012080
      309.3000000             -0.0059920
       87.7300000             -0.0245440
       28.5600000             -0.0674590
       10.2100000             -0.1580780
        3.8380000             -0.1218310
        0.7466000              0.5490030
  S   1   1.00
        0.2248000              1.0000000
  P   3   1.00
       13.5500000              0.0399190
        2.9170000              0.2171690
        0.7973000              0.5103190
  P   1   1.00
        0.2185000              1.0000000
  D   1   1.00
        0.8170000              1.0000000
  F   1   1.00
        1.0000000              1.0000000
  G   1   1.00
        1.2000000              1.0000000
  H   1   1.00
        1.4000000              1.0000000
  I   1   1.00
        1.6000000              1.0000000
  ****
  """, name="high_am")
    psi4.set_options({"puream": puream, "scf_type": "pk", "d_convergence": 1e-10})
    e, wfn = psi4.energy("hf", return_wfn=True, molecule=mol)
    basis = wfn.basisset()
    assert basis.max_am() == 6

    filename = str(tmpdir.join("high-am.fchk"))
    psi4.driver.fchk(wfn, filename)
    fchk = _read_fchk(filename)
    nbf = basis.nbf()
    shell_types = [basis.shell(s).am * (-1 if puream and basis.shell(s).am > 1 else 1) for s in range(basis.nshell())]
    assert list(fchk["Shell types"]) == shell_types

    # Psi4 AO index of each FCHK basis function
    perm = []
    for s in range(basis.nshell()):
        shell = basis.shell(s)
        l, offset = shell.am, shell.function_index
        if puream and l > 0:
            # Psi4 with the default psi4_SHGAUSS_ORDERING=gaussian has 0, +1, -1, ..., already the
            # FCHK order for l >= 2; FCHK p is x, y, z = +1, -1, 0
            perm += [offset + i for i in ([1, 2, 0] if l == 1 else range(2 * l + 1))]
        else:
            psi4_order = [(lx, ly, l - lx - ly) for lx in range(l, -1, -1) for ly in range(l - lx, -1, -1)]
            perm += [offset + psi4_order.index(c) for c in _fchk_cartesians(l)]
    assert sorted(perm) == list(range(nbf))

    S = np.asarray(psi4.core.MintsHelper(basis).ao_overlap())[np.ix_(perm, perm)]
    norm = 1.0 / np.sqrt(np.diag(S))
    S = S * np.outer(norm, norm)
    C = fchk["Alpha MO coefficients"].reshape(-1, nbf).T
    D = np.zeros((nbf, nbf))
    D[np.tril_indices(nbf)] = fchk["Total SCF Density"]
    D = D + np.tril(D, -1).T

    assert psi4.compare_values(np.eye(C.shape[1]), C.T @ S @ C, 6, "FCHK orbitals orthonormal")
    assert psi4.compare_values(10, np.trace(D @ S), 6, "FCHK density electron count")
