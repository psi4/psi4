"""Device memory must be returned however and whenever its owner is dropped."""
import os
import subprocess
import sys

import pytest

import psi4

from addons import using

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cuest,
              *using("cuest"), *using("cuda_cc8")]

_benzene = """
C  0.0000  1.3970 0.0
C  1.2098  0.6985 0.0
C  1.2098 -0.6985 0.0
C  0.0000 -1.3970 0.0
C -1.2098 -0.6985 0.0
C -1.2098  0.6985 0.0
H  0.0000  2.4810 0.0
H  2.1486  1.2405 0.0
H  2.1486 -1.2405 0.0
H  0.0000 -2.4810 0.0
H -2.1486 -1.2405 0.0
H -2.1486  1.2405 0.0
symmetry c1
"""


@pytest.fixture(autouse=True)
def clean():
    psi4.core.clean()
    psi4.core.clean_options()
    yield
    psi4.core.clean()
    psi4.core.clean_options()


def _device_mib():
    """Device memory of this process alone, because other processes may share the card."""
    out = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,used_memory", "--format=csv,noheader,nounits"],
                         capture_output=True, text=True).stdout
    used = [line.split(",")[1] for line in out.splitlines() if line.split(",")[0] == str(os.getpid())]
    if not used or not used[0].strip().isdigit():
        pytest.skip("nvidia-smi does not report this process (PID namespace or MIG)")
    return int(used[0])


def _growth_mib(step, repeats=60):
    """Device memory gained over `repeats` calls of `step`, after one warm-up call."""
    step()
    before = _device_mib()
    for _ in range(repeats):
        step()
    return _device_mib() - before


def _options():
    psi4.set_options({"basis": "def2-tzvp", "scf_type": "df", "use_cuest": True})


def test_mintshelper_dropped_after_options_reset():
    """run_qcschema resets the options, USE_CUEST among them, while its wavefunction is alive.
    Before the fix: 1.1 MiB kept per call."""
    basis = psi4.core.BasisSet.build(psi4.geometry(_benzene), "ORBITAL", "def2-tzvp")

    def step():
        _options()
        mints = psi4.core.MintsHelper(basis)
        psi4.core.clean_options()
        del mints

    assert _growth_mib(step) <= 4


def test_hf_dropped_without_finalize():
    """An exception between form_Shalf and finalize leaves the device copy of X to the destructor.
    Before the fix: 0.4 MiB kept per call."""
    mol = psi4.geometry(_benzene)
    _options()
    base = psi4.core.Wavefunction.build(mol, "def2-tzvp")

    def step():
        wfn = psi4.driver.scf_wavefunction_factory("hf", base, "RHF")
        wfn.form_Shalf()
        del wfn

    assert _growth_mib(step) <= 4


@pytest.mark.parametrize("reset", [True, False])
def test_clean_exit_with_live_wavefunction(reset, tmp_path):
    """Owners that outlive the cuEST handle, which psi4 destroys at exit, must not crash."""
    script = f"""
import psi4
psi4.core.be_quiet()
mol = psi4.geometry("O\\nH 1 0.96\\nH 1 0.96 2 104.5\\nsymmetry c1")
psi4.set_options({{"basis": "cc-pvdz", "scf_type": "df", "use_cuest": True, "save_jk": True}})
_, wfn = psi4.energy("b3lyp", molecule=mol, return_wfn=True)
mints = psi4.core.MintsHelper(wfn.basisset())
unfinished = psi4.driver.scf_wavefunction_factory("hf", psi4.core.Wavefunction.build(mol, "cc-pvdz"), "RHF")
unfinished.form_Shalf()
if {reset}:
    psi4.core.clean_options()
print("REACHED END")
"""
    ret = subprocess.run([sys.executable, "-c", script], cwd=tmp_path, capture_output=True, text=True)
    assert "REACHED END" in ret.stdout, ret.stderr
    assert ret.returncode == 0, ret.stderr
    assert "failed" not in ret.stderr.lower() and "error" not in ret.stderr.lower(), ret.stderr
