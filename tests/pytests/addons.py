import functools
import os
import re
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from typing import List

import pytest

from qcelemental.util import parse_version, which, which_import
from qcengine.testing import _programs as _programs_qcng

import psi4

__all__ = [
    "hardware_nvidia_gpu",
    "xfail_on_pubchem_unavailable",
    "nvidia_compute_capability",
    "using",
    "uusing",
    "ctest_labeler",
    "ctest_runner",
    "orbital_optimizer_combinations",
    "first_order_optimizer_combinations",
    "second_order_optimizer_combinations",
    "internal_and_ooootr_combinations",
    "orbital_optimizer_setenv",
    "integral_package_combinations",
    "integral_package_setenv",
]


def is_psi4_new_enough(version_feature_introduced):
    if not which_import('psi4', return_bool=True):
        return False
    import psi4
    return parse_version(psi4.__version__) >= parse_version(version_feature_introduced)


def is_qcfractal_new_enough(version_feature_introduced):
    if not which_import('qcfractal', return_bool=True):
        return False
    import qcfractal
    return parse_version(qcfractal.__version__) >= parse_version(version_feature_introduced)


def is_nvidia_gpu_present():
    try:
        import GPUtil
    except ModuleNotFoundError:
        try:
            import gpu_dfcc
        except ModuleNotFoundError:
            # who knows?
            return False
        else:
            try:
                return gpu_dfcc.cudaGetDeviceCount() > 0
            except AttributeError:
                return False
    else:
        try:
            ngpu = len(GPUtil.getGPUs())
        except FileNotFoundError:
            # no `nvidia-smi`
            return False
        else:
            return ngpu > 0


def _cuda_visible_devices():
    """Return the device selectors CUDA_VISIBLE_DEVICES admits, or None when it is unset.

    Mirrors the CUDA runtime: entries are indices or GPU-/MIG- UUIDs, and parsing stops at the
    first invalid entry, so "", "-1", "NoDevFiles", and "-1,0" all admit no device (empty list).
    """
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES")
    if cvd is None:
        return None

    devices = []
    for entry in cvd.split(","):
        entry = entry.strip()
        if entry.isdigit() or entry.startswith(("GPU-", "MIG-")):
            devices.append(entry)
        else:
            break
    return devices


def _query_compute_cap(*selector):
    try:
        completed = subprocess.run(
            ["nvidia-smi", *selector, "--query-gpu=compute_cap", "--format=csv,noheader"],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        return None
    return completed


@functools.lru_cache(maxsize=1)
def nvidia_compute_capability():
    """Return the min/max compute capabilities of NVIDIA GPUs visible to CUDA, or None."""
    visible = _cuda_visible_devices()
    if visible == []:
        # GPUs hidden on purpose (CUDA_VISIBLE_DEVICES="" or "-1", or a scheduler's "NoDevFiles")
        return None

    completed = None
    if visible is not None:
        completed = _query_compute_cap("-i", ",".join(visible))
    if completed is None:
        # no CUDA_VISIBLE_DEVICES, or nvidia-smi can't resolve its selectors (e.g., MIG UUIDs):
        # describe all host GPUs so that GPU tests still run (and fail loud) rather than skip
        completed = _query_compute_cap()
    if completed is None:
        return None

    capabilities = []
    for line in completed.stdout.splitlines():
        try:
            major, minor = line.strip().split(".", maxsplit=1)
            capabilities.append((int(major), int(minor)))
        except ValueError:
            pass

    if not capabilities:
        return None

    return min(capabilities), max(capabilities)


# Figure out what is imported
# * only using psi4.addons for C-linked b/c _programs more responsive to env
# * `which` not taking PSIPATH into account
_programs = {
    # non-QC
    "memory_profiler": which_import('memory_profiler', return_bool=True),
    "networkx": which_import("networkx", return_bool=True),
    "h5py": which_import('h5py', return_bool=True),

    # QC
    "adcc": which_import("adcc", return_bool=True),
    "ambit": psi4.addons("ambit"),
    "cct3": which_import("cct3", return_bool=True),
    "chemps2": psi4.addons("chemps2"),
    "cppe": which_import("cppe", return_bool=True),  # package psi4::pycppe or conda-forge::cppe, import cppe
    "ddx": which_import("pyddx", return_bool=True),
    "dkh": psi4.addons("dkh"),
    "ecpint": psi4.addons("ecpint"),
    "libefp": which_import("pylibefp", return_bool=True),
    "fockci": which_import("psi4fockci", return_bool=True),  # package fockci, import psi4fockci
    "forte": which_import("forte", return_bool=True),
    "gdma": which_import("gdma", return_bool=True),  # package pygdma, import gdma
    "gpu_dfcc": which_import("gpu_dfcc", return_bool=True),
    "ipi": which_import("ipi", return_bool=True),
    "mrcc": which("dmrcc", return_bool=True),
    "openfermionpsi4": which_import("openfermionpsi4", return_bool=True),
    "pcmsolver": psi4.addons("pcmsolver"),
    "psixas": which_import("psixas", return_bool=True),
    "resp": which_import("resp", return_bool=True),
    "simint": psi4.addons("simint"),
    "snsmp2": which_import("snsmp2", return_bool=True),
    "v2rdm_casscf": which_import("v2rdm_casscf", return_bool=True),
    "qcdb": False,  # capabilities of in-psi and out-of-psi qcdb not aligned
    "qcfractal": which_import("qcfractal", return_bool=True),
    "qcfractal_next": is_qcfractal_new_enough("0.49"),
    "qcportal": which_import("qcportal", return_bool=True),
    "qcmanybody": which_import("qcmanybody", return_bool=True),
    "bse": which_import("basis_set_exchange", return_bool=True),
    "einsums": psi4.addons("einsums"),
    "pyeinsums": which_import("einsums", return_bool=True),
    "gauxc": psi4.addons("gauxc"),
    "gauxc_cpu": psi4.addons("gauxc"),
    "gauxc_gpu": psi4.addons("gauxc_gpu"),
    "ooo": psi4.addons("ooo"),
    "pandas": which_import("pandas", return_bool=True),
    "otr": psi4.addons("otr"),
    "cint": psi4.addons("cint"),
    # nvidia_compute_capability() is cached, so nvidia-smi runs once per session
    # cuda_cc8 needs *every* visible GPU >=8.0 since psi4 will run on CUDA's default device,
    #   and nvidia-smi's order needn't match CUDA's.
    "cuda_cc8": (cc := nvidia_compute_capability()) is not None and cc[0] >= (8, 0),
    "cuda": nvidia_compute_capability() is not None,
    "cuest": psi4.addons("cuest"),
    "pycuest": which_import("cuest", return_bool=True),
    "cuda_cc8": (cc := nvidia_compute_capability()) is not None and cc[1] >= (8, 0),
}


def has_program(name):
    # Note for d3/gcp that EmpiricalDispersion is choosing between engines and which can't be globally controlled, so there's no use or truth in separate selectors
    if name == "dftd3":
        return _programs_qcng["s-dftd3"]  # or _programs_qcng["dftd3"]
    elif name == "gcp":
        return _programs_qcng["mctc-gcp"]  # or _programs_qcng["gcp"]
    elif name == "classic-dftd3":
        return _programs_qcng["dftd3"]
    elif name in _programs:
        return _programs[name]
    elif name in _programs_qcng:
        return _programs_qcng[name]
    else:
        raise KeyError(f"Program {name} not registered with Psi4 testing.")


_using_cache = {}


def _using(program: str) -> None:

    if program not in _using_cache:
        if program == "cuda_cc8":
            import_message = ("Not detecting Nvidia GPU (8.0) on every visible device. Switch hardware, "
                              "or on a mixed node set CUDA_VISIBLE_DEVICES to the >=8.0 GPU, to enable tests.")
        elif program == "cuda":
            import_message = "Not detecting Nvidia GPU. Switch hardware to enable tests."
        else:
            import_message = f"Not detecting module {program}. Install package if necessary to enable tests."
        skip = pytest.mark.skipif(has_program(program) is False, reason=import_message)
        general = pytest.mark.addon
        particular = getattr(pytest.mark, program)

        if program in ["cuda", "cuda_cc8"]:
            # hardware, not an addon: keep out of `-m addon` selections
            all_marks = (skip, particular)
        elif program == "qcmanybody":
            all_marks = (skip, general, particular, getattr(pytest.mark, "nbody"))
        elif program in ["gauxc_cpu", "gauxc_gpu"]:
            all_marks = (skip, general, particular, getattr(pytest.mark, "gauxc"))
        else:
            all_marks = (skip, general, particular)
        _using_cache[program] = [_compose_decos(all_marks), all_marks]


def _compose_decos(decos):
    # thanks, https://stackoverflow.com/a/45517876
    def composition(func):
        for deco in reversed(decos):
            func = deco(func)
        return func
    return composition


def uusing(program: str):
    """Apply 3 marks: skipif program not detected, label "addon", and label program.
    This is the decorator form for whole test functions: `@mark\n@mark`.

    """
    _using(program)
    return _using_cache[program][0]


def using(program: str) -> List:
    """Apply 3 marks: skipif program not detected, label "addon", and label program.
    This is the inline form for parameterizations: `marks=[]`.
    In combo, do `marks=[*using(), pytest.mark.quick]`

    """
    _using(program)
    return _using_cache[program][1]


#: For ctests that cross-check an alternate two-electron integral package against the default. The default case
#: leaves INTEGRAL_PACKAGE alone, so a CI lane that changes the default still tests it.
integral_package_combinations = pytest.mark.parametrize("intpkg", [
    pytest.param(None, id="default"),
    pytest.param("libcint", id="libcint", marks=using("cint")),
])


def integral_package_setenv(intpkg):
    """Environment flags for one entry of :data:`integral_package_combinations`."""
    return ["_PSI4_USE_LIBCINT"] if intpkg == "libcint" else None


def ctest_labeler(labels: str):
    """Apply each label in ``labels`` as PyTest marks. Also adds "psi" and "cli" marks.

    Parameters
    ----------
    labels
        A semicolon-separated list of labels to be applied as PyTest marks.
        These are usually copied from CMakeLists.txt.

    """
    if labels:
        marks = [getattr(pytest.mark, m) for m in labels.split(";")]
    else:
        marks = []
    all_marks = (*marks, pytest.mark.psi, pytest.mark.cli)
    return _compose_decos(all_marks)


hardware_nvidia_gpu = pytest.mark.skipif(
    True,  #is_nvidia_gpu_present() is False,
    reason='Psi4 not detecting Nvidia GPU via `nvidia-smi`. Install one')


@contextmanager
def xfail_on_pubchem_unavailable():
    """Xfail, rather than fail, a test whose PubChem lookup didn't get through: PubChem busy (HTTP 503,
    PUGREST.ServerBusy), timed out (HTTP 504), or not reachable at all. Any other failure still fails.
    After QCElemental's ``xfail_on_pubchem_busy``, but reading the psi4 output that ``ctest_runner`` reports.

    """
    try:
        yield
    except AssertionError as e:
        if re.search(r"HTTP Error 50[34]|urlopen error", str(e)):
            pytest.xfail("PubChem unavailable")
        raise


#: The six meaningful combinations of orbital optimizer packages. ORBITAL_OPTIMIZER_PACKAGE
#: drives the first-order iterations; SECOND_ORDER_ORBITAL_OPTIMIZER_PACKAGE takes over once
#: SOSCF turns second-order iterations on, so it is only meaningful when SOSCF is true.
orbital_optimizer_combinations = pytest.mark.parametrize("oopkg,soopkg", [
    pytest.param(None,  None,     id="internal"),
    pytest.param("ooo", None,     id="ooo", marks=using("ooo")),
    pytest.param(None,  "soscf",  id="internal-soscf"),
    pytest.param(None,  "otr",    id="internal-otr", marks=using("otr")),
    pytest.param("ooo", "soscf",  id="ooo-soscf", marks=using("ooo")),
    pytest.param("ooo", "otr",    id="ooo-otr", marks=[*using("ooo"), *using("otr")]),
])


#: For tests whose method rules out second-order convergence altogether -- a VV10 or
#: meta-GGA functional, say -- so that only the first-order package is worth varying.
first_order_optimizer_combinations = pytest.mark.parametrize("oopkg,soopkg", [
    pytest.param(None,  None, id="internal"),
    pytest.param("ooo", None, id="ooo", marks=using("ooo")),
])


#: For tests that turn |scf__soscf| on themselves, so only the two packages are worth
#: varying. Unlike the six-way, this never runs a first-order-only case.
second_order_optimizer_combinations = pytest.mark.parametrize("oopkg,soopkg", [
    pytest.param(None,  None,  id="internal-soscf"),
    pytest.param("ooo", None,  id="ooo-soscf", marks=using("ooo")),
    pytest.param(None,  "otr", id="internal-otr", marks=using("otr")),
    pytest.param("ooo", "otr", id="ooo-otr", marks=[*using("ooo"), *using("otr")]),
])


#: For expensive downstream tests -- gradients, hessians, finite differences -- where the
#: optimizer only sets up the SCF reference and the full cross-product is not worth the
#: runtime. A baseline and one configuration exercising both add-ons at once.
internal_and_ooootr_combinations = pytest.mark.parametrize("oopkg,soopkg", [
    pytest.param(None,  None,  id="internal"),
    pytest.param("ooo", "otr", id="ooo-otr", marks=[*using("ooo"), *using("otr")]),
])


def orbital_optimizer_setenv(oopkg, soopkg):
    """Environment flags for one entry of :data:`orbital_optimizer_combinations`."""
    setenv = []
    if oopkg == "ooo":
        setenv.append("_PSI4_USE_OOPKG")
    if soopkg == "soscf":
        setenv.append("_PSI4_USE_SOSCF")
    elif soopkg == "otr":
        setenv.append("_PSI4_USE_OTRPKG")
    return setenv or None


def ctest_runner(inputdatloc, *, extra_infiles: List = None, outfiles: List = None, setenv: List = None):
    """Called from a mock PyTest function, this takes a full path ``inputdatloc`` to an ``"input.dat"`` file set up for
    CTest and submits it to the ``psi4`` executable. Any auxiliary files with names listed in ``extra_infiles`` that reside
    alongside ``inputdatloc`` are placed in the Psi4 execution directory. Any strings listed in ``setenv`` are available
    in the test as environment variables set to "1".

    """
    from qcengine.util import execute
    import psi4

    # Pass runtime env through to `execute`
    # * appending Psi4 import path (after all, it worked previous line) since partial/relative paths not robust
    psiimport = Path(psi4.__file__).parent.parent
    env = os.environ.copy()
    if "PYTHONPATH" in env:
        env["PYTHONPATH"] += os.pathsep + str(psiimport)
    else:
        env["PYTHONPATH"] = str(psiimport)

    # On Windows, ensure UTF-8 encoding for stdout to handle section symbols and other Unicode
    if sys.platform.startswith("win"):
        env["PYTHONIOENCODING"] = "utf-8"

    if setenv:
        for ev in setenv:
            env[ev] = "1"

    ctestdir = Path(inputdatloc).resolve().parent

    if (ctestdir / "input.dat").exists():
        inputdat = "input.dat"
    elif (ctestdir / "input.py").exists():
        inputdat = "input.py"

    infiles = [inputdat]
    if extra_infiles:
        infiles.extend(extra_infiles)
    infiles_with_contents = {(Path(fl).name if Path(fl).is_absolute() else fl): (ctestdir / fl).read_text() for fl in infiles}

    # Note:  The simple `command = ["psi4", "input.dat"]` works fine for Linux and Mac but not for Windows.
    #   L/M/W   ok with `command = [which("psi4"), "input.dat"]` where `which` on Windows finds the psi4.bat file that points to the psi4 python script. -or-
    #   L/M/W   ok with `command = [sys.executable, psi4.executable, "input.dat"]` aka `python /full/path/bin/psi4 input.dat`.
    #   Latter chosen as `psi4.executable` is path computed by `import psi4`, so assured correspondence.
    # Note:  The input.py in json/, python/, and psi4numpy/ are not being treated best.
    #   Properly, as in CTest, it's `command = [sys.executable, "input.py"]`.
    #   Have to either have 3-item `command` or pass PYTHONPATH through env. Since some tests (fsapt) "import psi4" internally, doing both.
    #   The "exe" rerouting is for Windows conda package Scripts/psi4.exe file. It gives an encoding error if Python in command.
    # * Toggle `scratch_messy` to examine scratch contents.
    if Path(psi4.executable).suffix == ".exe":
        command = [psi4.executable, inputdat]
    else:
        command = [sys.executable, psi4.executable, inputdat]
    _, output = execute(command, infiles_with_contents, outfiles, environment=env, scratch_messy=False)

    retcode = output["proc"].poll()
    success = retcode == 0
    if not success:
        # Report the return code, not just the streams. A crash before Psi4 prints anything
        # -- an illegal instruction in a linked add-on, say -- leaves stdout and stderr empty,
        # and then the return code is the only clue there is.
        report = f"psi4 exited {retcode}"
        if retcode is not None and retcode < 0:
            report += f" (killed by signal {-retcode})"
        report += "\n\n=== stdout ===\n" + output["stdout"] + "\n=== stderr ===\n" + output["stderr"]
    assert success, report
