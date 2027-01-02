"""run_qcschema leaves nothing in scratch, and nothing of a parent session is removed."""
import os

import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


def _input(**keywords):
    return {
        "schema_name": "qcschema_input",
        "schema_version": 1,
        "molecule": {"symbols": ["He"], "geometry": [0.0, 0.0, 0.0]},
        "driver": "energy",
        "model": {"method": "hf", "basis": keywords.pop("basis", "cc-pvdz")},
        "keywords": {"scf_type": "df", **keywords},
    }


@pytest.fixture
def scratch(tmp_path):
    manager = psi4.core.IOManager.shared_object()
    before = manager.get_default_path()
    manager.set_default_path(str(tmp_path))
    yield tmp_path
    manager.set_default_path(before)
    psi4.core.clean()
    psi4.core.clean_options()


@pytest.mark.parametrize("postclean", [True, False])
@pytest.mark.parametrize("keywords, success", [
    pytest.param({}, True, id="converged"),
    pytest.param({"maxiter": 1}, False, id="unconverged"),
    pytest.param({"basis": "no-such-basis"}, False, id="bad-basis"),
])
def test_run_qcschema_cleans_scratch(scratch, postclean, keywords, success):
    parent = scratch / "parent.180.npy"
    parent.write_text("a parent session's file")
    psi4.extras.register_numpy_file(str(parent))
    registered = list(psi4.extras.numpy_files)
    try:
        ret = psi4.schema_wrapper.run_qcschema(_input(**keywords), postclean=postclean, return_dict=True)
        assert ret["success"] is success
        assert os.listdir(scratch) == [parent.name]
        assert psi4.extras.numpy_files == registered
    finally:
        psi4.extras.numpy_files.remove(str(parent))


def test_run_qcschema_unclean_keeps_orbitals(scratch):
    """clean=False, as in psi4 --messy, must keep the scratch files. Only the temporary output goes."""
    ret = psi4.schema_wrapper.run_qcschema(_input(), clean=False, return_dict=True)
    assert ret["success"]
    suffixes = [f.suffix for f in scratch.iterdir()]
    assert ".npy" in suffixes
    assert ".qcschema_tmpout" not in suffixes


def test_failed_composite_cleans_scratch(scratch):
    """The pieces of a composite job run through run_qcschema too."""
    mol = psi4.geometry("He")
    psi4.set_options({"scf_type": "df", "maxiter": 1})
    with pytest.raises(Exception, match="converge"):
        psi4.energy("hf/cc-pv[dt]z", molecule=mol)
    assert os.listdir(scratch) == []


def test_failed_job_leaves_next_job_alone(scratch):
    """Every job starts from default options, also after one that failed."""
    alone = psi4.schema_wrapper.run_qcschema(_input(), postclean=False, return_dict=True)
    failed = psi4.schema_wrapper.run_qcschema(_input(scf_type="pk", maxiter=1), postclean=False, return_dict=True)
    after = psi4.schema_wrapper.run_qcschema(_input(), postclean=False, return_dict=True)
    assert not failed["success"]
    assert after["return_result"] == pytest.approx(alone["return_result"], abs=1.e-10)
