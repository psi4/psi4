"""A failed job must neither leak its own options nor lose those of the session that asked for it."""
import pytest

import psi4
from addons import using

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.fixture(autouse=True)
def default_options():
    psi4.core.clean_options()
    yield
    psi4.core.clean()
    psi4.core.clean_options()


def _changed_options():
    return psi4.driver.p4util.prepare_options_for_set_options()


def _input(basis="cc-pvdz", **keywords):
    return {
        "schema_name": "qcschema_input",
        "schema_version": 1,
        "molecule": {"symbols": ["He"], "geometry": [0.0, 0.0, 0.0]},
        "driver": "energy",
        "model": {"method": "hf", "basis": basis},
        "keywords": {"scf_type": "df", **keywords},
    }


def test_hold_options_state_restores_after_exception():
    psi4.set_options({"e_convergence": 1.e-9, "scf__maxiter": 42})
    before = _changed_options()
    with pytest.raises(RuntimeError, match="inside"):
        with psi4.driver.p4util.hold_options_state():
            psi4.core.clean_options()
            psi4.set_options({"maxiter": 7, "basis": "sto-3g"})
            raise RuntimeError("inside")
    assert _changed_options() == before


COMPOSITES = pytest.mark.parametrize("run", [
    pytest.param(lambda mol: psi4.energy("hf/cc-pv[dt]z", molecule=mol), id="cbs"),
    pytest.param(lambda mol: psi4.gradient("hf/cc-pvdz", molecule=mol, dertype=0), id="findif"),
    pytest.param(lambda mol: psi4.energy("hf/cc-pvdz", molecule=mol, bsse_type="cp"), id="nbody",
                 marks=using("qcmanybody")),
])


@COMPOSITES
def test_failed_composite_keeps_session_options(run):
    mol = psi4.geometry("He 0 0 0\n--\nHe 0 0 3")
    psi4.set_options({"scf_type": "df", "e_convergence": 1.e-9, "scf__maxiter": 1})
    before = _changed_options()
    with pytest.raises(Exception, match="converge"):
        run(mol)
    assert _changed_options() == before


@COMPOSITES
def test_session_output_reopened_after_failed_composite(run, tmp_path):
    previous = psi4.core.get_output_file()
    session = str(tmp_path / "session.out")
    psi4.core.set_output_file(session, False)
    try:
        mol = psi4.geometry("He 0 0 0\n--\nHe 0 0 3")
        psi4.set_options({"scf_type": "df", "scf__maxiter": 1})
        with pytest.raises(Exception, match="converge"):
            run(mol)
        # Stop here if it is not reopened, as the next calculation would segfault
        assert psi4.core.get_output_file() == session
        psi4.set_options({"scf__maxiter": 50})
        psi4.energy("hf/cc-pvdz", molecule=mol)
        psi4.core.flush_outfile()
        with open(session) as f:
            assert "Energy and wave function converged" in f.read()
    finally:
        psi4.core.set_output_file(previous, True)


@pytest.mark.parametrize("keywords, success", [
    pytest.param({}, True, id="converged"),
    pytest.param({"maxiter": 1}, False, id="unconverged"),
    pytest.param({"basis": "no-such-basis"}, False, id="bad-basis"),
])
@pytest.mark.parametrize("clean", [True, False])
def test_run_qcschema_resets_options(keywords, success, clean):
    ret = psi4.schema_wrapper.run_qcschema(_input(**keywords), clean=clean, postclean=False, return_dict=True)
    assert ret["success"] is success
    assert bool(_changed_options()) is not clean
