import warnings

import pytest
import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

# Geometries within the 1e-8 symmetry tolerance of a more symmetric one; the operations that pass one by one
# do not form a group.

# gh-3213: two mirror planes pass, the C2 axis they imply does not
_ch4 = """
C     0.0000000182   -0.0000000013    0.0000000175
H    -0.6691384315    0.8462762237   -0.0845771730
H    -0.3913180530   -0.8282585144   -0.5761431456
H     0.0839750469   -0.2910425067    1.0389058590
H     0.9764814973    0.2730248868   -0.3781855106
"""

# gh-948: sigma(xz) and sigma(yz) pass, C2(z) does not
_c7h11n2 = """
1 1
nocom
C            0.000000000445    -0.000000002634    -0.176009819382
C            0.017055492504     1.213674219316     0.519005187104
C            0.010905297833     1.207533611621     1.904879649273
C            0.000000001371    -0.000000001015     2.595491320593
C           -0.010905296809    -1.207533610178     1.904879653967
C           -0.017055492743    -1.213674218642     0.519005186244
C            0.000000000685    -0.000000001418    -1.643506768663
H           -0.011074063554     2.157895826255    -0.014254560550
H            0.006037200834     2.144998257605     2.447030976059
H            0.000000002397     0.000000004130     3.679031777447
H           -0.006037200687    -2.144998259786     2.447030974663
H            0.011074059226    -2.157895829902    -0.014254553860
N           -0.738518375832    -0.879256115198    -2.298061241871
N            0.738518376065     0.879256115454    -2.298061238276
H            0.714314308196     0.973365270982    -3.302615035270
H            1.398512102453     1.450008704958    -1.792988230964
H           -1.398512105220    -1.450008704099    -1.792988237236
H           -0.714314307164    -0.973365267449    -3.302615039280
"""

# H 4e-9 bohr off the z axis in x and y: sigma(xz) and sigma(yz) pass, C2(z) does not (C++ detection)
_hf = """
0 1
F 0 0 0
H 4e-9 4e-9 1.8163
units bohr
nocom
"""


@pytest.mark.parametrize("geom", [_ch4, _c7h11n2, _hf], ids=["gh3213", "gh948", "hf_off_axis"])
@pytest.mark.parametrize("symmetry", ["", "symmetry c1"], ids=["auto", "c1"])
def test_near_symmetric_point_group(geom, symmetry):
    """Building the basis set (C++ and qcdb point-group detection) works and gives a D2h subgroup."""
    mol = psi4.geometry(geom + symmetry)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        wfn = psi4.core.Wavefunction.build(mol, "sto-3g")
    pg = wfn.molecule().point_group().full_name()
    if symmetry:
        assert pg == "C1"
    else:
        assert pg in ("C1", "Cs(X)", "Cs(Y)", "Cs(Z)", "C2v(X)", "C2v(Y)", "C2v(Z)")


def test_qcdb_warns():
    """The qcdb detection says when it drops operations."""
    mol = psi4.geometry(_ch4)
    with pytest.warns(UserWarning, match="do not form a group"):
        psi4.core.Wavefunction.build(mol, "sto-3g")


def test_near_symmetric_energy_matches_c1():
    """The SCF in the reduced point group gives the C1 energy."""
    psi4.set_options({"scf_type": "pk", "e_convergence": 1e-10, "d_convergence": 1e-8})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        e_sym = psi4.energy("scf/sto-3g", molecule=psi4.geometry(_ch4))
        e_c1 = psi4.energy("scf/sto-3g", molecule=psi4.geometry(_ch4 + "symmetry c1"))
    assert e_sym == pytest.approx(e_c1, abs=1.e-9)


def test_cpp_warns_once(tmp_path):
    """The C++ detection prints its warning once per geometry update (full point group stays silent)."""
    out = tmp_path / "pg.out"
    psi4.set_output_file(str(out), False)
    mol = psi4.core.Molecule.from_string(_hf)
    mol.update_geometry()
    psi4.set_output_file(str(tmp_path / "rest.out"), False)
    assert out.read_text().count("do not form a group") == 1
