import pytest
import numpy as np
import psi4

from qcelemental.testing import compare_recursive

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.extern]

@pytest.mark.parametrize(
    "frame",
    # * this parameter alters the input molecule by fix_com and fix_orientation to imitate user signaling frame matters or not.
    [
        pytest.param("fixed"),  # fix_=True (no_com/no_reorient)
        pytest.param("free"),  # fix_=False (def)
    ],
)
@pytest.mark.parametrize("deriv", ["0_0", "1_1",
    # pytest.param("1_0", marks=pytest.mark.long),  # not really long but 6x rest of test so no need to run routinely
])
@pytest.mark.parametrize("molmode", [ "geometry", "from_arrays", "from_string", "from_dict", "from_schema_2",])
def test_nopotential(frame, deriv, molmode):
    #! extern5 test with broader checking:
    #! External potential sanity check with 0 charge far away
    #! Checks if all units behave the same and energy is same as no potential

    driver, dertype = deriv.split("_")
    driver = {"0": psi4.energy, "1": psi4.gradient}[driver]

    b2a=0.529177249
    smol_bohr = """
        O  -1.47172427  0.          2.1404605
        H  -1.2598463   1.44393774  3.22442245
        H  -1.2598463  -1.44393774  3.22442056
        units au
        """
    smol_ang = """
        O   -0.778803000000  0.000000000000  1.132683000000
        H   -0.666682000000  0.764099000000  1.706291000000
        H   -0.666682000000  -0.764099000000  1.706290000000
        units ang
        """

    if frame == "fixed":
        fixlines = """
        symmetry c1
        nocom
        noreorient
        """
        smol_bohr += fixlines
        smol_ang += fixlines

    if molmode == "geometry":
        molecule_bohr = psi4.geometry(smol_bohr)
        molecule_ang = psi4.geometry(smol_ang)

    elif molmode == "from_arrays":
        elements = ["O","H","H"]
        # Coordinates added in angstrom
        coords = np.array([[ -0.778803000000 , 0.000000000000,  1.132683000000],
         [ -0.666682000000,  0.764099000000,  1.706291000000],
         [ -0.666682000000,  -0.764099000000 , 1.706290000000]])

        fixargs = {"fix_symmetry": "c1", "fix_com": True, "fix_orientation": True} if frame == "fixed" else {}
        molecule_bohr = psi4.core.Molecule.from_arrays(geom=coords/b2a, elem=elements, **fixargs, units="Bohr")
        molecule_ang  = psi4.core.Molecule.from_arrays(geom=coords, elem=elements, **fixargs)

    elif molmode == "from_string":
        molecule_bohr = psi4.core.Molecule.from_string(smol_bohr)
        molecule_ang = psi4.core.Molecule.from_string(smol_ang)

    elif molmode  == "from_dict":
        dict_bohr = {'provenance': {'creator': 'QCElemental', 'routine': 'qcelemental.molparse.from_string', 'version': '0.29.0'}, 'units': 'Bohr', 'geom': [-1.47172427,  0.        ,  2.1404605 , -1.2598463 ,  1.44393774,
        3.22442245, -1.2598463 , -1.44393774,  3.22442056], 'elea': [16,  1,  1], 'elez': [8, 1, 1], 'elem': ['O', 'H', 'H'], 'mass': [15.99491462,  1.00782503,  1.00782503], 'real': [ True,  True,  True], 'elbl': ['', '', ''], 'fragment_separators': [], 'molecular_charge': 0.0, 'fragment_charges': [0.0], 'molecular_multiplicity': 1, 'fragment_multiplicities': [1]}
        dict_ang = {'provenance': {'creator': 'QCElemental', 'routine': 'qcelemental.molparse.from_string', 'version': '0.29.0'}, 'units': 'Angstrom', 'geom': [-0.778803,  0.      ,  1.132683, -0.666682,  0.764099,  1.706291,
       -0.666682, -0.764099,  1.70629 ], 'elea': [16,  1,  1], 'elez': [8, 1, 1], 'elem': ['O', 'H', 'H'], 'mass': [15.99491462,  1.00782503,  1.00782503], 'real': [ True,  True,  True], 'elbl': ['', '', ''], 'fragment_separators': [], 'molecular_charge': 0.0, 'fragment_charges': [0.0], 'molecular_multiplicity': 1, 'fragment_multiplicities': [1]}

        if frame == "fixed":
            fixargs = {"fix_symmetry": "c1", "fix_com": True, "fix_orientation": True}
        else:
            fixargs = {"fix_com": False, "fix_orientation": False}
        molecule_bohr = psi4.core.Molecule.from_dict({**dict_bohr, **fixargs})
        molecule_ang = psi4.core.Molecule.from_dict({**dict_ang, **fixargs})

    elif molmode == "from_schema_2":
        qcsk_bohr = {'symbols': ['O', 'H', 'H'], 'geometry': [-1.47172427, 0.0, 2.1404605, -1.2598463, 1.44393774, 3.22442245, -1.2598463, -1.44393774, 3.22442056], 'masses': [15.99491461957, 1.00782503223, 1.00782503223], 'atomic_numbers': [8, 1, 1], 'mass_numbers': [16, 1, 1], 'atom_labels': ['', '', ''], 'name': 'H2O', 'molecular_charge': 0.0, 'molecular_multiplicity': 1, 'real': [True, True, True], 'fragments': [[0, 1, 2]], 'fragment_charges': [0.0], 'fragment_multiplicities': [1], 'provenance': {'creator': 'QCElemental', 'routine': 'qcelemental.molparse.from_string', 'version': '0.29.0'}, 'schema_name': 'qcschema_molecule', 'schema_version': 2}
        # note ang same as bohr in QCSchema v2
        qcsk_ang = {'validated': True, 'symbols': ['O', 'H', 'H'], 'geometry': [-1.471724375684933, 0.0, 2.1404606569619493, -1.2598463927724757, 1.443937842736201, 3.224422680333563, -1.2598463927724757, -1.443937842736201, 3.2244207906074376], 'masses': [15.99491461957, 1.00782503223, 1.00782503223], 'atomic_numbers': [8, 1, 1], 'mass_numbers': [16, 1, 1], 'atom_labels': ['', '', ''], 'name': 'H2O', 'molecular_charge': 0.0, 'molecular_multiplicity': 1, 'real': [True, True, True], 'fragments': [[0, 1, 2]], 'fragment_charges': [0.0], 'fragment_multiplicities': [1], 'provenance': {'creator': 'QCElemental', 'routine': 'qcelemental.molparse.from_string', 'version': '0.29.0'}, 'schema_name': 'qcschema_molecule', 'schema_version': 2}

        if frame == "fixed":
            fixargs = {"fix_symmetry": "c1", "fix_com": True, "fix_orientation": True}
        else:
            fixargs = {"fix_com": False, "fix_orientation": False}
        molecule_bohr = psi4.core.Molecule.from_schema({**qcsk_bohr, **fixargs})
        molecule_ang = psi4.core.Molecule.from_schema({**qcsk_ang, **fixargs})

    nre = 9.14756
    assert psi4.compare_values(nre, molecule_bohr.nuclear_repulsion_energy(), 5, f"{molmode}: [1b] Bohr geometry NRE")
    assert psi4.compare_values(nre, molecule_ang.nuclear_repulsion_energy(), 5, f"{molmode}: [1a] Ang geometry NRE")

    external_potentials = [[0.00, np.array([10.0,10.0,10.0]) / b2a]]

    refs = {psi4.energy: -74.96341862235225, psi4.gradient: np.array([[ 1.09256884e-02, -7.29151482e-07,  5.58954770e-02],
 [-5.46279071e-03, -1.75246287e-02, -2.79474763e-02],
 [-5.46289770e-03,  1.75253578e-02, -2.79480007e-02]])}

    psi4.set_options( {
        "scf_type": "df",
        "d_convergence": 12,
        "basis": "STO-3G",
        "print": 0,
        "debug": 0,
    })

    atol = 3.e-6 if deriv == "1_0" else 1.e-6

    ret_bohr_pure = driver('scf', molecule=molecule_bohr, dertype=dertype)
    ene_bohr_pure = psi4.variable("CURRENT ENERGY")
    ret_ang_pure = driver('scf', molecule=molecule_ang, dertype=dertype)
    ene_ang_pure = psi4.variable("CURRENT ENERGY")

    # check energies (always available)
    assert psi4.compare_values(refs[psi4.energy], ene_bohr_pure, atol, f"[2] {molmode} {deriv}: Bohr geometry, no charges vs reference equality")
    assert psi4.compare_values(ene_ang_pure, ene_bohr_pure, atol, f"[3] {molmode} {deriv}: No charges, Bohr vs Angstrom geometry energy equality")

    if molmode == "from_dict" and deriv in ["0_0", "1_1"]:
        with pytest.raises(psi4.ValidationError) as err:
            driver('scf', molecule=molecule_bohr, external_potentials=external_potentials, dertype=dertype)
            driver('scf', molecule=molecule_ang, external_potentials=external_potentials, dertype=dertype)
        assert "Set no_com/no_reorient/symmetry c1 by hand" in str(err.value)
        return

    ret_bohr_charges = driver('scf', molecule=molecule_bohr, external_potentials=external_potentials, dertype=dertype)
    ene_bohr_charges = psi4.variable("CURRENT ENERGY")
    ret_ang_charges = driver('scf', molecule=molecule_ang, external_potentials=external_potentials, dertype=dertype)
    ene_ang_charges = psi4.variable("CURRENT ENERGY")

    # check energies continued
    assert psi4.compare_values(ene_bohr_charges, ene_bohr_pure, atol, f"[4] {molmode} {deriv}: Bohr geometry, charges vs no charges energy equality")
    assert psi4.compare_values(ene_ang_charges, ene_ang_pure, atol, f"[5] {molmode} {deriv}: Angstrom geometry, charges vs no charges energy equality")

    # check returns (redundant for driver=energy; new for gradients)
    # * driver should be imposing fix_*=True when EP specified
    charges_and_pure_frames_should_match = (driver == psi4.energy) or (frame == "fixed")
    if charges_and_pure_frames_should_match:
        assert psi4.compare_values(refs[driver], ret_bohr_pure, atol, f"[6] {molmode} {deriv}: Bohr geometry, no charges vs reference equality")
    assert psi4.compare_values(ret_ang_pure, ret_bohr_pure, atol, f"[7] {molmode} {deriv}: No charges, Bohr vs Angstrom geometry return equality")
    assert psi4.compare_values(ret_ang_charges, ret_bohr_charges, atol, f"[8] {molmode} {deriv}: With charges, Bohr vs Angstrom geometry return equality")
    if charges_and_pure_frames_should_match:
        assert psi4.compare_values(ret_bohr_charges, ret_bohr_pure, atol, f"[9] {molmode} {deriv}: Bohr geometry, charges vs no charges return equality")
        assert psi4.compare_values(ret_ang_charges, ret_ang_pure, atol, f"[10] {molmode} {deriv}: Angstrom geometry, charges vs no charges return equality")


_qxyz1a = [ [-0.5, 1.0, 1.0, 0.0] ]
_qxyz1b = [ [-0.5, [1.0, 1.0, 0.0]] ]
_ans1 = {"C": {"points": _qxyz1a}}
_ans2 = {"B": {"points": _qxyz1a}}
_qxyz4a = [ [-0.5, 1.0, 1.0, 0.0],
            [ 0.5, 0.0, 1.0, 0.0],
            [ 7.7, 0.0, 0.0, 1.0],
            [-7.7, 0.0, 1.0, 1.0] ]
_qxyz4b = [ [-0.5, [1.0, 1.0, 0.0]],
            [ 0.5, [0.0, 1.0, 0.0]],
            [ 7.7, [0.0, 0.0, 1.0]],
            [-7.7, [0.0, 1.0, 1.0]] ]
_ans3 = {"C": {"points": _qxyz4a}}
_ans4 = {"B": {"points": _qxyz4a}}
_qxyzw4a = [ [-0.5, 1.0, 1.0, 0.0, 0.8],
             [ 0.5, 0.0, 1.0, 0.0, 0.7],
             [ 7.7, 0.0, 0.0, 1.0, 0.6],
             [-7.7, 0.0, 1.0, 1.0, 0.5] ]
_qxyzw4b = [ [-0.5, [1.0, 1.0, 0.0], 0.8],
             [ 0.5, [0.0, 1.0, 0.0], 0.7],
             [ 7.7, [0.0, 0.0, 1.0], 0.6],
             [-7.7, [0.0, 1.0, 1.0], 0.5] ]
_ans5 = {"C": {"diffuse": _qxyzw4a}}
_ans6 = {"B": {"diffuse": _qxyzw4a}}
_ans7 = {"C": {"points": _qxyz4a, "diffuse": _qxyzw4a}}
_ans8 = {"B": {"points": _qxyz4a, "diffuse": _qxyzw4a}}
_mat5b = np.identity(5)
_mat5c = psi4.core.Matrix.from_array(_mat5b)
_mat5a = _mat5b.tolist()
_ans9 = {"C": {"matrix": _mat5a}}
_ans10 = {"B": {"matrix": _mat5a}}
_ans11 = {"C": {"points": _qxyz4a, "diffuse": _qxyzw4a, "matrix": _mat5a}}
_ans12 = {"B": {"points": _qxyz4a, "diffuse": _qxyzw4a}, "A": {"matrix": _mat5a}}

@pytest.mark.parametrize("ep,ans", [
    # lone points, 1-atom
    (_qxyz1a, _ans1),
    (_qxyz1b, _ans1),
    (np.array(_qxyz1a), _ans1),
    ([_qxyz1a], _ans1),
    ([_qxyz1b], _ans1),
    ([np.array(_qxyz1a)], _ans1),
    ({"points": _qxyz1a}, _ans1),
    ({"points": _qxyz1b}, _ans1),
    ({"points": np.array(_qxyz1a)}, _ans1),
    ({"b": _qxyz1a}, _ans2),
    ({"B": [_qxyz1b]}, _ans2),
    ({"b": {"points": _qxyz1a}}, _ans2),
    # lone points, 4-atom
    (_qxyz4a, _ans3),
    (_qxyz4b, _ans3),
    (np.array(_qxyz4a), _ans3),
    ([_qxyz4a], _ans3),
    ([_qxyz4b], _ans3),
    ([np.array(_qxyz4a)], _ans3),
    ({"points": _qxyz4a}, _ans3),
    ({"points": _qxyz4b}, _ans3),
    ({"points": np.array(_qxyz4a)}, _ans3),
    ({"b": _qxyz4a}, _ans4),
    ({"B": [_qxyz4b]}, _ans4),
    ({"b": {"points": _qxyz4a}}, _ans4),
    # lone diffuse
    ([None, _qxyzw4a], _ans5),
    ([None, _qxyzw4b], _ans5),
    ([None, np.array(_qxyzw4a)], _ans5),
    ([None, np.array(_qxyzw4a), None], _ans5),
    ({"diffuse": _qxyzw4a}, _ans5),
    ({"diffuse": _qxyzw4b}, _ans5),
    ({"diffuse": np.array(_qxyzw4a)}, _ans5),
    ({"b": {"diffuse": _qxyzw4a}}, _ans6),
    ({"B": {"diffuse": _qxyzw4b}}, _ans6),
    ({"b": [None, _qxyzw4b]}, _ans6),
    # point and diffuse
    ([_qxyz4a, _qxyzw4a], _ans7),
    ([_qxyz4b, _qxyzw4b], _ans7),
    ([_qxyz4a, np.array(_qxyzw4a), None], _ans7),
    ({"points": _qxyz4a, "diffuse": _qxyzw4a, "matrix": None}, _ans7),
    ({"points": _qxyz4b, "diffuse": _qxyzw4b}, _ans7),
    ({"points": _qxyz4a, "diffuse": np.array(_qxyzw4a)}, _ans7),
    ({"b": {"points": _qxyz4a, "diffuse": _qxyzw4a}}, _ans8),
    ({"B": {"points": _qxyz4b, "diffuse": _qxyzw4b}}, _ans8),
    ({"b": [_qxyz4b, _qxyzw4b]}, _ans8),
    # lone matrix
    ([None, None, _mat5a], _ans9),
    ([None, None, _mat5b], _ans9),
    ([None, None, _mat5c], _ans9),
    ({"matrix": _mat5a}, _ans9),
    ({"b": {"matrix": _mat5b}}, _ans10),
    ({"b": [None, None, _mat5c]}, _ans10),
    # altogether now
    ([_qxyz4a, _qxyzw4a, _mat5a], _ans11),
    ([_qxyz4b, _qxyzw4b, _mat5b], _ans11),
    ([_qxyz4a, np.array(_qxyzw4a), _mat5c], _ans11),
    ({"points": _qxyz4a, "diffuse": _qxyzw4a, "matrix": _mat5c}, _ans11),
    ({"points": _qxyz4b, "diffuse": _qxyzw4b, "matrix": _mat5a}, _ans11),
    ({"points": _qxyz4a, "diffuse": np.array(_qxyzw4a), "matrix": _mat5b}, _ans11),
    ({"b": {"points": _qxyz4a, "diffuse": _qxyzw4a}, "A": [None, None, _mat5b]}, _ans12),
    ({"B": {"points": _qxyz4b, "diffuse": _qxyzw4b}, "A": [None, None, _mat5c]}, _ans12),
    ({"b": [_qxyz4b, _qxyzw4b], "a": {"matrix": _mat5a}}, _ans12),
])
def test_extern_parsing(ep, ans):
    cptd = psi4.p4util.validate_external_potential(ep)
    assert compare_recursive(ans, cptd)


@pytest.mark.parametrize("ep", [
    # alone, unwrapped
    (_qxyz1a[0]),
    (_qxyz1b[0]),
    (_qxyz4a[0]),
    (_qxyz4b[0]),
    (np.array(_qxyz1a[0])),
    (np.array(_qxyz4a[0])),
    # lone diffuse, unlabeled/unlisted
    (_qxyzw4a),
    (_qxyzw4b),
    (np.array(_qxyzw4a)),
    ([_qxyzw4a]),
    ([_qxyzw4b]),
    ([np.array(_qxyzw4a)]),
    ({"b": _qxyzw4a}),
    ({"b": [_qxyzw4b]}),
    # lone matrix unlabeled/unlisted
    (_mat5a),
    (_mat5b),
    (_mat5c),
    ([_mat5a]),
    ([_mat5b]),
    ([_mat5c]),
    ({"b": [_mat5a]}),
    ({"b": [_mat5b]}),
    ({"b": [_mat5c]}),
    ({"C": _mat5a}),
    ({"C": _mat5b}),
    ({"C": _mat5c}),
    # point and diffuse
    ([_qxyzw4a, _qxyz4a]),
    ([_qxyzw4b, _qxyz4b]),
    ([np.array(_qxyzw4a), np.array(_qxyz4a)]),
    ({"points": [_qxyz1a]}),
    ({"points": [_qxyz1b]}),
    ({"points": [np.array(_qxyz1a)]}),
    ({"points": [_qxyz4a]}),
    ({"points": [_qxyz4b]}),
    ({"points": [np.array(_qxyz4a)]}),
    ({"b": {"points": [_qxyz1b]}}),
    ({"b": {"points": [_qxyz4b]}}),
    ({"diffuse": [_qxyzw4a]}),
    ({"diffuse": [_qxyzw4b]}),
    ({"diffuse": [np.array(_qxyzw4a)]}),
    ({"b": {"diffuse": [_qxyzw4b]}}),
    ({"points": _qxyz4a, "diffuse": [_qxyzw4a]}),
    ({"points": _qxyz4b, "diffuse": [_qxyzw4b]}),
    ({"points": _qxyz4a, "diffuse": [np.array(_qxyzw4a)]}),
    ({"b": {"points": _qxyz4b, "diffuse": [_qxyzw4b]}}),
    # bad keys
    ({"pointses": np.array(_qxyz1a)}),
    ({"d": _qxyz1a}),
    # bad dims
    ([None, None, np.zeros((6, 5))]),
    ([None, None, np.zeros((6, 6, 4))]),
    # empty
    # ([None, None, None]),
])
def test_extern_parsing_error(ep):
    with pytest.raises((psi4.ValidationError, TypeError)):
        psi4.p4util.validate_external_potential(ep)


_one_far_point = [[0.001, 100.0, 0.0, 0.0]]
_one_farther_point = [[1.0, 0.0, 10000.0, 0.0]]
_one_far_diffuse = [[0.001, 100.0, 0.0, 0.0, 5.0]]
_one_farther_diffuse = [[1.0, 0.0, 10000.0, 0.0, 5.0]]

_three_near_points = np.array([
    [-0.834, 3.11659683, 0.0, -4.45223936],
    [ 0.417, 1.02944157, 0.0, -7.18088642],
    [ 0.417, 1.02944157, 0.0, -1.72359229]])
_three_near_sharp_diffuse = np.array([
    [-0.834,  3.11659683, 0.0, -4.45223936, 1000.0],
    [ 0.417,  1.02944157, 0.0, -7.18088642, 1000.0],
    [ 0.417,  1.02944157, 0.0, -1.72359229, 1000.0]])
_three_near_natural_diffuse = np.array([
    [ 0.417,  1.02944157, 0.0, -7.18088642, 0.2],
    [-0.834,  3.11659683, 0.0, -4.45223936, 0.5],
    [ 0.417,  1.02944157, 0.0, -1.72359229, 0.2]])

_two_very_near_points = np.array([
    [ 1.0, -1.5,  0.1, 2.14],
    [-1.0, -1.5,  0.2, 2.14]])
_two_very_near_sharp_diffuse = np.array([
    [ 1.0, -1.5,  0.1, 2.14, 1000000000.0],
    [-1.0, -1.5,  0.2, 2.14, 1000000000.0]])

@pytest.mark.quick
@pytest.mark.parametrize("ep,anskey", [
    # lone H2O equivalents
    pytest.param(None, "h2o_plain_df", id="water"),
    pytest.param(_one_far_point, "h2o_plain_df", id="water_farP"),
    pytest.param(_one_farther_point, "h2o_plain_df", id="water_farP_2"),
    pytest.param({"diffuse": _one_far_diffuse}, "h2o_plain_df", id="water_farD"),
    pytest.param([None, _one_farther_diffuse], "h2o_plain_df", id="water_farD_2"),
    # H2O + point charge H2O equivalents
    pytest.param(_three_near_points, "h2o_ee_df", id="water_P"),
    pytest.param([_one_far_point, _three_near_sharp_diffuse], "h2o_ee_df", id="water_farP_D"),
    pytest.param([None, _three_near_sharp_diffuse], "h2o_ee_df", id="water_D"),
    pytest.param([_three_near_points[:1], _three_near_sharp_diffuse[1:]], "h2o_ee_df", id="water_2P_D"),
    pytest.param([_three_near_points[1:], _three_near_sharp_diffuse[:1]], "h2o_ee_df", id="water_P_2D"),
    # H2O + diffuse charge H2O equivalents
    pytest.param([None, _three_near_natural_diffuse], "h2o_dd_df", id="water_DD"),
    # H2O + very near strong charges equivalents
    pytest.param(_two_very_near_points, "h2o_de_df", id="water_near_PP"),
    pytest.param([None, _two_very_near_sharp_diffuse], "h2o_de_df", id="water_near_DD"),
    pytest.param([_two_very_near_points[:1], _two_very_near_sharp_diffuse[1:]], "h2o_de_df", id="water_near_DP"),
    pytest.param([_two_very_near_points[1:], _two_very_near_sharp_diffuse[:1]], "h2o_de_df", id="water_near_PD"),
])
def test_extern_points_diffuse(ep, anskey):

    h2o_bohr = [-1.47172438,  0.0,         2.14046066,
                -1.25984639,  1.44393784,  3.22442268,
                -1.25984639, -1.44393784,  3.22442079]
    water = psi4.core.Molecule.from_arrays(units="Bohr", geom=h2o_bohr, elem=["O", "H", "H"])
            #, fix_com=True, fix_orientation=True)

    ans = {
        "h2o_plain_df": {  # copied from psi4/extern1 test
            "energy": -76.010274923509,
        },
        "h2o_ee_df": {  # copied from psi4/extern1 test
            "energy": -76.0194112285529968,
        },
        "h2o_dd_df": {  # uncorroborated, merely to check calc stable
            #"energy": -76.01481363, # all 0.2
            "energy": -76.014805897408,
        },
        "h2o_de_df": {
            "energy": -42.27378086,
        },
    }

    ene = psi4.energy("hf/6-31G*", molecule=water, external_potentials=ep)
    psi4.compare_values(ans[anskey]["energy"], ene, 6, anskey)


def _extern_points_and_diffuse(points=None, diffuse=None):
    """Assemble an ExternalPotential like the driver does via a throwaway wavefunction."""
    from psi4.driver.procrouting.proc import _set_external_potentials_to_wavefunction

    mol = psi4.core.Molecule.from_arrays(units="Bohr", geom=[0, 0, 0, 0, 0, 1.4], elem=["H", "H"],
                                         fix_symmetry="c1", fix_com=True, fix_orientation=True)
    wfn = psi4.core.Wavefunction.build(mol, "sto-3g")
    ep = {}
    if points is not None:
        ep["points"] = points
    if diffuse is not None:
        ep["diffuse"] = diffuse
    _set_external_potentials_to_wavefunction(ep, wfn)
    return wfn.external_pot()


_extern_h2o_bohr = [-1.47172438,  0.0,         2.14046066,
                    -1.25984639,  1.44393784,  3.22442268,
                    -1.25984639, -1.44393784,  3.22442079]


@pytest.mark.quick
@pytest.mark.parametrize("screening", ["csam", "schwarz", "density", "none"])
def test_extern_diffuse_screening(screening):
    """The potential of diffuse charges must not depend on the integral screening algorithm.
    Diffuse charges used to be dropped silently with ``SCREENING NONE``."""

    water = psi4.core.Molecule.from_arrays(units="Bohr", geom=_extern_h2o_bohr, elem=["O", "H", "H"],
                                           fix_symmetry="c1", fix_com=True, fix_orientation=True)
    basis = psi4.core.BasisSet.build(water, "BASIS", "6-31G*")
    ep = _extern_points_and_diffuse(diffuse=[[-0.834, 3.11659683, 0.0, -4.45223948, 0.5],
                                             [0.417, 1.02944157, 0.0, -7.18088971, 2.0]])

    psi4.set_options({"screening": "csam"})
    ref = ep.computePotentialMatrix(basis).np
    assert np.abs(ref).max() > 1.e-2

    psi4.set_options({"screening": screening})
    mat = ep.computePotentialMatrix(basis).np
    assert psi4.compare_values(ref, mat, 1.e-12, f"diffuse potential, screening={screening}")


@pytest.mark.quick
@pytest.mark.parametrize("kind", ["points", "diffuse", "points_diffuse"])
def test_extern_mixed_basis(kind):
    """<bs1|V_ext|bs2> between two basis sets, as needed for OBS/CABS blocks in explicitly correlated methods,
    must reproduce the corresponding block of the single-basis potential matrix."""

    water = psi4.core.Molecule.from_arrays(units="Bohr", geom=_extern_h2o_bohr, elem=["O", "H", "H"],
                                           fix_symmetry="c1", fix_com=True, fix_orientation=True)
    points = [[-0.834, 3.11659683, 0.0, -4.45223948], [0.417, 1.02944157, 0.0, -7.18088971]]
    diffuse = [[0.417, 1.02944157, 0.0, -1.72359012, 0.5], [-0.3, 0.2, 3.0, 1.0, 2.0]]
    ep = _extern_points_and_diffuse(points=points if "points" in kind else None,
                                    diffuse=diffuse if "diffuse" in kind else None)

    # two separate BasisSet objects: the second is not recognized as "the same basis" and takes the mixed-basis route
    bs1 = psi4.core.BasisSet.build(water, "BASIS", "6-31G*")
    bs1_again = psi4.core.BasisSet.build(water, "BASIS", "6-31G*")
    bs2 = psi4.core.BasisSet.build(water, "BASIS", "cc-pVDZ")

    # diffuse charges between different basis sets need unscreened three-center integrals
    psi4.set_options({"screening": "none"})

    ref = ep.computePotentialMatrix(bs1).np
    assert np.abs(ref).max() > 1.e-2
    assert psi4.compare_values(ref, ep.computePotentialMatrix(bs1, bs1).np, 1.e-12, f"{kind}: same basis object")
    assert psi4.compare_values(ref, ep.computePotentialMatrix(bs1, bs1_again).np, 1.e-12, f"{kind}: equal basis sets")

    v12 = ep.computePotentialMatrix(bs1, bs2).np
    v21 = ep.computePotentialMatrix(bs2, bs1).np
    assert v12.shape == (bs1.nbf(), bs2.nbf())
    assert psi4.compare_values(v12, v21.T, 1.e-12, f"{kind}: <bs1|V|bs2> = <bs2|V|bs1>^T")

    if "diffuse" in kind:
        psi4.set_options({"screening": "csam"})
        with pytest.raises(RuntimeError, match="SCREENING = NONE"):
            ep.computePotentialMatrix(bs1, bs2)


def test_extern_mixed_basis_matrix_error():
    """A potential given as a matrix in the orbital basis cannot be evaluated between two basis sets."""

    water = psi4.core.Molecule.from_arrays(units="Bohr", geom=_extern_h2o_bohr, elem=["O", "H", "H"],
                                           fix_symmetry="c1", fix_com=True, fix_orientation=True)
    bs1 = psi4.core.BasisSet.build(water, "BASIS", "6-31G*")
    bs2 = psi4.core.BasisSet.build(water, "BASIS", "cc-pVDZ")
    ep = psi4.core.ExternalPotential()
    ep.setMatrix(psi4.core.Matrix(bs1.nbf(), bs1.nbf()))

    assert ep.computePotentialMatrix(bs1, bs1).np.shape == (bs1.nbf(), bs1.nbf())
    with pytest.raises(RuntimeError, match="cannot be evaluated between two different basis sets"):
        ep.computePotentialMatrix(bs1, bs2)
