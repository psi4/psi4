import pytest

from psi4.driver.p4util.procutil import kwargs_lower

pytestmark = [pytest.mark.psi, pytest.mark.api]


@pytest.mark.parametrize("filename", ["Norbornane", "one_mol", "OffAxis", "YesMol", "true_mos", "FalseStart"])
def test_kwargs_lower_preserves_orbital_filenames(filename):
    assert kwargs_lower({"RESTART_FILE": filename, "WRITE_ORBITALS": filename}) == {
        "restart_file": filename,
        "write_orbitals": filename,
    }


def test_kwargs_lower_preserves_banner():
    assert kwargs_lower({"BANNER": "NO dimer"}) == {"banner": "NO dimer"}


@pytest.mark.parametrize(
    "value, expected",
    [
        ("YES", True),
        ("true", True),
        ("on", True),
        ("1", True),
        (True, True),
        ("No", False),
        ("false", False),
        ("off", False),
        ("0", False),
        (False, False),
    ],
)
def test_kwargs_lower_converts_boolean_values(value, expected):
    assert kwargs_lower({"WRITE_ORBITALS": value})["write_orbitals"] is expected
