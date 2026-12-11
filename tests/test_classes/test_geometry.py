import pytest

from qcp_objects.objects.properties import geometry


@pytest.mark.parametrize("overrides, expected", [
    ({}, (0, 1)),
    ({"charge": None, "multiplicity": None}, (0, 1)),
    ({"charge": 0, "multiplicity": 1}, (0, 1)),
    ({"charge": 1}, (1, 1)),
    ({"multiplicity": 3}, (0, 3)),
])
def test_blank_xyz_comment(tmp_path, recwarn, overrides, expected):
    path = tmp_path / "h2.xyz"
    path.write_text("2\n\nH 0 0 0\nH 0 0 .74\n")

    result = geometry(str(path), **overrides)
    assert (result.charge, result.multiplicity) == expected
    assert not recwarn.list


def write_h2_fchk(tmp_path, charge, multiplicity):
    path = tmp_path / "h2.fchk"
    path.write_text(
        "Hydrogen\nSP RHF STO-3G\n"
        f"Charge I {charge}\nMultiplicity I {multiplicity}\n"
        "Atomic numbers I N= 2\n 1 1\n"
        "Current cartesian coordinates R N= 6\n 0 0 0 0 0 1.4\n"
        "Number of atoms I 2\n"
    )
    return str(path)


@pytest.mark.parametrize("overrides", [{}, {"charge": None, "multiplicity": None},
                                       {"charge": 1, "multiplicity": 2}])
def test_fchk_metadata_merge(tmp_path, recwarn, overrides):
    path = write_h2_fchk(tmp_path, charge=1, multiplicity=2)
    result = geometry(path, **overrides)
    assert (result.charge, result.multiplicity) == (1, 2)
    assert not recwarn.list


@pytest.mark.parametrize("key, file_value, caller_value", [
    ("charge", 0, 1),
    ("charge", 1, 0),
    ("multiplicity", 1, 3),
])
def test_fchk_metadata_conflict(tmp_path, key, file_value, caller_value):
    metadata = {"charge": 0, "multiplicity": 1, key: file_value}
    path = write_h2_fchk(tmp_path, **metadata)
    message = f"Conflicting {key}: keyword argument is {caller_value}, input file provides {file_value}"
    with pytest.raises(ValueError, match=message):
        geometry(path, **{key: caller_value})


def test_coordinate_conflict(tmp_path):
    path = write_h2_fchk(tmp_path, charge=0, multiplicity=1)
    coordinates = [[0, 0, 0], [0, 0, 1.4]]
    geometry(path, coordinates=coordinates)
    coordinates[1][2] = 2.0
    with pytest.raises(ValueError, match="Conflicting coordinates"):
        geometry(path, coordinates=coordinates)


def test_geometry_defaults_without_file():
    result = geometry(atom_types=["He"], coordinates=[(0, 0, 0)], length_units="BOHR")
    assert (result.charge, result.multiplicity) == (0, 1)
