import numpy as np
import pytest

from qcp_objects.objects.grids import molecular_isodensity_grid


VERTICES = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
FACES = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]


@pytest.mark.parametrize("suffix", ["npz", "json.gz", "yml", "yaml.xz"])
def test_surface_and_compact_map(tmp_path, suffix):
    from qcp_objects.objects.grids import TriangulatedSurface, interaction_map
    from qcp_objects.objects.surface_files import read_surface_file, write_surface_file

    # Keep one shared mesh and a potential that references its ordering.
    mesh = TriangulatedSurface(vertices=VERTICES, faces=FACES, length_units="BOHR", genus=0, num_bodies=1)
    path = write_surface_file(tmp_path / f"mesh.{suffix}", mesh.model_dump())
    restored = TriangulatedSurface(path)
    assert restored.meta == mesh.meta
    assert restored.weights_sha256 == mesh.weights_sha256
    mapped = mesh.provide_scalars(np.arange(4, dtype=float), "kJ/mol")
    values = mapped.to_values_file(tmp_path / f"map.{suffix}")
    if suffix == "npz":
        with np.load(values, allow_pickle=False) as data:
            assert set(data.files) == {"scalars", "metadata"}
    np.testing.assert_array_equal(interaction_map.from_values_file(values, path).scalars, mapped.scalars)

    # Conversion preserves the same geometry checks in either format.
    converted = write_surface_file(tmp_path / "map.json.xz", read_surface_file(values))
    np.testing.assert_array_equal(interaction_map.from_values_file(converted, mesh).scalars, mapped.scalars)
    other = TriangulatedSurface(vertices=VERTICES[::-1], faces=FACES, length_units="BOHR")
    with pytest.raises(ValueError, match="grid_points_sha256"):
        interaction_map.from_values_file(values, other)


@pytest.mark.parametrize(
    ("faces", "closed"),
    [
        pytest.param(FACES, True, id="closed-tetrahedron"),
        pytest.param([face[::-1] for face in FACES], True, id="reversed-tetrahedron"),
        pytest.param(FACES[:-1], False, id="boundary"),
        pytest.param([FACES[0][::-1], *FACES[1:]], False, id="inconsistent-winding"),
        pytest.param(FACES * 2, False, id="four-occurrences-per-edge"),
        pytest.param([[0, 0, 1], *FACES[1:]], False, id="self-edge"),
        pytest.param([[0, 2, -1], *FACES[1:]], False, id="negative-index"),
        pytest.param([[0, 2, 4], *FACES[1:]], False, id="out-of-range-index"),
        pytest.param(np.asarray(FACES, dtype=float), False, id="float-indices"),
        pytest.param(np.asarray(FACES, dtype=bool), False, id="boolean-indices"),
        pytest.param([[0, 1, 2, 3]], False, id="non-triangle"),
        pytest.param(np.empty((0, 3), dtype=int), False, id="empty-mesh"),
    ],
)
def test_check_if_closed(faces, closed):
    grid = molecular_isodensity_grid(
        vertices=VERTICES, faces=faces, length_units="BOHR", iso_density_value=0.001,
    )

    assert grid.check_if_closed() is closed


def test_expected_closed_bodies():
    faces = np.array(FACES)
    grid = molecular_isodensity_grid(
        vertices=np.vstack([VERTICES, np.asarray(VERTICES) + 2]),
        faces=np.vstack([faces, faces + 4]), length_units="BOHR", iso_density_value=0.001,
    )
    assert grid.closed_topology() == (2, 0)
    assert grid.meta.num_bodies is None and grid.meta.genus is None
    assert grid.check_if_closed(bodies=2)
    assert not grid.check_if_closed(bodies=1)


def test_surfaces_sharing_a_single_vertex_are_invalid():
    # Keep vertex zero in common while giving the second surface three new vertices.
    second = np.where(np.asarray(FACES) == 0, 0, np.asarray(FACES) + 3)
    grid = molecular_isodensity_grid(
        vertices=np.vstack([VERTICES, -np.eye(3)]), faces=np.vstack([FACES, second]), length_units="BOHR",
    )
    with pytest.raises(ValueError, match="exactly one surface"):
        grid.closed_topology()
    assert not grid.check_if_closed()


def test_closed_torus_counts_as_one_body():
    n = 4
    indices = np.arange(n*n).reshape(n, n)
    a, b = indices.ravel(), np.roll(indices, -1, axis=0).ravel()
    c, d = np.roll(indices, (-1, -1), axis=(0, 1)).ravel(), np.roll(indices, -1, axis=1).ravel()
    # Wrap the periodic triangulation around a ring with a genuine through-hole.
    u, v = np.indices((n, n)).reshape(2, -1) * (2 * np.pi / n)
    radius = 2 + np.cos(v)
    vertices = np.column_stack([radius * np.cos(u), radius * np.sin(u), np.sin(v)])
    faces = np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    grid = molecular_isodensity_grid(vertices=vertices, faces=faces, length_units="BOHR", iso_density_value=0.001)
    assert grid.closed_topology() == (1, 1)
    assert grid.check_if_closed()
    assert grid.check_if_closed(bodies=1)
    assert not grid.check_if_closed(bodies=2)

    # A separate tetrahedron adds a surface without increasing the total genus.
    mixed = molecular_isodensity_grid(
        vertices=np.vstack([vertices, np.asarray(VERTICES) + 5]),
        faces=np.vstack([faces, np.asarray(FACES) + len(vertices)]), length_units="BOHR",
    )
    assert mixed.closed_topology() == (2, 1)

    # Reversed triangles and open boundaries still invalidate the mesh.
    grid.faces[0] = grid.faces[0, ::-1]
    assert not grid.check_if_closed(bodies=1)
    grid.faces = grid.faces[1:]
    assert not grid.check_if_closed(bodies=1)


@pytest.mark.parametrize("suffix", [".json", ".json.xz"])
def test_surface_and_values_hashes(tmp_path, suffix):
    import hashlib
    import json
    import lzma
    from qcp_objects.objects.grids import interaction_map

    grid = molecular_isodensity_grid(vertices=VERTICES, faces=FACES, length_units="BOHR", iso_density_value=.001)
    payload = grid.model_dump()
    for key, triples, dtype in [("grid_points_sha256", VERTICES, "<f8"), ("triangles_sha256", FACES, "<i8")]:
        assert payload[key] == hashlib.sha256(np.array(triples, dtype=dtype).tobytes()).hexdigest()
    path = tmp_path / ("values" + suffix)
    values = np.arange(4.0)
    grid.provide_scalars(values, "kJ/mol").to_values_file(path)
    opener = lzma.open if suffix.endswith(".xz") else open
    with opener(path, "rt") as stream:
        stored = json.load(stream)
    assert "vertices" not in stored and "faces" not in stored
    np.testing.assert_array_equal(interaction_map.from_values_file(path, grid).scalars, values)
    for field, key in [("vertices", "grid_points_sha256"), ("faces", "triangles_sha256")]:
        altered = grid.model_dump()
        altered[field][0] = altered[field][1]
        with pytest.raises(ValueError, match=key):
            molecular_isodensity_grid(altered)
    # Identical vertices and triangles still require the referenced area weights.
    other = molecular_isodensity_grid(vertices=VERTICES, faces=FACES, length_units="BOHR",
                                      weight_type="explicit", weights=[1, 2, 3, 4])
    with pytest.raises(ValueError, match="weights_sha256"):
        interaction_map.from_values_file(path, other)
    grid.faces[0] = grid.faces[0, ::-1]
    with pytest.raises(ValueError, match="triangles_sha256"):
        interaction_map.from_values_file(path, grid)
    grid.faces[0] = FACES[0]
    stored["scalars"].pop()
    with opener(path, "wt") as stream:
        json.dump(stored, stream)
    with pytest.raises(ValueError, match="one ESP value"):
        interaction_map.from_values_file(path, grid)
