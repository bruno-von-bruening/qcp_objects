import numpy as np
import pytest

from qcp_objects.objects.basis import radial_atomic_basis
from qcp_objects.objects.isa import Stockholder_Partitioning


@pytest.fixture
def partition():
    site = radial_atomic_basis(
        exponent_scales=[[1.0]],
        exponent_orders=[[2.0]],
        normalizations=[[1.0]],
        coefficients=[1.0],
    )
    return Stockholder_Partitioning(
        centers=[(0.0, 0.0, 0.0), (0.0, 0.0, 1.0)],
        atom_types=["H", "H"],
        basis_expansions=[site, site],
    )


def test_isa_radial_tail():
    from qcp_objects.objects.isa import RadialDensity

    # A neighboring atom can be farther away than the largest tabulated radius.
    site = RadialDensity(radial_points=[0.1, 0.3, 0.6, 1.0], radial_weights=[0.1] * 4,
                         density=[1.0, 0.1, 0.001, 1e-10])
    _, values = site.evaluate(np.array([0.0, 0.1, 0.3, 0.5, 0.6, 3.0]))
    assert np.all(values > 0)
    np.testing.assert_allclose(values[[0, 1, 2, 4]], [1.0, 1.0, 0.1, 0.001])
    assert values[-1] == 1e-100


def test_partition_weights(partition):
    np.testing.assert_allclose(partition.partition_weights([0.0, 0.0, 0.5]), [0.5, 0.5])

    # At the first center, the two Gaussian shape functions are 1 and exp(-1).
    expected = np.array([1.0, np.exp(-1.0)])
    expected /= expected.sum()
    np.testing.assert_allclose(partition.partition_weights([0.0, 0.0, 0.0]), expected)
    np.testing.assert_allclose(partition.partition_weights([0.0, 0.0, 1.0]), expected[::-1])


@pytest.mark.parametrize("as_batch", [list, np.array])
def test_partition_weights_batch(partition, as_batch):
    points = [[0.0, 0.0, 1.0], [0.0, 0.0, 0.5], [0.0, 0.0, 0.0]]
    weights = partition.partition_weights(as_batch(points))

    expected = np.stack([partition.partition_weights(point) for point in points])
    np.testing.assert_allclose(weights, expected)
    np.testing.assert_allclose(weights.sum(axis=1), np.ones(3))
    assert partition.partition_weights(as_batch(points[:1])).shape == (1, 2)
    assert partition.partition_weights(as_batch([])).shape == (0, 2)


def test_promolecule(partition):
    center = [0.0, 0.0, 0.0]
    midpoint = [0.0, 0.0, 0.5]
    far_point = [1000.0, 0.0, 0.0]
    at_center = 1.0 + np.exp(-1.0)

    density = partition.promolecule(center)
    assert np.isscalar(density)
    assert density == pytest.approx(at_center)
    np.testing.assert_allclose(
        partition.promolecule([center, midpoint, far_point]),
        [at_center, 2.0 * np.exp(-0.25), 0.0],
    )
    assert partition.promolecule([center]).shape == (1,)
    assert partition.promolecule([]).shape == (0,)


@pytest.mark.parametrize(
    ("point", "message"),
    [
        ([0.0], "three coordinates"),
        ([[0.0, 0.0]], "three coordinates"),
    ],
)
def test_partition_weights_rejects_invalid_evaluation(partition, point, message):
    with pytest.raises(ValueError, match=message):
        partition.partition_weights(point)


def test_underflowed_gaussian_tail(partition):
    point = [1000, 0, 0]
    expected = np.array([1, np.exp(-1)]) / (1 + np.exp(-1))
    np.testing.assert_allclose(partition.partition_weights(point), expected)
    np.testing.assert_allclose(partition.partition_weights([[0, 0, 0.5], point]), [[0.5, 0.5], expected])


@pytest.mark.parametrize('coefficients', [[0, 0], [1, -1], [-1, 3]])
def test_signed_slater_tails(partition, coefficients):
    partition.basis_expansions = [site.model_copy(deep=True) for site in partition.basis_expansions]
    for site, coefficient in zip(partition.basis_expansions, coefficients):
        site.exponent_orders = [[1, 1]]
        site.exponent_scales = [[1, 1]]
        site.normalizations = [[1, -0.25]]
        site.coefficients = [coefficient]
    point = [1000, 0, 0.5]
    if sum(coefficients) == 0:
        with pytest.raises(ValueError, match="sum to zero"):
            partition.partition_weights(point)
    else:
        np.testing.assert_allclose(partition.partition_weights(point), [-0.5, 1.5])


@pytest.mark.parametrize("converged", [True, False, None])
def test_camcasp_solution_round_trip(partition, tmp_path, converged):
    site = partition.basis_expansions[0]
    site.exponent_scales = [[0.123456789123456], [1.71]]
    site.exponent_orders = [[2], [2]]
    site.normalizations = [[0.1234], [3.1]]
    site.coefficients = [0.125, 0.3]
    before = partition.model_dump()
    path = partition.write_solution(tmp_path / "h2.ISA", molecule_name="h2", converged=converged)
    text = path.read_text()
    assert "BEGIN ATOM H_01" in text and "BEGIN ATOM H_02" in text
    assert text.count("MOLECULE h2") == 3
    assert partition.model_dump() == before
    restored = Stockholder_Partitioning.from_file(path)
    assert restored._converged is bool(converged)
    assert restored.atom_types == partition.atom_types
    np.testing.assert_array_equal(restored.centers, partition.centers)
    points = [*partition.centers, [0.35, -0.5, 0.7], [2, 0, 3]]
    for evaluate in ("promolecule", "partition_weights"):
        np.testing.assert_allclose(getattr(restored, evaluate)(points),
                                   getattr(partition, evaluate)(points), rtol=1e-14)
    population = sum(c * n[0] * (np.pi / a[0]) ** 1.5 for c, n, a in
                     zip(site.coefficients, site.normalizations, site.exponent_scales))
    assert float(text.split("ISA-CHARGE")[1].split()[0]) == pytest.approx(population)


def test_camcasp_isa_coordinate_precision(partition, tmp_path):
    # Native COORDS uses six decimal places, SITES seven significant figures.
    path = partition.write_solution(tmp_path / "long.ISA")
    lines = path.read_text().splitlines()
    coords = iter(["-10.076552", "10.076568"])
    sites = iter(["-0.1007655E+02", "0.1007657E+02"])
    for i, line in enumerate(lines):
        if line.strip().startswith("COORDS "):
            lines[i] = f"    COORDS 0.123457 0.000000 {next(coords)}"
        elif line.strip() == "BEGIN SITES":
            fields = lines[i + 1].split()
            fields[3:6] = ["0.1234567E+00", "0.0000000E+00", next(sites)]
            lines[i + 1] = " ".join(fields)
    path.write_text("\n".join(lines) + "\n")
    expected = [[0.1234567, 0, -10.07655160], [0.1234567, 0, 10.07656800]]
    centers = Stockholder_Partitioning.from_file(path).centers
    np.testing.assert_allclose(centers, expected, rtol=0, atol=5e-7)
    np.testing.assert_array_equal(np.asarray(centers)[:, 0], [0.1234567, 0.1234567])

    path.write_text(path.read_text().replace("-10.076552", "-10.086552"))
    with pytest.raises(ValueError, match="COORDS.*SITES"):
        Stockholder_Partitioning.from_file(path)


@pytest.mark.parametrize("coord, site, expected", [
    ("-0.000000", "0.0000000E+00", 0.0),
    ("0.000000", "-0.0000000E+00", 0.0),
    ("-0.000000", "0.1234567E-06", 1.234567e-7),
    ("0.000000", "-0.1234567E-06", -1.234567e-7),
    ("-0.000001", "-0.5000000E-06", -5e-7),
])
def test_camcasp_coordinates_near_zero(coord, site, expected):
    from qcp_objects.file_readers.camcasp_reader import _isa_coordinates

    header = [f"COORDS {coord} 0.000000 0.000000"]
    assert _isa_coordinates(header, [site, "0", "0"]) == [expected, 0, 0]


def test_camcasp_coordinates_opposite_signs():
    from qcp_objects.file_readers.camcasp_reader import _isa_coordinates

    with pytest.raises(ValueError, match="COORDS.*SITES"):
        _isa_coordinates(["COORDS -0.000002 0 0"], ["0.2000000E-05", "0", "0"])


def test_camcasp_site_labels(partition, tmp_path):
    sites = tmp_path / "h2.sites"
    sites.write_text("Sites\nHa 0 0 0 TYPE H\nHb 0 0 1 TYPE H\nEnd\n")
    path = partition.write_solution(tmp_path / "h2.ISA", sites=sites)
    text = path.read_text()
    assert "BEGIN ATOM Ha" in text and "BEGIN ATOM Hb" in text
    sites.write_text("Sites\nHa 0 0 1 TYPE H\nHb 0 0 0 TYPE H\nEnd\n")
    with pytest.raises(ValueError, match="coordinates"):
        partition.write_solution(path, sites=sites)
    assert path.read_text() == text


@pytest.mark.parametrize("field,value", [
    ("exponent_orders", [[1]]),
    ("exponent_scales", [[-1]]),
    ("exponent_scales", [[1, 2]]),
    ("normalizations", [[float("nan")]]),
    ("coefficients", None),
])
def test_invalid_camcasp_basis(partition, tmp_path, field, value):
    setattr(partition.basis_expansions[0], field, value)
    path = tmp_path / "bad.ISA"
    with pytest.raises(ValueError):
        partition.write_solution(path)
    assert not path.exists()


def test_tabulated_isa_requires_portable_output(tmp_path):
    grid = dict(radial_points=[0, 1], radial_weights=[0.1, 0.2], density=[1.0, 0.5])
    partition = Stockholder_Partitioning.from_horton_output(
        dict(method="ISA", coordinate_unit="bohr", numbers=[1], coordinates=[[0, 0, 0]], radial_grids=[grid])
    )
    with pytest.raises(ValueError, match="radial grid"):
        partition.write_solution(tmp_path / "grid.ISA")
