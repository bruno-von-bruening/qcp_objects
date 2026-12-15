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
