"""Ordering and permutation weights of packed Cartesian multipole components."""

from collections import Counter
from enum import Enum
from itertools import combinations_with_replacement, product

import numpy as np
from pydantic import Field

from qcp_objects.config import MAX_RANK
from qcp_objects.util.import_helper import myBaseModel


class CartesianComponentOrder(str, Enum):
    """Packing order for the unique components of a symmetric Cartesian tensor."""

    LOWER_TRIANGULAR = 'lower_triangular'
    UPPER_TRIANGULAR = 'upper_triangular'
    STONE = 'stone'

    def labels(self, rank: int) -> tuple[str, ...]:
        """Return the component labels in vector order, from charge through MAX_RANK."""
        if rank not in range(MAX_RANK + 1):
            raise ValueError(f'Expected a multipole rank from 0 through {MAX_RANK}, got {rank}')
        labels = _COMPONENT_LABELS[self][rank]
        # Verify the hardcoded sequence for the requested rank on every call.
        if labels != _generate_component_labels(self, int(rank)):
            raise ValueError(f'Hardcoded Cartesian labels differ from generated labels for '
                             f'{self.value}, rank {rank}')
        return labels


DEFAULT_ORDERING = CartesianComponentOrder.LOWER_TRIANGULAR

class OrderedCartesianModel(myBaseModel):
    """A model whose packed Cartesian data uses one declared component order."""

    ordering: CartesianComponentOrder = Field(default=DEFAULT_ORDERING, frozen=True)


_COMPONENT_LABELS = {
    CartesianComponentOrder.LOWER_TRIANGULAR: {
        0: ('0',),
        1: ('x', 'y', 'z'),
        2: ('xx', 'xy', 'yy', 'xz', 'yz', 'zz'),
        3: ('xxx', 'xxy', 'xyy', 'yyy', 'xxz', 'xyz', 'yyz', 'xzz', 'yzz', 'zzz'),
        4: ('xxxx', 'xxxy', 'xxyy', 'xyyy', 'yyyy',
            'xxxz', 'xxyz', 'xyyz', 'yyyz', 'xxzz', 'xyzz', 'yyzz', 'xzzz', 'yzzz', 'zzzz'),
        5: ('xxxxx', 'xxxxy', 'xxxyy', 'xxyyy', 'xyyyy', 'yyyyy', 'xxxxz',
            'xxxyz', 'xxyyz', 'xyyyz', 'yyyyz', 'xxxzz', 'xxyzz', 'xyyzz',
            'yyyzz', 'xxzzz', 'xyzzz', 'yyzzz', 'xzzzz', 'yzzzz', 'zzzzz'),
    },
    CartesianComponentOrder.UPPER_TRIANGULAR: {
        0: ('0',),
        1: ('x', 'y', 'z'),
        2: ('xx', 'xy', 'xz', 'yy', 'yz', 'zz'),
        3: ('xxx', 'xxy', 'xxz', 'xyy', 'xyz', 'xzz', 'yyy', 'yyz', 'yzz', 'zzz'),
        4: ('xxxx', 'xxxy', 'xxxz', 'xxyy', 'xxyz', 'xxzz', 'xyyy', 'xyyz',
            'xyzz', 'xzzz', 'yyyy', 'yyyz', 'yyzz', 'yzzz', 'zzzz'),
        5: ('xxxxx', 'xxxxy', 'xxxxz', 'xxxyy', 'xxxyz', 'xxxzz', 'xxyyy',
            'xxyyz', 'xxyzz', 'xxzzz', 'xyyyy', 'xyyyz', 'xyyzz', 'xyzzz',
            'xzzzz', 'yyyyy', 'yyyyz', 'yyyzz', 'yyzzz', 'yzzzz', 'zzzzz'),
    },
    # Stone GDMA manual, Table 2, gives these row orders for ranks 1–4.
    # Rank 5 extends the lower-triangular sequence used there for ranks 3–4.
    CartesianComponentOrder.STONE: {
        0: ('0',),
        1: ('z', 'x', 'y'),
        2: ('xx', 'yy', 'zz', 'xy', 'xz', 'yz'),
        3: ('xxx', 'xxy', 'xyy', 'yyy', 'xxz', 'xyz', 'yyz', 'xzz', 'yzz', 'zzz'),
        4: ('xxxx', 'xxxy', 'xxyy', 'xyyy', 'yyyy',
            'xxxz', 'xxyz', 'xyyz', 'yyyz', 'xxzz', 'xyzz', 'yyzz', 'xzzz', 'yzzz', 'zzzz'),
        5: ('xxxxx', 'xxxxy', 'xxxyy', 'xxyyy', 'xyyyy', 'yyyyy', 'xxxxz',
            'xxxyz', 'xxyyz', 'xyyyz', 'yyyyz', 'xxxzz', 'xxyzz', 'xyyzz',
            'yyyzz', 'xxzzz', 'xyzzz', 'yyzzz', 'xzzzz', 'yzzzz', 'zzzzz'),
    },
}


def _generate_component_labels(order, rank):
    labels = [''.join(indices) or '0' for indices in combinations_with_replacement('xyz', rank)]
    if order is CartesianComponentOrder.STONE and rank == 1:
        # Q10, Q11c, Q11s are the z, x, y dipole components.
        return ('z', 'x', 'y')
    if order is CartesianComponentOrder.STONE and rank == 2:
        # Keep the three diagonal terms before the mixed terms.
        labels.sort(key=lambda label: label[0] != label[1])
    elif order is not CartesianComponentOrder.UPPER_TRIANGULAR:
        labels.sort(key=lambda label: label[::-1])
    return tuple(labels)


def test_component_labels_match_generated_orderings():
    for order in CartesianComponentOrder:
        for rank in range(MAX_RANK + 1):
            order.labels(rank)


def cartesian_monomials(rank: int, ordering=DEFAULT_ORDERING):
    """Return unnormalized monomials in component order for same-shaped x, y, z arrays."""
    labels = CartesianComponentOrder(ordering).labels(rank)
    if rank == 0:
        return (lambda x, y, z: np.ones_like(x),)

    def make_monomial(label):
        axes = tuple('xyz'.index(axis) for axis in label)

        def evaluate(x, y, z):
            coordinates = (x, y, z)
            value = coordinates[axes[0]]
            for axis in axes[1:]:
                value = value * coordinates[axis]
            return value

        return evaluate

    return tuple(make_monomial(label) for label in labels)


# Number of full-tensor entries represented by each symmetric component.
_PERMUTATION_WEIGHTS = {
    0: {'0': 1},
    1: {'x': 1, 'y': 1, 'z': 1},
    2: {'xx': 1, 'xy': 2, 'yy': 1, 'xz': 2, 'yz': 2, 'zz': 1},
    3: {'xxx': 1, 'xxy': 3, 'xyy': 3, 'yyy': 1,
        'xxz': 3, 'xyz': 6, 'yyz': 3, 'xzz': 3, 'yzz': 3, 'zzz': 1},
    4: {'xxxx': 1, 'xxxy': 4, 'xxyy': 6, 'xyyy': 4, 'yyyy': 1,
        'xxxz': 4, 'xxyz': 12, 'xyyz': 12, 'yyyz': 4, 'xxzz': 6,
        'xyzz': 12, 'yyzz': 6, 'xzzz': 4, 'yzzz': 4, 'zzzz': 1},
    5: {'xxxxx': 1, 'xxxxy': 5, 'xxxyy': 10, 'xxyyy': 10, 'xyyyy': 5,
        'yyyyy': 1, 'xxxxz': 5, 'xxxyz': 20, 'xxyyz': 30, 'xyyyz': 20,
        'yyyyz': 5, 'xxxzz': 10, 'xxyzz': 30, 'xyyzz': 30, 'yyyzz': 10,
        'xxzzz': 10, 'xyzzz': 20, 'yyzzz': 10, 'xzzzz': 5, 'yzzzz': 5,
        'zzzzz': 1},
}


def get_cartesian_degeneracies(rank: int, ordering=DEFAULT_ORDERING) -> np.ndarray:
    """Return the diagonal permutation-count matrix W in the requested ordering.

    For packed Cartesian tensors a and b, a.T @ W @ b is their full tensor
    contraction. For example, xy represents both xy and yx and has weight 2.
    """
    labels = CartesianComponentOrder(ordering).labels(rank)
    weights = _PERMUTATION_WEIGHTS[rank]
    # Verify the requested rank before building the matrix, including on imported calls.
    if weights != _count_permutations(rank):
        raise ValueError(f'Hardcoded Cartesian degeneracies differ from permutation counts for rank {rank}')
    return np.diag([weights[label] for label in labels])


def _count_permutations(rank):
    return Counter(''.join(sorted(indices)) or '0' for indices in product('xyz', repeat=rank))


def commute_cartesian_components(values, rank, *, source, target=DEFAULT_ORDERING, axis=0):
    """Return a copy with the Cartesian component axis permuted from source to target.

    Use axis=0 for a component vector or the rows of a spherical-to-Cartesian
    matrix, and axis=1 for the columns of a Cartesian-to-spherical matrix.
    """
    source_labels = CartesianComponentOrder(source).labels(rank)
    target_labels = CartesianComponentOrder(target).labels(rank)
    values = np.asarray(values)
    if not -values.ndim <= axis < values.ndim:
        raise ValueError(f'Axis {axis} is out of range for shape {values.shape}')
    if values.shape[axis] != len(source_labels):
        raise ValueError(f'Rank {rank} requires {len(source_labels)} Cartesian components '
                         f'on axis {axis}, got shape {values.shape}')
    indices = [source_labels.index(label) for label in target_labels]
    return np.take(values, indices, axis=axis)


def test_weight_matrices_match_permutation_counts():
    for rank in range(MAX_RANK + 1):
        counts = _count_permutations(rank)
        for order in CartesianComponentOrder:
            expected = [counts[label] for label in order.labels(rank)]
            np.testing.assert_array_equal(get_cartesian_degeneracies(rank, order), np.diag(expected))


# Run the complete verification suite when this module is executed as a script.
if __name__ == '__main__':
    test_component_labels_match_generated_orderings()
    test_weight_matrices_match_permutation_counts()
    print(f'Verified permutation weights for ranks 0–{MAX_RANK} in all three Cartesian orderings.')
