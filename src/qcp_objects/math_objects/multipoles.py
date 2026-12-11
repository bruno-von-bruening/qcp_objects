from . import *

from math import comb, factorial
from typing import Annotated

from pydantic import BeforeValidator, Field, FiniteFloat

from qcp_objects.config import MAX_RANK
from qcp_objects.convention.multipolar_ordering import CartesianComponentOrder, DEFAULT_ORDERING, get_cartesian_degeneracies

allowed_representation=Literal['S','C']


MultipoleRank = Annotated[
    int, Field(strict=True, ge=0, le=MAX_RANK),
    BeforeValidator(lambda value: value.item() if isinstance(value, np.integer) else value),
]


def _add_polynomial_product(result, polynomial, axes, factor):
    """Add factor times a Cartesian monomial times polynomial to result."""
    for label, coefficient in polynomial.items():
        product_label = ''.join(sorted(label + axes))
        result[product_label] = result.get(product_label, 0) + factor * coefficient


@val_call
def stone_bases_from_recurrence(
    max_rank: MultipoleRank = MAX_RANK, *, ordering: CartesianComponentOrder = DEFAULT_ORDERING,
):
    """Construct spherical-to-Cartesian matrices for ranks zero through max_rank.

    H[l,m] is the unnormalized regular solid harmonic without the
    Condon–Shortley phase. Store it as monomial labels and coefficients.
    Starting at H[0,0] = 1, the diagonal is
        H[l,l] = (2l-1)(x+iy) H[l-1,l-1].
    For m < l, use the homogeneous associated Legendre recurrence
        (l-m) H[l,m] = (2l-1) z H[l-1,m] - (l+m-1) r² H[l-2,m].
    A harmonic with m > l is zero. See https://dlmf.nist.gov/14.10.E3.
    """
    harmonics = {(0, 0): {'': 1.0}}
    bases = [np.ones((1, 1))]
    for degree in range(1, max_rank + 1):
        labels = ordering.labels(degree)
        columns = []
        for m in range(degree + 1):
            polynomial = {}
            if m == degree:
                previous = harmonics[degree - 1, m - 1]
                _add_polynomial_product(polynomial, previous, 'x', 2 * degree - 1)
                _add_polynomial_product(polynomial, previous, 'y', 1j * (2 * degree - 1))
            else:
                previous = harmonics[degree - 1, m]
                _add_polynomial_product(polynomial, previous, 'z', (2 * degree - 1) / (degree - m))
                if m <= degree - 2:
                    previous_two = harmonics[degree - 2, m]
                    factor = -(degree + m - 1) / (degree - m)
                    for squared_axis in ('xx', 'yy', 'zz'):
                        _add_polynomial_product(polynomial, previous_two, squared_axis, factor)
            harmonics[degree, m] = polynomial
            coefficients = np.array([polynomial.get(label, 0) for label in labels])
            if m == 0:
                columns.append(coefficients.real)
            else:
                # Stone's real cosine and sine components in that order.
                normalized = coefficients * np.sqrt(2 * factorial(degree - m) / factorial(degree + m))
                columns.extend((normalized.real, normalized.imag))
        # Each packed component represents this many equal tensor entries.
        weights = get_cartesian_degeneracies(degree, ordering).diagonal()
        bases.append(np.column_stack(columns) / weights[:, None])
    return bases


@val_call
def point_charge_spherical_moments(
    charges: list[FiniteFloat], positions: list[Coordinate], center: Coordinate = (0, 0, 0),
    *, max_rank: MultipoleRank = MAX_RANK,
):
    """Return Stone spherical moments by rank for charges in e and coordinates in bohr."""
    if len(charges) != len(positions):
        raise ValueError('Provide one position per charge')
    displacements = np.asarray(positions).reshape(-1, 3) - center
    moments = {}
    for rank, basis in enumerate(stone_bases_from_recurrence(max_rank)):
        # Sum q*x^a*y^b*z^c, then contract with each solid harmonic polynomial.
        primitive = [np.dot(charges, displacements[:, key_mapper(label)].prod(axis=1))
                     for label in DEFAULT_ORDERING.labels(rank)]
        weights = get_cartesian_degeneracies(rank).diagonal()
        moments[rank] = basis.T @ (weights * primitive)
    return moments


@val_call
def translate_and_sum_cartesian_moments(
    site_centers: list[Coordinate],
    local_moments: list[dict[int, list[float]]],
    target_center: Coordinate,
    *,
    max_rank: MultipoleRank,
    ordering: CartesianComponentOrder = DEFAULT_ORDERING,
):
    """Sum translated primitive Cartesian moments through the inclusive max_rank.

    Use bohr for both kinds of centers and e * bohr**rank for the moments.
    Each site supplies a mapping from rank to packed symmetric components in
    ordering. Omitted ranks are zero. The result maps ranks to vectors in the
    same ordering.

    For an output component with axes a_j (j = 0, ..., rank-1), the rule is
    M_target[a] = sum_sites sum_S M_site[a_S] * product_(j not in S) d[a_j].
    S is the set of axes (counting repeated slots separately) assigned
    to the local moment in one term of the expansion. The other
    positions contribute one factor of d = site center - target center each.
    The empty local component is the charge. Enumerating positions gives
    repeated axes their binomial multiplicities, e.g. xx has two d_x * mu_x
    terms. For xy, one site contributes M_xy + d_x*mu_y + d_y*mu_x + q*d_x*d_y.

    This is the product expansion in PAMoC, Cartesian Multipole Moment
    Tensors and Polytensors, Eqs. (3.4)–(3.5), with d = -R:
    https://www.pamoc.it/tpc_cart_mom.html
    Primitive components are raw moments of coordinate products with no
    factorial prefactor or trace subtraction.
    """
    if len(site_centers) != len(local_moments):
        raise ValueError('Provide one center per site')

    # Column labels follow the requested Cartesian order. The monopole has no axes.
    labels_by_rank = {
        rank: ('',) if rank == 0 else ordering.labels(rank)
        for rank in range(max_rank + 1)
    }
    # One row per site, one column per label. Sites with a lower maximum
    # rank contribute zeros for their missing local components.
    values_by_rank = {}
    for rank, labels in labels_by_rank.items():
        zero = np.zeros(len(labels))
        values = [site.get(rank, zero) for site in local_moments]
        if any(len(row) != len(labels) for row in values):
            raise ValueError(f'Each rank {rank} moment must have {len(labels)} packed components')
        values_by_rank[rank] = np.stack(values)

    # Each label now indexes a vector over sites. For 'xy', these vectors
    # hold each site's local M_xy and its displacement product d_x * d_y.
    displacements = np.subtract(site_centers, target_center)
    local_components = {}
    displacement_products = {}
    for rank, labels in labels_by_rank.items():
        for label, component in zip(labels, values_by_rank[rank].T):
            local_components[label] = component
            displacement_products[label] = displacements[:, key_mapper(label)].prod(axis=1)

    totals = dict([  (rank, np.zeros(len(labels))) for rank, labels in labels_by_rank.items() ])
    for rank, labels in labels_by_rank.items():
        for component_index, label in enumerate(labels):
            for local_label, shift_label in _translation_terms(label):
                # Works as binomial product adding the local moment and the displacement product for each site.
                # This combination then yields the contribution that is added to
                totals[rank][component_index] += np.dot(
                    local_components[local_label], displacement_products[shift_label]
                )
    return totals


def _translation_terms(component_label):
    """Expand each axis into its local coordinate plus its displacement.

    For 'xy', (x + d_x)(y + d_y) gives four (local, displacement) pairs:
    ('xy', ''), ('x', 'y'), ('y', 'x'), ('', 'xy').
    An empty local label selects the charge. An empty displacement label
    gives a factor of one. For 'xx', ('x', 'x') occurs twice as required.
    """
    terms = [('', '')]
    for axis in component_label:
        expanded = []
        for local_label, shift_label in terms:
            expanded.append((local_label + axis, shift_label))
            expanded.append((local_label, shift_label + axis))
        terms = expanded
    return terms


def orient_component_labels(rank: int):
    """ORIENT labels in real spherical component order for one rank."""
    return [f'Q{rank}0'] + [f'Q{rank}{m}{suffix}' for m in range(1, rank + 1)
                            for suffix in ('c', 's')]


@val_call
def num_elements_per_rank(rank:int,rep:allowed_representation,symm:bool=False) -> int:
    """ return number of elements per moment"""
    if rep=='S' and not symm:
        raise Exception(f"Confusion in input spherical representation and not symmetric. Does not make sence")

    if rep=='S':
        return 2*rank+1
    else:
        if rank==0:
            return 1
        elif rank==1:
            return 3
        else:
            if symm:
                return int( (rank+1)*(rank+2)/2 ) # half the number of elements in matrix and add the trace
            else:
                return 3**rank
        #else: raise NotImplementedError(f"Rank {rank} not implememented yet")

@val_call
def triangular_index(*ints: int) -> int:
    """Return the packed lower-triangular index for a symmetric tensor component."""
    if len(ints) == 0: raise ValueError("triangular_index requires at least one index")
    if len(ints) > MAX_RANK:
        raise NotImplementedError(f"triangular_index only implemented up to rank {MAX_RANK}")

    # Enforce Decreasing order: essential for correct indexing (lower triangular)
    if not all(ints[k] >= ints[k + 1] for k in range(len(ints) - 1)):
        raise Exception(f"Expected non-increasing (symmetric) ordering, got {ints}")

    # Rank-1: just return the index itself
    if len(ints) == 1:
        return ints[0]

    # Rank-2: standard upper-triangular indexing with i >= j
    if len(ints) == 2:
        i, j = ints
        return (i * (i + 1)) // 2 + j
    elif len(ints) == 3:
        i, j, k = ints
        return (i * (i + 1) * (i + 2)) // 6 + (j * (j + 1)) // 2 + k
    elif len(ints) == 4:
        i, j, k, l = ints
        return (i * (i + 1) * (i + 2) * (i + 3)) // 24 + (j * (j + 1) * (j + 2)) // 6 + (k * (k + 1)) // 2 + l
    elif len(ints) == 5:
        i, j, k, l, m = ints
        return comb(i + 4, 5) + comb(j + 3, 4) + comb(k + 2, 3) + comb(l + 1, 2) + m


def key_mapper(key):
    if key=='0':
        return []
    else:
        mapper=dict( 
            (k,i) for i,k in enumerate(['x','y','z'])
        )
        return [ mapper[k] for k in key ]

def symmetrize_tensor(di):
    unique_mapper = {}
    for key in di:
        canonical = ''.join(sorted(key))
        unique_mapper.setdefault(canonical, []).append(key)

    new_di={}
    for k, keys in unique_mapper.items():
        vals=[ di[key] for key in keys ]
        avg=sum(vals)/len(vals)
        assert all( abs( avg - v)<1.e-8 for v in vals), f"Difference larger than threshold in symmetrization for keys {keys} with values {vals}"
        new_di.update( { k: avg } )
    return new_di
