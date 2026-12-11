from itertools import combinations
from math import factorial

import numpy as np
import pytest
from numpy.polynomial import Legendre, Polynomial

from qcp_objects.config import MAX_RANK
from qcp_objects.math_objects.multipoles import point_charge_spherical_moments, stone_bases_from_recurrence
from qcp_objects.config.units import Unit, conversion_factor
from qcp_objects.convention.multipolar_ordering import CartesianComponentOrder
from qcp_objects.objects.grids import molecular_isodensity_grid
from qcp_objects.objects.properties import DistributedMultipoleMoments, MolecularMultipoleMoments, convert_multipoles


TAGS = ('mon', 'dip', 'qad', 'oct', 'hxd')


def direct_cartesian_moments(charges, positions, rank, order):
    """Evaluate the Stone Cartesian point-charge tensors directly."""
    radius_squared = (positions ** 2).sum(axis=1)
    values = []
    for label in order.labels(rank):
        axes = ['xyz'.index(axis) for axis in label] if rank else []
        point_moment = np.prod(positions[:, axes], axis=1)
        if rank >= 2:
            # One trace term for each pair of equal Cartesian indices.
            single_trace = np.zeros(len(positions))
            for first, second in combinations(range(rank), 2):
                if axes[first] == axes[second]:
                    remaining = [axis for index, axis in enumerate(axes) if index not in (first, second)]
                    single_trace += np.prod(positions[:, remaining], axis=1)
            point_moment = ((3 / 2, 5 / 2, 35 / 8)[rank - 2] * point_moment
                            - (1 / 2, 1 / 2, 5 / 8)[rank - 2] * radius_squared * single_trace)
        if rank == 4:
            double_trace = sum(axes[0] == axes[partner] and axes[left] == axes[right]
                               for partner, left, right in ((1, 2, 3), (2, 1, 3), (3, 1, 2)))
            point_moment += (1 / 8) * radius_squared ** 2 * double_trace
        values.append(charges @ point_moment)
    return np.array(values)


def direct_spherical_moments(charges, positions, rank):
    """Evaluate the real regular solid harmonics in Stone order and phase."""
    x, y, z = positions.T
    radius_squared = (positions ** 2).sum(axis=1)
    legendre = Legendre.basis(rank).convert(kind=Polynomial)
    values = []
    for order in range(rank + 1):
        derivative = legendre.deriv(order)
        # Expand r**(rank-order) P_rank^(order)(z/r) without dividing by r.
        radial = sum(coefficient * z ** power * radius_squared ** ((rank - order - power) // 2)
                     for power, coefficient in enumerate(derivative.coef) if coefficient)
        solid_harmonic = radial * (x + 1j * y) ** order
        if order == 0:
            values.append(charges @ solid_harmonic.real)
        else:
            norm = np.sqrt(2 * factorial(rank - order) / factorial(rank + order))
            values.extend((norm * (charges @ solid_harmonic.real),
                           norm * (charges @ solid_harmonic.imag)))
    return np.array(values)


@pytest.fixture
def water_charge_distribution():
    sites = np.array([[0, 0, 0], [1.43, 0, 1.11], [-1.43, 0, 1.11]])
    local_offsets = np.array([
        [[0.12, -0.21, 0.32], [-0.34, 0.26, -0.08]],
        [[-0.06, 0.19, 0.29], [0.18, -0.33, 0.09]],
        [[0.09, 0.11, -0.24], [-0.25, 0.07, 0.16]],
    ])
    charges = np.array([[-0.85, 0.10], [0.55, -0.15], [0.40, -0.05]])
    return sites, local_offsets, charges


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
@pytest.mark.parametrize('input_representation', ['cartesian_moments', 'spherical_moments'])
def test_translate_water_site_moments_through_rank_four(
    water_charge_distribution, order, input_representation,
):
    sites, offsets, charges = water_charge_distribution
    bohr_to_angstrom = conversion_factor(Unit.BOHR, Unit.ANGSTROM)
    local_moments = []
    for site_charges, site_offsets in zip(charges, offsets):
        if input_representation == 'cartesian_moments':
            blocks = [direct_cartesian_moments(site_charges, site_offsets, rank, order)
                      for rank in range(5)]
        else:
            blocks = [direct_spherical_moments(site_charges, site_offsets, rank)
                      for rank in range(5)]
        local_moments.append(dict(zip(TAGS, blocks)))
    moments = DistributedMultipoleMoments(
        atom_types=['O', 'H', 'H'], atom_coordinates=sites * bohr_to_angstrom,
        length_units='ANGSTROM', ordering=order, **{input_representation: local_moments},
    )
    charge_positions = (sites[:, None, :] + offsets).reshape(-1, 3)
    center_bohr = np.array([0.36, -0.48, 0.73])
    for center, units, expected_center in [
        (np.zeros(3), None, np.zeros(3)),
        (center_bohr, Unit.BOHR, center_bohr),
        (center_bohr * bohr_to_angstrom, 'angstrom', center_bohr),
    ]:
        result = moments.get_total_moments(center, center_units=units, max_rank=4)
        assert isinstance(result, MolecularMultipoleMoments)
        assert result.ranks == [0, 1, 2, 3, 4]
        assert result.representation == ('C' if input_representation == 'cartesian_moments' else 'S')
        assert result.symmetrized
        assert result.ordering == order
        np.testing.assert_allclose(result.expansion_center, expected_center, atol=1e-14)
        for rank, (start, stop) in zip(result.ranks, result.slices):
            positions = charge_positions - expected_center
            if result.representation == 'C':
                expected = direct_cartesian_moments(charges.ravel(), positions, rank, order)
            else:
                expected = direct_spherical_moments(charges.ravel(), positions, rank)
            np.testing.assert_allclose(result.tensor_elements[start:stop], expected, atol=1e-12, rtol=0)


def test_default_quadrupole_matches_direct_charge_sum(water_charge_distribution):
    sites, offsets, charges = water_charge_distribution
    moments = DistributedMultipoleMoments(
        atom_types=['O', 'H', 'H'], atom_coordinates=sites,
        spherical_moments=[
            {TAGS[rank]: direct_spherical_moments(site_charges, site_offsets, rank)
             for rank in range(3)}
            for site_charges, site_offsets in zip(charges, offsets)
        ],
    )
    center = np.array([0.36, -0.48, 0.73])
    result = moments.get_total_moments(center, center_units='BOHR')
    assert result.ranks == [0, 1, 2]
    positions = (sites[:, None, :] + offsets).reshape(-1, 3) - center
    expected = direct_spherical_moments(charges.ravel(), positions, 2)
    start, stop = result.slices[2]
    np.testing.assert_allclose(result.tensor_elements[start:stop], expected, atol=1e-12, rtol=0)


def test_keep_cartesian_traces_through_rank_five(water_charge_distribution):
    sites, offsets, charges = water_charge_distribution
    order = CartesianComponentOrder.UPPER_TRIANGULAR

    def full_moments(weights, positions, rank):
        scale = (1, 1, 1.5, 2.5, 35 / 8, 63 / 8)[rank]
        components = []
        for label in order.labels(rank):
            axes = ['xyz'.index(axis) for axis in label] if rank else []
            components.append(scale * (weights @ positions[:, axes].prod(axis=1)))
        return components

    moments = DistributedMultipoleMoments(
        atom_types=['O', 'H', 'H'], atom_coordinates=sites, ordering=order,
        cartesian_moments=[{tag: full_moments(weights, local_positions, rank)
                            for rank, tag in enumerate((*TAGS, '32p'))}
                           for weights, local_positions in zip(charges, offsets)],
    )
    center = np.array([0.36, -0.48, 0.73])
    positions = (sites[:, None, :] + offsets).reshape(-1, 3) - center
    result = moments.get_total_moments(center, center_units='BOHR', keep_traces=True)
    for rank, (start, stop) in zip(result.ranks, result.slices):
        expected = full_moments(charges.ravel(), positions, rank)
        np.testing.assert_allclose(result.tensor_elements[start:stop], expected, atol=1e-12, rtol=0)


@pytest.mark.parametrize('site_maxima, expected', [
    ((2, 1, 1), [0, 1]), ((3, 2, 2), [0, 1, 2]), ((0, 0, 0), [0]), ((4, 4, 4), [0, 1, 2, 3, 4]),
])
def test_default_rank_cutoff(site_maxima, expected):
    moments = DistributedMultipoleMoments(
        atom_types=['O', 'H', 'H'], atom_coordinates=[[0, 0, 0], [1, 0, 1], [-1, 0, 1]],
        spherical_moments=[{TAGS[rank]: [1] * (2 * rank + 1) for rank in range(maximum + 1)}
                           for maximum in site_maxima],
    )
    result = moments.get_total_moments()
    assert result.ranks == expected
    assert result.expansion_center == (0, 0, 0)


@pytest.mark.parametrize('max_rank', [None, 1, 4])
def test_missing_intermediate_site_ranks(max_rank):
    moments = DistributedMultipoleMoments(
        atom_types=['H', 'H'], atom_coordinates=[[0, 0, 0], [0, 0, 1]],
        spherical_moments=[{'mon': [1]}, {'mon': [-1], 'oct': [0] * 7}],
    )
    with pytest.raises(ValueError, match=r'Site 1 .*missing intermediate ranks \[1, 2\]'):
        moments.get_total_moments(max_rank=max_rank)


def test_charge_only_sites_produce_quadrupole_and_export_the_center(tmp_path):
    sites = np.array([[1, 2, 3], [-2, 0, 2]])
    charges = np.array([0.75, -0.4])
    moments = DistributedMultipoleMoments(
        atom_types=['H', 'H'], atom_coordinates=sites,
        spherical_moments=[{'mon': [charge]} for charge in charges],
    )
    center = [0.25, -0.5, 0.75]
    result = moments.get_total_moments(center, center_units='BOHR', max_rank=2)
    expected = direct_spherical_moments(charges, sites - center, 2)
    assert result.ranks == [0, 1, 2]
    start, stop = result.slices[2]
    np.testing.assert_allclose(result.tensor_elements[start:stop], expected, atol=1e-14)
    path = tmp_path / 'total.mom'
    result.write_orient_moment_file(output_file=path)
    restored = DistributedMultipoleMoments(path)
    np.testing.assert_allclose(restored.atom_coordinates[0], center)


@pytest.mark.parametrize('kwargs, message', [
    ({'center': (1, 0, 0)}, 'nonzero center requires explicit center_units.*BOHR, ANGSTROM'),
    ({'center': (0, 0)}, 'Missing required argument|Field required'),
    ({'center': (np.nan, 0, 0)}, 'Input should be a finite number'),
    ({'center': (0, np.inf, 0)}, 'Input should be a finite number'),
    ({'center': (1j, 0, 0)}, 'valid number'),
    ({'center_units': 'unknown'}, 'Unsupported unit'),
    ({'center_units': Unit.HARTREE}, "Input should be 'BOHR' or 'ANGSTROM'"),
    ({'keep_traces': True}, 'requires Cartesian input'),
    ({'max_rank': -1}, 'max_rank'),
    ({'max_rank': 6}, 'max_rank'),
    ({'max_rank': 1.5}, 'max_rank'),
    ({'max_rank': True}, 'max_rank'),
])
def test_translation_rejects_invalid_arguments(kwargs, message):
    moments = DistributedMultipoleMoments(
        atom_types=['H'], atom_coordinates=[[0, 0, 0]], spherical_moments=[{'mon': [1]}],
    )
    with pytest.raises(ValueError, match=message):
        moments.get_total_moments(**kwargs)


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_rank_five_translation_and_conversion(water_charge_distribution, order):
    sites, offsets, charges = water_charge_distribution
    local = [{tag: direct_spherical_moments(weights, positions, rank)
              for rank, tag in enumerate((*TAGS, '32p'))}
             for weights, positions in zip(charges, offsets)]
    model = DistributedMultipoleMoments(atom_types=['O', 'H', 'H'], atom_coordinates=sites,
                                        spherical_moments=local, ordering=order)
    center = np.array([0.31, -0.28, 0.39])
    positions = (sites[:, None, :] + offsets).reshape(-1, 3) - center
    expected = direct_spherical_moments(charges.ravel(), positions, 5)
    molecular = model.get_total_moments(center, center_units='bohr')
    assert molecular.ranks == list(range(6))
    start, stop = molecular.slices[5]
    np.testing.assert_allclose(molecular.tensor_elements[start:stop], expected, atol=1e-12, rtol=0)

    cartesian = DistributedMultipoleMoments(atom_types=model.atom_types, atom_coordinates=sites,
                                            cartesian_moments=model.cartesian_moments, ordering=order)
    result = cartesian.get_total_moments(center, center_units='bohr')
    packed = result.tensor_elements[slice(*result.slices[5])]
    assert len(packed) == 21
    np.testing.assert_allclose(convert_multipoles.cartesian_to_spherical(5, packed, ordering=order),
                               expected, atol=1e-12, rtol=0)


def test_rank_five_esp_on_grid():
    # The addition theorem gives q |a|^5 P5(cos(theta)) / |r|^6 for the
    # rank-five contribution of a point charge at a local offset a.
    charge = 0.82
    offset = np.array([0.3, -0.4, 0.7])
    moments = direct_spherical_moments([charge], offset[None, :], 5)
    assert np.count_nonzero(moments) == 11
    site = np.array([[0.6, -0.2, 0.4]])
    model = DistributedMultipoleMoments(atom_types=['H'], atom_coordinates=site,
                                        spherical_moments=[{'32p': moments}])
    vectors = np.array([[0, 0, 2.], [1.2, 0.3, -0.8], [-0.2, 1.5, 0.4]])
    grid = molecular_isodensity_grid(vertices=vectors + site, faces=[[0, 1, 2]],
                                     length_units='BOHR', iso_density_value=0.001)
    total, parts = model.eval_on_grid(grid=grid, ranks=[5])
    radii = np.linalg.norm(vectors, axis=1)
    radius_a = np.linalg.norm(offset)
    cosine = (vectors @ offset) / (radii * radius_a)
    expected = charge * radius_a**5 * Legendre.basis(5)(cosine) / radii**6
    expected *= conversion_factor(Unit.HARTREE, Unit.KJ_MOL)
    np.testing.assert_allclose(total.scalars, expected, atol=1e-12)
    np.testing.assert_array_equal(total.scalars, parts['32p'].scalars)

@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_recurrence_matches_every_conversion_coefficient(order):
    references = convert_multipoles.get_mat_spherical_to_crt_stone(ordering=order)
    bases = stone_bases_from_recurrence(ordering=order)
    assert len(bases) == len(references) == MAX_RANK + 1
    for actual, reference in zip(bases, references):
        np.testing.assert_allclose(actual, reference, atol=2e-15, rtol=0)


@pytest.mark.parametrize('max_rank', [0, 1, MAX_RANK])
def test_point_charge_recurrence(water_charge_distribution, max_rank):
    sites, offsets, charges = water_charge_distribution
    positions = (sites[:, None, :] + offsets).reshape(-1, 3)
    center = positions[0]  # Includes a charge exactly at the expansion center.
    moments = point_charge_spherical_moments(charges.ravel(), positions, center, max_rank=max_rank)
    assert list(moments) == list(range(max_rank + 1))
    for rank, actual in moments.items():
        expected = direct_spherical_moments(charges.ravel(), positions - center, rank)
        np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
