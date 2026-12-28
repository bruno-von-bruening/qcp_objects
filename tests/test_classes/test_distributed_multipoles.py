from pathlib import Path

import numpy as np
import pytest

from qcp_objects.objects.properties import (
    DistributedMultipoleMoments, MolecularMultipoleMoments, convert_multipoles,
)
from qcp_objects.convention.multipolar_ordering import (
    CartesianComponentOrder,
    DEFAULT_ORDERING,
    cartesian_monomials,
    commute_cartesian_components,
    test_component_labels_match_generated_orderings,
    test_weight_matrices_match_permutation_counts,
)
from qcp_objects.math_objects.multipoles import triangular_index


@pytest.mark.parametrize('rank,spherical,cartesian', [
    (0, 1, 1), (1, 3, 3), (2, 5, 6), (3, 7, 10), (4, 9, 15), (5, 11, 21),
])
def test_conversion_component_counts(rank, spherical, cartesian):
    for convert, count, output_count in [
        (convert_multipoles.spherical_to_cartesian, spherical, cartesian),
        (convert_multipoles.cartesian_to_spherical, cartesian, spherical),
    ]:
        assert convert(rank, np.zeros(count)).shape == (output_count,)
        for wrong in (count - 1, count + 1):
            with pytest.raises(ValueError, match=f'Rank {rank} requires {count}'):
                convert(rank, np.zeros(wrong))


def test_mom_reader_rejects_extra_components(tmp_path):
    path = tmp_path / 'extra.mom'
    path.write_text('H001 0 0 0 Type H Rank 1\n 0 1 2 3 4\n\n', encoding='utf-8')
    with pytest.raises(ValueError, match='expected 4 spherical components through rank 1, got 5'):
        DistributedMultipoleMoments(path)


@pytest.mark.parametrize('ending', ['', '\n', '\n\n'])
def test_gdma_last_site_without_separator(tmp_path, ending):
    # A complete site is readable even when its last number is at EOF.
    path = tmp_path / 'DMA_Z0_L5.mom'
    path.write_text('! dma\n\nH_01 0 0 -1 Rank 0\n 0.1\n\nH_02 0 0 1 Rank 0\n -0.1' + ending)
    moments = DistributedMultipoleMoments(path)
    np.testing.assert_array_equal(moments.atom_coordinates, [[0, 0, -1], [0, 0, 1]])
    np.testing.assert_allclose([site['mon'][0] for site in moments.spherical_moments], [0.1, -0.1])


@pytest.mark.parametrize('content, reason', [
    ('', 'Empty MOM file'),
    ('! dma\n! Basis: sto-3g\n', 'No site records found'),
    ('! dma\n\nbroken row\n', 'Expected a site with Rank on line 3'),
    ('H_01 0 0 1 Rank 5\n 0.1', 'expected 36 spherical components through rank 5, got 1'),
    ('H_01 0 0 1 Rank 5\n', 'No line for moments'),
])
def test_mom_error_includes_source_and_reason(tmp_path, content, reason):
    path = tmp_path / 'DMA_Z0_L5.mom'
    path.write_text(content)
    with pytest.raises(ValueError) as error:
        DistributedMultipoleMoments(path)
    assert str(path) in str(error.value)
    assert reason in str(error.value)


def test_linear_gdma_punch(tmp_path):
    # Axial GDMA stores just z and the m=0 component of each rank.
    path = tmp_path / 'linear.mom'
    path.write_text('H_01 1.4 Rank 5\n 0\n 1\n 2\n 3\n 4\n 5\n\n')
    moments = DistributedMultipoleMoments(path)
    np.testing.assert_allclose(moments.atom_coordinates, [[0, 0, 1.4]])
    for rank, components in enumerate(moments.spherical_moments[0].values()):
        np.testing.assert_allclose(components, [rank] + [0] * (2 * rank))

    path.write_text('H_01 1.4 Rank 2\n 0\n 1\n\n')
    with pytest.raises(ValueError, match='expected 3 axial components'):
        DistributedMultipoleMoments(path)


def test_distributed_multipoles_convert_all_ranks():
    path = Path(__file__).resolve().parents[1] / 'data' / 'H2.mom'
    spherical = DistributedMultipoleMoments(path)
    assert spherical._cartesian_moments is None

    cartesian = DistributedMultipoleMoments(
        atom_types=spherical.atom_types,
        atom_coordinates=spherical.atom_coordinates,
        cartesian_moments=spherical.cartesian_moments,
    )
    assert cartesian.ranks_list == [[0, 1, 2, 3, 4]] * 2
    assert cartesian._spherical_moments is None
    assert [len(site) for site in spherical.get_moments] == [35, 35]

    for expected, actual in zip(spherical.spherical_moments, cartesian.spherical_moments):
        for tag in expected:
            np.testing.assert_allclose(actual[tag], expected[tag], atol=1e-12)


@pytest.mark.parametrize('sites', [
    [{'qad': [0] * 6}],
    [{'mon': [0], 'qad': [0] * 6}],
    [{'mon': [0]}, {'mon': [0], 'dip': [0] * 3, 'qad': [0] * 6}],
])
def test_max_rank_returns_highest_rank_at_any_site(sites):
    moments = DistributedMultipoleMoments(
        atom_types=['H'] * len(sites),
        atom_coordinates=[[i, 0, 0] for i in range(len(sites))],
        cartesian_moments=sites,
    )
    assert moments.max_rank == 2


def test_distributed_multipoles_preserve_cartesian_trace_in_json(tmp_path):
    trace = [1, 0, 1, 0, 0, 1]
    cartesian = DistributedMultipoleMoments(
        atom_types=['H'],
        atom_coordinates=[[0, 0, 0]],
        cartesian_moments=[{'qad': trace}],
    )
    np.testing.assert_allclose(cartesian.spherical_moments[0]['qad'], 0, atol=1e-12)

    path = tmp_path / 'moments.json'
    path.write_text(cartesian.model_dump_json(), encoding='utf-8')
    restored = DistributedMultipoleMoments(path)
    np.testing.assert_array_equal(restored.cartesian_moments[0]['qad'], trace)


def test_lower_triangle_matches_molecular_indices():
    assert DEFAULT_ORDERING is CartesianComponentOrder.LOWER_TRIANGULAR
    for rank in range(1, 6):
        for index, label in enumerate(DEFAULT_ORDERING.labels(rank)):
            assert index == triangular_index(*['xyz'.index(axis) for axis in reversed(label)])


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_cartesian_monomials(order):
    x = np.array([[0, -2], [2, 3]])
    y = np.array([[3, 5], [-3, 0]])
    z = np.array([[7, -7], [5, 2]])
    for rank in range(6):
        functions = cartesian_monomials(rank, order)
        labels = order.labels(rank)
        assert isinstance(functions, tuple) and len(functions) == len(labels)
        for label, evaluate in zip(labels, functions):
            expected = x ** label.count('x') * y ** label.count('y') * z ** label.count('z')
            np.testing.assert_array_equal(evaluate(x, y, z), expected)


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_ordered_cartesian_conversion_and_json(order, tmp_path):
    raw = convert_multipoles.get_mat_sph_to_crt_stone(ordering=CartesianComponentOrder.STONE)
    matrices = convert_multipoles.get_mat_spherical_to_crt_stone(ordering=order.value)
    for rank, basis in enumerate(raw):
        source = CartesianComponentOrder.STONE.labels(rank)
        indices = [source.index(label) for label in order.labels(rank)]
        sphere = np.eye(2 * rank + 1)
        cart = convert_multipoles.spherical_to_cartesian(rank, sphere, ordering=order)
        np.testing.assert_allclose(cart, basis[indices])
        np.testing.assert_array_equal(matrices[rank], basis[indices])
        np.testing.assert_allclose(convert_multipoles.cartesian_to_spherical(rank, cart, ordering=order),
                                   sphere, atol=1e-14)
    values = [float(label == 'zz') for label in order.labels(2)]
    model = DistributedMultipoleMoments(atom_types=['H'], atom_coordinates=[[0, 0, 0]],
                                        cartesian_moments=[{'qad': values}], ordering=order.value)
    path = tmp_path / 'ordered.json'
    path.write_text(model.model_dump_json(), encoding='utf-8')
    restored = DistributedMultipoleMoments(path)
    assert restored.ordering == order
    np.testing.assert_allclose(restored.spherical_moments[0]['qad'], [2/3, 0, 0, 0, 0], atol=1e-14)


def test_dipole_packing_matches_stone_gdma_table():
    # Q10 = mu_z, Q11c = mu_x, Q11s = mu_y.
    spherical = [30, 10, 20]
    for order in CartesianComponentOrder:
        expected = [30, 10, 20] if order is CartesianComponentOrder.STONE else [10, 20, 30]
        packed = convert_multipoles.spherical_to_cartesian(1, spherical, ordering=order)
        np.testing.assert_array_equal(packed, expected)
        np.testing.assert_array_equal(convert_multipoles.cartesian_to_spherical(1, expected, ordering=order),
                                      spherical)


def test_commute_cartesian_matrix_columns():
    values = np.arange(12).reshape(2, 6)
    lower = commute_cartesian_components(values, 2, axis=1, source='stone')
    np.testing.assert_array_equal(lower, values[:, [0, 3, 1, 4, 5, 2]])
    original = commute_cartesian_components(lower, 2, axis=1, source='lower_triangular',
                                            target='stone')
    np.testing.assert_array_equal(original, values)


def test_distributed_cartesian_export(tmp_path):
    model = DistributedMultipoleMoments(
        atom_types=['H', 8], atom_coordinates=[[0, 0, 0], [1, 0, 0]],
        length_units='ANGSTROM',
        cartesian_moments=[{'dip': [1, 2, 3]}, {'qad': [-0.5, 0, -0.5, 0, 0, 1]}],
    )
    path = tmp_path / 'distributed.mom'
    assert model.write_orient_moment_file(path) == path
    restored = DistributedMultipoleMoments(path)
    assert restored.atom_types == ['H', 'O']
    np.testing.assert_allclose(restored.atom_coordinates[1], [1.889726, 0, 0], atol=1e-6)
    np.testing.assert_array_equal(restored.spherical_moments[0]['dip'], [3, 1, 2])
    np.testing.assert_array_equal(restored.spherical_moments[1]['qad'], [1, 0, 0, 0, 0])


def test_molecular_quadrupole_export(tmp_path):
    spherical = [0] * 4 + [1, 0, 0, 0, 0] + [0] * 16
    cartesian = [0] * 4 + [-0.5, 0, -0.5, 0, 0, 1] + [0] * 25
    for representation, values in [('C', cartesian), ('S', spherical)]:
        moments = MolecularMultipoleMoments(
            ranks=list(range(5)), tensor_elements=values, representation=representation,
            symmetrized=True, expansion_center=(1, 2, 3),
        )
        path = tmp_path / f'{representation}.mom'
        moments.write_orient_moment_file(output_file=path)
        assert 'Q00 =' not in path.read_text()
        restored = DistributedMultipoleMoments(path)
        np.testing.assert_allclose(restored.spherical_moments[0]['qad'], [1, 0, 0, 0, 0])
        np.testing.assert_array_equal(restored.atom_coordinates, [[1, 2, 3]])


def test_missing_intermediate_rank_uses_labeled_syntax(tmp_path):
    moments = MolecularMultipoleMoments(
        ranks=[0, 2], tensor_elements=[-0.5, 1, 2, 3, 4, 5], representation='S',
        symmetrized=True, expansion_center=(0, 0, 0),
    )
    path = tmp_path / 'sparse.mom'
    with pytest.warns(UserWarning, match=r'intermediate ranks \[1\]'):
        moments.write_orient_moment_file(output_file=path)
    text = path.read_text()
    assert 'Q00 = -0.500000' in text
    assert 'Q22s = 5.000000' in text
    assert 'Q1' not in text
    assert text.endswith('\n\n')
    site = DistributedMultipoleMoments(path).spherical_moments[0]
    np.testing.assert_array_equal(site['mon'], [-0.5])
    np.testing.assert_array_equal(site['dip'], [0, 0, 0])
    np.testing.assert_array_equal(site['qad'], [1, 2, 3, 4, 5])


def test_omitted_monopole_uses_labeled_cartesian_dipole(tmp_path):
    moments = MolecularMultipoleMoments(
        ranks=[1], tensor_elements=[1, 2, 3], representation='C',
        symmetrized=True, expansion_center=(0, 0, 0),
    )
    path = tmp_path / 'dipole.mom'
    moments.write_orient_moment_file(output_file=path)
    text = path.read_text()
    assert 'Q00' not in text
    assert 'Q10 = 3.000000' in text
    site = DistributedMultipoleMoments(path).spherical_moments[0]
    np.testing.assert_array_equal(site['mon'], [0])
    np.testing.assert_array_equal(site['dip'], [3, 1, 2])


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_molecular_packing_and_mixed_export(order, tmp_path):
    # yx is the same symmetric component as xy. The diagonal terms sum to zero.
    values = {'0': 8, 'xx': -3, 'yy': 1, 'zz': 2, 'yx': 4, 'xz': 5, 'yz': 6}
    molecule = MolecularMultipoleMoments(values, ordering=order, expansion_center=(1, 2, 3))
    labels = order.labels(2)
    packed = [values['yx' if label == 'xy' else label] for label in labels]
    assert molecule.tensor_elements == [8, *packed]
    mixed = MolecularMultipoleMoments(ranks=[0, 1, 2], representation=['C', 'S', 'C'],
                                      tensor_elements=[8, 9, 10, 11, *packed], symmetrized=True,
                                      ordering=order, expansion_center=(1, 2, 3))
    path = mixed.write_orient_moment_file(output_file=tmp_path / 'mixed.mom')
    restored = DistributedMultipoleMoments(path, ordering=order)
    np.testing.assert_allclose(restored.cartesian_moments[0]['qad'], packed, atol=1e-6)
    np.testing.assert_array_equal(restored.spherical_moments[0]['dip'], [9, 10, 11])


@pytest.mark.parametrize('order', list(CartesianComponentOrder))
def test_polarizability_uses_both_ordered_axes(order):
    from qcp_objects.crude_objects.polarizabilities.polarisability_base import polarizability_tensor

    labels = ('xx', 'xy', 'xz', 'yy', 'yz', 'zz')
    values = {f'{row}@{col}': 10 * i + j for i, row in enumerate(labels)
              for j, col in enumerate(labels)}
    values.update({'0@0': 7, 'yx@zx': values['xy@xz']})
    tensor = polarizability_tensor(values, ordering=order)
    ordered = ('0', *order.labels(2))
    expected = np.array([[values.get(f'{row}@{col}', 0) for col in ordered] for row in ordered],
                        dtype=float)
    np.testing.assert_array_equal(tensor.matrix, expected)
    diagonal = [ordered.index(label) for label in ('xx', 'yy', 'zz')]
    expected[diagonal] -= expected[diagonal].mean(axis=0)
    np.testing.assert_allclose(tensor.make_traceless().matrix, expected)


@pytest.mark.parametrize('pairwise', [False, True])
def test_cartesian_pol_file_keeps_input_order(tmp_path, pairwise):
    from qcp_objects.file_readers.polarisabilities import read_isapol_pol_file

    if pairwise:
        header = 'POL SITE-INDICES 1 2 SITE-NAMES H O RANK 2 : 2 BY 2 : 2'
        end = 'END'
    else:
        header = 'ALPHA H SITE-NAMES H H RANK 2 TO 2'
        end = 'ENDFILE'
    path = tmp_path / 'site.pol'
    path.write_text(f'{header} CARTSPHER C FREQ2 0\n' + ' '.join(map(str, range(36))) + f'\n{end}\n')
    order = CartesianComponentOrder.STONE
    collection = read_isapol_pol_file(str(path)).read_file(ordering=order)
    if pairwise:
        assert collection.site_indices == [(0, 1)]
    else:
        assert collection.site_tags == ['H']
    tensor, = collection.filter_freqsq(0).split_to_centers()
    assert tensor.ordering == order
    assert tensor.induced_representation == tensor.field_representation == 'C'
    np.testing.assert_array_equal(tensor.matrix, np.arange(36).reshape(6, 6))

    from qcp_objects.objects.properties import Localized_Distributed_Polarizabilities, Pairwise_Polarizabilities

    model = Pairwise_Polarizabilities if pairwise else Localized_Distributed_Polarizabilities
    site, = model(str(path), ordering=order).split_to_centers()
    assert site == tensor


def test_collection_preserves_mixed_orders_and_sizes():
    from qcp_objects.crude_objects.polarizabilities.polarisability_base import polarizability_tensor
    from qcp_objects.objects.properties import Pairwise_Polarizabilities

    a = polarizability_tensor({'xz@xx': 17}, ordering='upper_triangular')
    b = polarizability_tensor({'0@0': 3}, ordering='stone')
    tensors = Pairwise_Polarizabilities.from_list([a, b], site_indices=[(0, 0), (1, 2)], freq2=[0, 1])
    assert tensors.split_to_centers() == [a, b]
    subset = tensors.filter_freq2(1)
    assert subset.freq2 == [1] and subset.site_indices == [(1, 2)]
    assert subset.split_to_centers() == [b]


@pytest.mark.parametrize('method', ['BS-ISA', 'GDMA', 'ISA', 'LISA', 'GISA', 'MBIS', 'unspecified'])
def test_df_type_mom_header(tmp_path, method):
    path = tmp_path / 'method.mom'
    moments = DistributedMultipoleMoments(atom_types=['H'], atom_coordinates=[[0, 0, 0]], spherical_moments=[{'mon': [0]}])
    moments.write_orient_moment_file(path, df_type=method)
    header = path.read_text().splitlines()
    assert header[0] == f'! Multipole moments for {path}'
    assert [line for line in header if line.startswith('! Based on DF-type:')] == (
        [f'! Based on DF-type: {method}'] if method in ('BS-ISA', 'GDMA') else []
    )
    assert 'fixed-point' not in path.read_text()


@pytest.mark.parametrize('places', [8, 10])
def test_fixed_decimal_mom_round_trip(tmp_path, places):
    source = Path(__file__).resolve().parents[1] / 'data' / 'water_gdma_rank5.mom'
    moments = DistributedMultipoleMoments(source)
    path = moments.write_orient_moment_file(tmp_path / 'fixed.mom', decimal_places=places)
    restored = DistributedMultipoleMoments(path)
    comments, *blocks = path.read_text().strip().split('\n\n')
    assert f'fixed-point notation with {places} decimal places (e.g. {0.00001234:.{places}f})' in comments
    tolerance = 0.501 * 10 ** -places
    assert len(blocks) == len(moments.atom_types)
    for i, block in enumerate(blocks):
        header, *rows = block.splitlines()
        assert header.split()[1:4] == [f'{value:.{places}f}' for value in moments.atom_coordinates[i]]
        assert len(rows) == 6
        for rank, row in enumerate(rows):
            tag = moments.tag_to_rank[rank]
            values = moments.spherical_moments[i][tag]
            assert row.split() == [f'{value:.{places}f}' for value in values]
            np.testing.assert_allclose(restored.spherical_moments[i][tag], values, atol=tolerance, rtol=0)
    np.testing.assert_allclose(restored.atom_coordinates, moments.atom_coordinates, atol=tolerance, rtol=0)


def test_distinct_coordinate_precision_aligns_decimal_columns(tmp_path):
    model = DistributedMultipoleMoments(
        atom_types=['H', 'Cl'], atom_coordinates=[[0.0000123456, -123.25, 0], [1, 2, 3]],
        spherical_moments=[{'mon': [0], 'dip': [-99.999999999, 0, 2.5]}, {'dip': [1, 2, 3]}],
    )
    path = model.write_orient_moment_file(tmp_path / 'aligned.mom', decimal_places=8, coordinate_decimal_places=10)
    comments, first, second = path.read_text().strip().split('\n\n')
    assert '10 decimal places' in comments and '8 decimal places' in comments
    header, monopole, dipole = first.splitlines()
    second_header, *labeled = second.splitlines()
    assert header.split()[1:4] == ['0.0000123456', '-123.2500000000', '0.0000000000']
    assert dipole.split() == ['-100.00000000', '0.00000000', '2.50000000']
    columns = [i for i, char in enumerate(header) if char == '.']
    for line in (monopole, dipole, second_header, *labeled):
        actual = [i for i, char in enumerate(line) if char == '.']
        assert actual == columns[:len(actual)]
    restored = DistributedMultipoleMoments(path)
    np.testing.assert_array_equal(restored.atom_coordinates, model.atom_coordinates)
    for original, parsed in zip(model.spherical_moments, restored.spherical_moments):
        for tag in original:
            np.testing.assert_allclose(parsed[tag], original[tag], rtol=0, atol=5e-9)


def test_gdma_rank_five_round_trip(tmp_path):
    path = Path(__file__).resolve().parents[1] / 'data' / 'water_gdma_rank5.mom'
    # Read the reference numbers independently of the MOM parser and its rank tags.
    blocks = path.read_text().strip().split('\n\n')[1:]
    expected = np.array([[float(token) for line in block.splitlines()[1:] for token in line.split()]
                         for block in blocks])
    assert expected.shape == (3, 36)
    moments = DistributedMultipoleMoments(path)
    assert moments.atom_types == ['O', 'H', 'H']
    assert moments.ranks_list == [list(range(6))] * 3
    assert all(np.any(site['32p']) for site in moments.spherical_moments)
    output = tmp_path / 'roundtrip.mom'
    moments.write_orient_moment_file(output)
    json_path = tmp_path / 'moments.json'
    json_path.write_text(moments.model_dump_json())
    for model in (moments, DistributedMultipoleMoments(output), DistributedMultipoleMoments(json_path)):
        np.testing.assert_array_equal(model.to_dict()['moments'], expected)
        np.testing.assert_array_equal(model.atom_coordinates, moments.atom_coordinates)


def test_labeled_molecular_rank_five_export(tmp_path):
    components = np.arange(1, 12) * np.pi
    molecule = MolecularMultipoleMoments(ranks=[5], representation='S', tensor_elements=components,
                                        symmetrized=True, expansion_center=(0, 0, 0))
    path = tmp_path / 'labeled.mom'
    with pytest.warns(UserWarning, match='omitted intermediate ranks'):
        molecule.write_orient_moment_file(output_file=path)
    assert 'Q55s =' in path.read_text()
    np.testing.assert_array_equal(DistributedMultipoleMoments(path).spherical_moments[0]['32p'], components)
