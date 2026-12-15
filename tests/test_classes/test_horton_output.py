import json
from pathlib import Path

import numpy as np
import pytest
from ruamel.yaml import YAML

from qcp_objects.objects.isa import Stockholder_Partitioning
from qcp_objects.objects.properties import DistributedMultipoleMoments


@pytest.mark.parametrize('suffix', ['.yml', '.json'])
def test_native_weights_to_solution(tmp_path, suffix):
    weights = dict(method='LISA', coordinate_unit='bohr', numbers=[1, 1],
                   coordinates=[[0, 0, 0], [0, 0, 1]], converged=False,
                   bs_info_columns=['order', 'exponent', 'population'],
                   bs_info_0=[[2, 1, 0.75]], bs_info_1=[[1, 2, 1.25]], initial_coefficients=[[1], [1]])
    native = tmp_path / 'LISA_weights.yml'
    YAML().dump(weights, native)
    partition = Stockholder_Partitioning.from_horton_output(native)
    expected = 0.75 / np.pi**1.5 + 1.25 * np.exp(-2) / np.pi
    assert partition.promolecule([0, 0, 0]) == pytest.approx(expected)
    path = partition.write_solution(tmp_path / ('solution' + suffix))
    assert 'final_coefficients' in path.read_text()
    restored = Stockholder_Partitioning.from_file(path)
    assert restored._converged is False
    assert restored == partition
    assert restored.basis_expansions[0].initial_coefficients == [1]
    assert restored.promolecule([0, 0, 0]) == pytest.approx(expected)


def test_native_multipoles_to_orient(tmp_path):
    sites = [dict(element='H', coordinates=[0, 0, 1], spherical=[-0.25, 1, 2, 3])]
    moments = DistributedMultipoleMoments.from_horton_output(dict(sites=sites, lmax=1))
    restored = DistributedMultipoleMoments(moments.write_orient_moment_file(tmp_path / 'site.mom'))
    assert restored.atom_types == ['H']
    np.testing.assert_array_equal(restored.atom_coordinates, [[0, 0, 1]])
    np.testing.assert_array_equal(restored.spherical_moments[0]['dip'], [1, 2, 3])
    with pytest.raises(ValueError, match='components'):
        DistributedMultipoleMoments.from_horton_output(dict(sites=sites, lmax=0))


def test_existing_tabulated_solution(tmp_path):
    path = tmp_path / 'solution.json'
    grid = dict(radial_points=[0, 1], radial_weights=[1, 2], density=[0.5, 0.1])
    path.write_text(json.dumps(dict(representation='radial_grid', atom_types=['H'], centers=[[0, 0, 0]],
                                    basis_expansions=[grid], converged=True)))
    partition = Stockholder_Partitioning.from_file(path)
    assert partition.basis_expansions[0].density == [0.5, 0.1]
    assert Stockholder_Partitioning.from_file(partition.write_solution(tmp_path / 'solution.yml')) == partition


def test_legacy_json_to_portable_solution(tmp_path):
    source = Path(__file__).resolve().parents[1] / 'data' / 'H2_sol.json'
    partition = Stockholder_Partitioning.from_file(source)
    path = partition.write_solution(tmp_path / 'solution.yml')
    assert 'converged' not in YAML(typ='safe').load(path)
    assert Stockholder_Partitioning.from_file(path) == partition


def test_four_space_solution_yaml(tmp_path):
    source = Path(__file__).resolve().parents[1] / 'data' / 'H2_sol.json'
    partition = Stockholder_Partitioning.from_file(source)
    default = partition.write_solution(tmp_path / 'default.yml').read_text().splitlines()
    path = partition.write_solution(tmp_path / 'four.yml', indent=4)
    lines = path.read_text().splitlines()
    assert any(line.startswith('    - exponent_scales: [[') for line in lines)
    assert any(line.startswith('      final_coefficients: [') for line in lines)
    assert [line.lstrip() for line in lines] == [line.lstrip() for line in default]
    assert Stockholder_Partitioning.from_file(path) == partition
