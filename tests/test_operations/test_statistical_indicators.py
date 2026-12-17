import pytest

from qcp_objects.objects.grids import statistical_indicators


def test_percentiles_use_deviations_from_the_whole_surface_mean():
    # Whole-surface mean is 10, including the vertex exactly at the mean.
    stats = statistical_indicators([4, 8, 10, 11, 17])
    assert stats.mean == stats.abs == 10
    assert stats.p95_rel_mean == pytest.approx(6.8)
    assert stats.abs_blw_avr == stats.abs_abv_avr == 4
    assert stats.rmsd_below_mean == pytest.approx(20 ** 0.5)
    assert stats.rmsd_above_mean == 5
    assert stats.p95_abs_dev_below_mean == pytest.approx(5.8)
    assert stats.p95_abs_dev_above_mean == pytest.approx(6.7)


def test_constant_surface_has_no_above_or_below_mean_vertices():
    stats = statistical_indicators([0.1, 0.1, 0.1])
    assert stats.p95_rel_mean == 0
    assert stats.abs_blw_avr is stats.rmsd_below_mean is stats.p95_abs_dev_below_mean is None
    assert stats.abs_abv_avr is stats.rmsd_above_mean is stats.p95_abs_dev_above_mean is None


def test_triangles_weight_surface_statistics_by_area():
    from qcp_objects.objects.grids import TriangulatedSurface

    # The triangles have areas 1 and 3 and share the first two vertices.
    mesh = TriangulatedSurface(vertices=[[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, -3, 0]],
                                     faces=[[0, 1, 2], [1, 0, 3]], length_units="BOHR", iso_density_value=0.001)
    assert mesh.get_areas() == pytest.approx([1, 3])
    shares = [4/3, 4/3, 1/3, 1]
    assert mesh.vertix_area_part() == pytest.approx(shares)
    assert [mesh.vertix_area_part(i) for i in range(4)] == pytest.approx(shares)
    weights = mesh.get_weights()
    assert weights == pytest.approx([1/3, 1/3, 1/12, 1/4])
    assert weights.sum() == pytest.approx(1)
    payload = mesh.model_dump()
    assert payload["_weights"]["triangle_surfaces"] == pytest.approx(weights)

    # Read historical raw shares and emit normalized weights on the next write.
    payload["_weights"]["triangle_surfaces"] = shares
    assert TriangulatedSurface(payload).get_weights() == pytest.approx(weights)
    mapped = mesh.provide_scalars([0, 0, 12, 0], "kJ/mol")
    stats = mapped.gen_statistical_indicators()
    assert stats["mean"] == pytest.approx(1)
    assert stats["rms"] == pytest.approx(11 ** 0.5)
    assert stats["p95_rel_mean"] == 11
    assert stats["abs_blw_avr"] == 1
    assert stats["abs_abv_avr"] == 11


@pytest.mark.parametrize("weights", [[1], [-1, 2], [0, 0], [1, float("inf")]])
def test_invalid_statistical_weights(weights):
    with pytest.raises(ValueError, match="weights?|weight"):
        statistical_indicators([1, 2], weights=weights)


def test_explicit_mesh_weights_survive_compressed_round_trip(tmp_path):
    from qcp_global_utils.environment.file_handling import dump_content_to_file, load_json_or_yaml
    from qcp_objects.objects.grids import TriangulatedSurface

    geometry = dict(vertices=[[0, 0, 0], [2, 0, 0], [0, 1, 0]], faces=[[0, 1, 2]],
                    length_units="BOHR", weight_type="explicit")
    with pytest.raises(ValueError, match="Explicit weights"):
        TriangulatedSurface(**geometry)
    mesh = TriangulatedSurface(**geometry, weights=[1, 1, 4])
    path = str(tmp_path / "mesh.json.xz")
    dump_content_to_file(mesh.model_dump(), path)
    payload = load_json_or_yaml(path)
    assert payload["meta"]["iso_density_value"] is None
    assert payload["weight_type"] == "explicit" and payload["_weights"]["explicit"] == pytest.approx([1/6, 1/6, 4/6])
    restored = TriangulatedSurface(path)
    mapped = restored.provide_scalars([0, 0, 12], "kJ/mol")
    assert mapped.gen_statistical_indicators()["mean"] == 8


def test_zero_weight_extrema_are_reported_but_do_not_shift_mean_or_rms():
    stats = statistical_indicators(values=[-100, 0, 8, 100], weights=[0, 3, 1, 0])
    assert (stats.min, stats.max) == (-100, 100)
    assert stats.mean == 2
    assert stats.rms == pytest.approx(12 ** 0.5)
    assert stats.abs_blw_avr == 2 and stats.abs_abv_avr == 6
