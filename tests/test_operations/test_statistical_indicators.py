import pytest

from qcp_objects.objects.grids import statistical_indicators


def test_percentiles_use_deviations_from_the_whole_surface_mean():
    # Whole-surface mean is 10, including the vertex exactly at the mean.
    stats = statistical_indicators([4, 8, 10, 11, 17])
    assert stats.mean == stats.abs == 10
    assert stats.p95_absd == pytest.approx(6.8)
    assert stats.absd_blw == stats.absd_abv == 4
    assert stats.rmsd_blw == pytest.approx(20 ** 0.5)
    assert stats.rmsd_abv == 5
    assert stats.p95_absd_blw == pytest.approx(5.8)
    assert stats.p95_absd_abv == pytest.approx(6.7)


def test_constant_surface_has_no_above_or_below_mean_vertices():
    stats = statistical_indicators([0.1, 0.1, 0.1])
    assert stats.p95_absd == 0
    assert stats.absd_blw is stats.rmsd_blw is stats.p95_absd_blw is None
    assert stats.absd_abv is stats.rmsd_abv is stats.p95_absd_abv is None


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
    assert stats["rmsd"] == pytest.approx(11 ** 0.5)
    assert stats["p95_absd"] == 11
    assert stats["absd_blw"] == 1
    assert stats["absd_abv"] == 11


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
    assert stats.rmsd == pytest.approx(12 ** 0.5)
    assert stats.absd_blw == 2 and stats.absd_abv == 6


def test_raw_and_centered_statistics_in_each_region():
    # The global weighted mean is 1; the middle vertex belongs to neither region.
    stats = statistical_indicators([-3, 1, 3], weights=[1, 1, 2]).model_dump()
    expected = dict(mean=1, min=-3, max=3, mind=-4, maxd=2, abs=2.5, rms=7**0.5, p95_abs=3,
                    absd=2, rmsd=6**0.5, p95_absd=4,
                    abs_blw=3, rms_blw=3, p95_abs_blw=3, absd_blw=4, rmsd_blw=4, p95_absd_blw=4,
                    abs_abv=3, rms_abv=3, p95_abs_abv=3, absd_abv=2, rmsd_abv=2, p95_absd_abv=2)
    assert stats == pytest.approx(expected)


def test_legacy_centered_rms_round_trip():
    old = dict(mean=3, min=0, max=10, abs=3, rms=4, rms_rel_avr=4, abs_rel_avr=2)
    restored = statistical_indicators(**old)
    assert restored.rms == 5 and restored.rmsd == 4
    assert restored.p95_abs is None
    assert statistical_indicators(**restored.model_dump()) == restored


def test_weighted_percentile_order_reuse(monkeypatch):
    import numpy as np

    # Include repeated magnitudes, unequal weights and a zero-area extremum.
    rng = np.random.default_rng(42)
    values = rng.integers(-40, 50, size=4097)
    weights = rng.random(len(values))
    values[0], weights[0] = 1000, 0
    original = np.argsort
    counts = []

    def counted(samples):
        counts.append(len(samples))
        return original(samples)

    monkeypatch.setattr(np, "argsort", counted)
    stats = statistical_indicators(values, weights)
    assert counts == [4096, 4096]
    assert stats.max == 1000

    # Independently sort each region, retaining the whole-surface mean.
    delta = values - stats.mean
    for suffix, mask in (("", weights > 0), ("_blw", delta < 0), ("_abv", delta > 0)):
        keep = mask & (weights > 0)
        for key, samples in (("p95_abs", values), ("p95_absd", delta)):
            distances = np.abs(samples[keep])
            order = original(distances)
            cumulative = np.cumsum(weights[keep][order])
            expected = distances[order[np.searchsorted(cumulative, 0.95 * cumulative[-1])]]
            assert getattr(stats, key + suffix) == expected
