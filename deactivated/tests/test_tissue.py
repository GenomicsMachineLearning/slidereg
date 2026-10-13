import json

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

import slidereg as sr
from slidereg import tissue

PX = 20.0                                        # um per pixel of the synthetic slides


def _slide(shapes, h=400, w=900, seed=0):
    """Dim noisy background, tissue = dim signal with bright nuclei, over the given (r0, r1, c0, c1) boxes."""
    rng = np.random.default_rng(seed)
    img = np.clip(1.0 + 0.15 * rng.standard_normal((h, w)), 0.5, None).astype(np.float32)   # background about 1
    tis = np.zeros((h, w), bool)
    for r0, r1, c0, c1 in shapes:
        tis[r0:r1, c0:c1] = True
    nuc = (rng.random((h, w)) > 0.97)
    dens = gaussian_filter(nuc.astype(np.float32), 1.5) * 25
    img[tis] = (rng.gamma(6.0, 4.0, (h, w)) + 30 * dens)[tis]            # tissue about 24, nuclei above
    return img


def _find(img, **kw):
    kw = dict(dict(smooth_um=40.0, min_speck_um2=20000.0), **kw)
    return tissue.find_tissue(img, pixel_size_um=PX, **kw)


def test_threshold_is_the_valley_between_background_and_tissue():
    img = _slide([(50, 350, 50, 850)])
    thr, info = tissue.background_threshold(img)
    assert info["method"] == "valley" and 1.5 < thr < 15.0


def test_separate_samples_become_separate_polygons_with_holes_filled():
    img = _slide([(40, 180, 40, 400), (40, 180, 500, 860), (230, 370, 40, 400)])
    img[100:120, 200:240] = 0.5                                           # a hole inside the first sample
    polys, d = _find(img, min_sample_um2=1e6)
    assert len(polys) == 3
    areas = sorted(g.area for g in polys)
    assert areas[0] == pytest.approx(140 * 360 * PX ** 2, rel=0.1)
    assert all(len(g.interiors) == 0 for g in polys)                      # holes filled
    assert [g.centroid.x for g in polys] == sorted(g.centroid.x for g in polys)


def test_two_samples_joined_by_a_thin_bridge_are_split():
    img = _slide([(60, 340, 40, 400), (60, 340, 500, 860), (190, 210, 400, 500)])   # bridge 20 px = 400 um
    polys, _ = _find(img, min_sample_um2=1e6, bridge_um=600.0, core_frac=0.0)
    assert len(polys) == 2
    polys, _ = _find(img, min_sample_um2=1e6, bridge_um=100.0, core_frac=0.0)   # a bridge wider than the setting stays
    assert len(polys) == 1


def test_a_small_fragment_is_merged_into_its_neighbour_or_dropped_when_isolated():
    img = _slide([(60, 340, 40, 400), (60, 340, 440, 860), (150, 190, 410, 430)])
    # the fragment (400 x 800 um) sits between two samples, 400 um from each: joins the nearest
    polys, d = _find(img, min_sample_um2=1e6, bridge_um=0.0, merge_gap_um=500.0)
    assert len(polys) == 2 and d["n_merged"] >= 1
    img2 = _slide([(60, 340, 40, 400), (200, 220, 700, 720)])             # a debris far from everything
    polys, d = _find(img2, min_sample_um2=1e6, min_speck_um2=1000.0)
    assert len(polys) == 1 and d["n_dropped"] == 1


def test_a_dim_seam_between_touching_samples_splits_them_but_an_internal_dark_line_does_not():
    img = _slide([(50, 350, 50, 850)])
    img[50:350, 440:460] *= 0.3                                                # dim (not dark) seam, full height
    polys, _ = _find(img, min_sample_um2=1e6, bridge_um=400.0)
    assert len(polys) == 2
    img = _slide([(50, 350, 50, 850)])
    img[200:204, 100:300] *= 0.4                                          # a short dark line inside one sample
    polys, _ = _find(img, min_sample_um2=1e6, bridge_um=400.0)
    assert len(polys) == 1


def test_geojson_roundtrip_in_xenium_pixels(tmp_path):
    img = _slide([(60, 340, 40, 400)])
    polys, _ = _find(img, min_sample_um2=1e6)
    out = tmp_path / "t.geojson"
    gj = sr.polygons_to_geojson(polys, out, px_um=0.2125)
    assert json.loads(out.read_text()) == gj
    from slidereg.geo import _shapes
    names, geoms = _shapes(gj, 0.2125)
    assert names == ["tissue_1"] and geoms[0].area == pytest.approx(polys[0].area, rel=1e-6)


def test_unknown_parameter_is_an_error():
    with pytest.raises(TypeError):
        tissue.find_tissue(np.ones((10, 10), np.float32), pixel_size_um=1.0, nonsense=1)


def test_first_valley_mode_puts_the_threshold_right_after_the_dark_mass():
    img = _slide([(50, 350, 50, 850)])
    img[img < 5] *= 0.3                                       # a dim halo/glow population above the dark mass
    t_first, i1 = tissue.background_threshold(img, mode="first")
    t_tissue, i2 = tissue.background_threshold(img, mode="tissue")
    assert i1["method"] == "first_valley" and t_first <= t_tissue


# ------------------------------------------------------------------ adaptive minimum size, split_sample

def test_auto_min_sample_is_a_fraction_of_the_median_clear_sample_and_never_below_the_floor():
    areas = np.array([0.05, 0.3, 4.0, 5.0, 6.0]) * 1e6
    assert tissue.auto_min_sample(areas, 2e5, 0.2) == pytest.approx(0.2 * 5.0e6)   # clear samples: 4, 5, 6
    assert tissue.auto_min_sample([1e5], 2e5, 0.2) == 2e5


def test_a_fragment_smaller_than_the_adaptive_limit_is_removed_and_an_explicit_option_overrides_it():
    img = _slide([(40, 360, 40, 400), (40, 360, 500, 860), (150, 170, 650, 700)][:2] + [(380, 395, 700, 760)])
    default, _ = _find(img)                                   # adaptive: 20% of ~4.6 mm2 -> the 0.5 mm2 piece goes
    assert len(default) == 2
    kept, _ = _find(img, min_sample_um2=1e5)                  # explicit limit below the piece
    assert len(kept) == 3


def _two_part_polygon():
    """One found polygon that really is two samples joined by a dim seam (the seam rule is off in find)."""
    img = _slide([(50, 350, 50, 850)])
    img[50:350, 440:460] *= 0.3
    polys, d = _find(img, min_sample_um2=1e6, core_frac=0.0, bridge_um=0.0)
    assert len(polys) == 1
    return img, polys, d


def test_split_sample_finds_the_dim_seam_and_returns_the_requested_number():
    img, polys, d = _two_part_polygon()
    new, info = tissue.split_sample(polys, 1, 2, d, smooth_um=40.0)
    assert len(new) == 2 and info["method"] == "split" and info["names"] == ["tissue_1_1", "tissue_1_2"]
    a, b = new
    assert a.centroid.x < b.centroid.x and a.intersection(b).area < 0.02 * a.area
    assert abs(a.area - b.area) < 0.2 * (a.area + b.area)                     # the seam is in the middle
    assert a.union(b).area == pytest.approx(polys[0].area, rel=0.1)


def test_split_sample_by_name_and_other_samples_are_kept():
    img = _slide([(40, 360, 40, 400), (40, 360, 500, 860), (40, 360, 940, 1300)], w=1400)
    img[40:360, 600:620] *= 0.3                               # a dim seam inside the second sample
    polys, d = _find(img, min_sample_um2=1e6, core_frac=0.0, bridge_um=0.0)
    assert len(polys) == 3
    new, info = tissue.split_sample(polys, "tissue_2", 2, d, names=["tissue_1", "tissue_2", "tissue_3"])
    assert len(new) == 4 and info["names"] == ["tissue_1", "tissue_2_1", "tissue_2_2", "tissue_3"]
    assert new[0].equals(polys[0]) and new[3].equals(polys[2])


def test_split_sample_into_three_uses_the_same_search_and_falls_back_to_a_compact_cut_without_a_seam():
    img = _slide([(50, 350, 50, 850)])
    polys, d = _find(img, min_sample_um2=1e6)
    assert len(polys) == 1                                    # one uniform sample: nothing to see
    new, info = tissue.split_sample(polys, 1, 3, d, smooth_um=40.0)
    assert info["method"] == "kmeans" and len(new) == 3
    areas = [g.area for g in new]
    assert max(areas) < 2.0 * min(areas) and sum(areas) == pytest.approx(polys[0].area, rel=0.1)
    assert all(new[i].intersection(new[j]).area < 0.02 * areas[i] for i in range(3) for j in range(i))


def test_split_sample_input_errors():
    img, polys, d = _two_part_polygon()
    with pytest.raises(ValueError):
        tissue.split_sample(polys, 1, 1, d)
    with pytest.raises(ValueError):
        tissue.split_sample(polys, 5, 2, d)
    with pytest.raises(ValueError):
        tissue.split_sample(polys, "nope", 2, d)
