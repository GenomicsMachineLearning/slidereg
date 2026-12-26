"""segment_tissues: synthetic morphology TIFFs with known tissue pieces."""
import json

import numpy as np
import pytest
import shapely
import tifffile
from scipy.ndimage import gaussian_filter
from shapely.geometry import box, shape

pytest.importorskip("rasterio")

from slidereg import edit_tissues, segment_tissues                                # noqa: E402

PX = 1.0                            # um per full-resolution pixel
SHAPE = (1600, 2000)


def _image(rects, shape=SHAPE, bg=20.0, level=600.0, seed=0):
    """Nuclei-like texture inside ``rects`` (x0, y0, x1, y1), blurred background elsewhere."""
    rng = np.random.default_rng(seed)
    tex = gaussian_filter(rng.random(shape).astype(np.float32), 3)
    tex = 0.6 + 0.8 * (tex - tex.min()) / (tex.max() - tex.min())
    m = np.zeros(shape, np.float32)
    for x0, y0, x1, y1 in rects:
        m[y0:y1, x0:x1] = 1
    return (bg + rng.normal(0, 2, shape) + level * tex * gaussian_filter(m, 1)).clip(1).astype(np.uint16)


def _write(path, a, axes="YX", px=PX, levels=3):
    meta = {"axes": axes}
    if px:
        meta.update(PhysicalSizeX=px, PhysicalSizeY=px)
    with tifffile.TiffWriter(path, ome=True) as tw:
        tw.write(a, metadata=meta, subifds=levels - 1, tile=(256, 256), photometric="minisblack")
        for i in range(1, levels):
            tw.write(a[..., ::2 ** i, ::2 ** i], subfiletype=1, tile=(256, 256), photometric="minisblack")
    return path


def _run(tmp_path, rects, **kw):
    tif = _write(tmp_path / "m.ome.tif", _image(rects))
    return _check(segment_tissues(tif, tmp_path / "tissues.geojson", workers=2, **kw), tmp_path, rects)


def _check(fc, tmp_path, rects=(), shape0=SHAPE):
    """Checks of every output, made independently on the written file. Returns {piece: (geometry, review)}."""
    assert json.loads((tmp_path / "tissues.geojson").read_text()) == fc and fc["type"] == "FeatureCollection"
    feats = fc["features"]
    geoms = [shape(f["geometry"]) for f in feats]
    assert len({f["id"] for f in feats}) == len(feats)
    for f, g in zip(feats, geoms):
        ring = f["geometry"]["coordinates"]
        assert f["geometry"]["type"] == "Polygon" and len(ring) == 1 and ring[0][0] == ring[0][-1]
        assert g.is_valid and g.area > 0 and f["properties"]["objectType"] == "annotation"
    for i, a in enumerate(geoms):
        assert all(a.intersection(b).area == 0 for b in geoms[i + 1:])
    x0, y0, x1, y1 = shapely.total_bounds(geoms)
    assert x0 >= 0 and y0 >= 0 and x1 <= shape0[1] and y1 <= shape0[0]
    if rects:                                                              # the tissue itself is covered
        assert shapely.union_all([box(*r) for r in rects]).difference(shapely.union_all(geoms)).area == 0
    out = {}
    for f, g in zip(feats, geoms):
        n, r = f["properties"]["classification"]["name"], f["properties"]["review"]
        out[n] = (g if n not in out else out[n][0].union(g), r)
    assert list(out) == [f"{i:03d}" for i in range(1, len(out) + 1)]
    return out


def test_isolated_pieces_are_numbered_and_get_the_margin(tmp_path):
    rects = [(1200, 200, 1600, 600), (200, 200, 700, 600), (300, 1000, 1500, 1400)]
    out = _run(tmp_path, rects, min_area_um2=20_000)
    assert len(out) == 3 and not any(r for _, r in out.values())
    assert out["003"][0].centroid.x == pytest.approx(900, abs=10)
    left = [min(g.bounds[0] for g, _ in out.values()), out["003"][0].bounds[1]]
    assert left[0] == pytest.approx(200 - 20, abs=16) and left[1] == pytest.approx(1000 - 20, abs=16)
    assert left[0] < 190 and left[1] < 990                                 # there is a margin
    assert [p.name for p in tmp_path.iterdir() if p.suffix != ".tif"] == ["tissues.geojson"]


def test_narrow_gap_splits_and_shares_the_edge(tmp_path):
    rects = [(300, 200, 1500, 700), (300, 725, 1500, 1200)]                # 25 um gap: the margins meet in it
    out = _run(tmp_path, rects)
    assert len(out) == 2 and not any(r for _, r in out.values())
    a, b = out["001"][0], out["002"][0]
    assert a.intersection(b).length > 1000 and a.intersection(b).area == 0
    assert a.covers(box(*rects[0]).buffer(-3)) and b.covers(box(*rects[1]).buffer(-3))


def test_touching_tissue_stays_together_for_review(tmp_path):
    rects = [(200, 200, 900, 800), (900, 600, 1600, 1200)]                 # joined along 200 of 600 um
    out = _run(tmp_path, rects)
    assert len(out) == 1 and out["001"][1] is True


def test_corner_contact_is_split(tmp_path):
    rects = [(200, 200, 900, 800), (900, 740, 1600, 1340)]                 # joined along 60 of 600 um
    out = _run(tmp_path, rects)
    assert len(out) == 2 and out["001"][0].intersection(out["002"][0]).area == 0


def test_small_bridge_across_a_long_gap_is_a_seam(tmp_path):
    out = _run(tmp_path, [(200, 200, 1700, 700), (200, 730, 1700, 1300), (900, 700, 925, 730)])
    assert len(out) == 2


def test_fragment_next_to_a_piece_belongs_to_it(tmp_path):
    rects = [(300, 300, 1300, 1000), (1315, 500, 1515, 700)]               # 0.04 mm2, 15 um away
    out = _run(tmp_path, rects)
    assert len(out) == 1


def test_detached_fragments_get_ids_above_the_minimum_area(tmp_path):
    rects = [(300, 500, 1300, 1200), (1500, 300, 1700, 500), (500, 200, 700, 400)]
    tif = _write(tmp_path / "m.ome.tif", _image(rects + [(1700, 1400, 1730, 1430)]))
    assert len(_check(segment_tissues(tif, tmp_path / "tissues.geojson"), tmp_path)) == 1        # 0.04 mm2 each
    out = _check(segment_tissues(tif, tmp_path / "tissues.geojson", min_area_um2=20_000), tmp_path, rects)
    assert len(out) == 3
    assert out["001"][0].centroid.x < 700 and out["002"][0].centroid.x > 1400


def test_join_drops_chained_fragments_and_their_review_flags():
    from slidereg.tissue.segment import _join

    lab = np.repeat(np.array([[1, 0, 2, 3, 0, 4, 5]], np.int32), 100, 0).repeat(100, 1)          # 0.01 mm2 each at 1 um
    lab[:, :100] = 1
    contacts = {(2, 3): (0.0, 0.0, 100.0), (4, 5): (0.5, 0.5, 50.0)}
    out, review = _join(lab, contacts, 1.0, 15_000)                        # 2+3 and 4+5 reach it, 1 does not
    assert set(np.unique(out)) == {0, 2, 4} and review <= {2, 4}
    out, review = _join(lab, contacts, 1.0, 50_000)
    assert not out.any() and not review


def test_tissue_at_the_image_edge(tmp_path):
    shape0 = (1603, 2001)                                                  # not a multiple of the level factor
    rects = [(0, 0, 500, 600), (1500, 1100, 2001, 1603)]
    tif = _write(tmp_path / "m.ome.tif", _image(rects, shape0))
    out = _check(segment_tissues(tif, tmp_path / "tissues.geojson"), tmp_path, rects, shape0)
    assert len(out) == 2 and not any(r for _, r in out.values())
    assert out["001"][0].bounds[:2] == (0, 0) and out["002"][0].bounds[2:] == (2001, 1603)


def test_ring_around_another_piece_is_partitioned(tmp_path):
    ring = [(200, 200, 1500, 400), (200, 1200, 1500, 1400), (200, 200, 400, 1400), (1300, 200, 1500, 1400)]
    rects = ring + [(700, 650, 1000, 950)]
    fc_out = _run(tmp_path, rects, min_area_um2=20_000)
    assert len(fc_out) == 2
    fc = json.loads((tmp_path / "tissues.geojson").read_text())
    names = [f["properties"]["classification"]["name"] for f in fc["features"]]
    assert names.count("001") >= 2 and names.count("002") == 1


def test_small_internal_gap_is_filled(tmp_path):
    a = _image([(300, 300, 1500, 1300)])
    a[700:800, 800:900] = 20
    out = _check(segment_tissues(_write(tmp_path / "m.ome.tif", a), tmp_path / "tissues.geojson"), tmp_path)
    assert len(out) == 1 and out["001"][0].contains(box(800, 700, 900, 800))


def test_z_stack_is_projected(tmp_path):
    one, two = [(200, 200, 700, 700)], [(1100, 800, 1700, 1300)]
    z = np.stack([_image(one), _image(two, seed=1), _image([], seed=2)])
    tif = _write(tmp_path / "z.ome.tif", z, axes="ZYX")
    assert len(_check(segment_tissues(tif, tmp_path / "tissues.geojson"), tmp_path, one + two)) == 2


def test_no_pixel_size_uses_two_working_pixels(tmp_path, caplog, monkeypatch):
    from slidereg.tissue import segment

    margin, expand = [], segment._expand
    monkeypatch.setattr(segment, "_expand", lambda lab, r_px, n: margin.append(r_px) or expand(lab, r_px, n))
    rects = [(400, 400, 1200, 1200)]
    tif = tmp_path / "plain.tif"
    tifffile.imwrite(tif, _image(rects))
    out = _check(segment_tissues(tif, tmp_path / "tissues.geojson", min_area_um2=1000), tmp_path, rects)
    assert "no pixel size" in caplog.text and len(out) == 1
    assert margin == [2.0]


def test_companion_files_are_not_opened(tmp_path):
    """Xenium channels are one file each, and the OME-XML of each names all of them."""
    files = [tmp_path / "ch0000_dapi.ome.tif", tmp_path / "ch0001_x.ome.tif"]
    xml = ('<?xml version="1.0"?><OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06"><Image ID="Image:0">'
           '<Pixels ID="Pixels:0" DimensionOrder="XYZCT" Type="uint16" SizeX="2000" SizeY="1600" SizeZ="1" SizeC="2" '
           'SizeT="1" PhysicalSizeX="1.0" PhysicalSizeY="1.0">'
           + "".join(f'<Channel ID="Channel:{i}" SamplesPerPixel="1"/>' for i in (0, 1))
           + "".join(f'<TiffData FirstC="{i}" IFD="0" PlaneCount="1"><UUID FileName="{f.name}">urn:uuid:{i}</UUID>'
                     '</TiffData>' for i, f in enumerate(files)) + "</Pixels></Image></OME>")
    one = [(200, 200, 700, 700)]
    tifffile.imwrite(files[0], _image(one), description=xml, metadata=None)
    tifffile.imwrite(files[1], _image([(1100, 800, 1700, 1300)]), description=xml, metadata=None)
    assert len(_check(segment_tissues(files[0], tmp_path / "tissues.geojson"), tmp_path, one)) == 1


def test_failed_simplification_reverts_to_pixel_edges(tmp_path, monkeypatch):
    monkeypatch.setattr(shapely, "coverage_simplify", lambda g, tol: shapely.buffer(g, -30))    # loses tissue
    assert len(_run(tmp_path, [(300, 200, 1500, 700), (300, 725, 1500, 1200)])) == 2


def test_blank_image_writes_nothing(tmp_path):
    tif = _write(tmp_path / "m.ome.tif", _image([]))
    with pytest.raises(ValueError, match="no contrast|no tissue"):
        segment_tissues(tif, tmp_path / "tissues.geojson")
    assert not (tmp_path / "tissues.geojson").exists()


# ---------------------------------------------------------------------------------------------- edit_tissues
THREE = [(200, 200, 800, 700), (800, 500, 1400, 1000), (1400, 800, 1900, 1300)]        # touch along 200 um each


@pytest.fixture
def slide(tmp_path):
    """Three touching rectangles that are one polygon, and two pieces apart from them."""
    rects = THREE + [(200, 1000, 700, 1550), (720, 1040, 1250, 1560)]
    tif = _write(tmp_path / "m.ome.tif", _image(rects))
    out = _check(segment_tissues(tif, tmp_path / "tissues.geojson"), tmp_path, rects)
    assert len(out) == 3
    return tif, tmp_path / "tissues.geojson", out


def _pieces(fc):
    out = {}
    for f in fc["features"]:
        g, n = shape(f["geometry"]), f["properties"]["classification"]["name"]
        assert g.is_valid and not g.interiors and f["properties"]["name"] == n
        out.setdefault(n, []).append((g, f["properties"]["review"]))
    gs = [g for v in out.values() for g, _ in v]
    assert all(a.intersection(b).area == 0 for i, a in enumerate(gs) for b in gs[i + 1:])
    assert len({f["id"] for f in fc["features"]}) == len(gs)
    return out


def test_split_into_n_tissues_cuts_at_the_contacts(slide, tmp_path):
    tif, src, before = slide
    fc = edit_tissues(src, tif, split={"001": 3}, workers=2)
    out = _pieces(fc)
    assert list(out) == ["001", "002", "003", "004", "005"]
    assert json.loads((tmp_path / "tissues_edited.geojson").read_text()) == fc
    for r in THREE:                                                        # one part per rectangle
        assert max(g.intersection(box(*r)).area / box(*r).area for v in out.values() for g, _ in v) > 0.95
    assert not any(r for v in out.values() for _, r in v)
    parts = [out[k][0][0] for k in ("001", "002", "003")]
    assert shapely.union_all(parts).equals(before["001"][0])               # nothing lost, nothing added
    assert out["004"][0][0].equals(before["002"][0]) and out["005"][0][0].equals(before["003"][0])


def test_merge_undoes_a_split(slide, tmp_path):
    tif, src, before = slide
    edit_tissues(src, tif, split={1: 2}, out=tmp_path / "a.geojson")
    out = _pieces(edit_tissues(tmp_path / "a.geojson", merge=[("1", 2)], out=tmp_path / "b.geojson"))
    assert len(out) == 3 and out["001"][0][0].equals(before["001"][0])


def test_merge_of_separate_polygons_and_back(slide, tmp_path):
    tif, src, before = slide
    out = _pieces(edit_tissues(src, merge=[("002", "001")], renumber=False, out=tmp_path / "a.geojson"))
    assert sorted(out) == ["002", "003"] and len(out["002"]) == 2          # apart: two polygons, one number
    out = _pieces(edit_tissues(tmp_path / "a.geojson", tif, split={"002": 2}, renumber=False,
                               out=tmp_path / "b.geojson"))
    assert sorted(out) == ["002-1", "002-2", "003"]
    assert out["002-1"][0][0].equals(before["001"][0])


def test_split_without_notches_is_flagged(tmp_path):
    tif = _write(tmp_path / "m.ome.tif", _image([(300, 300, 1700, 1000)]))
    segment_tissues(tif, tmp_path / "tissues.geojson")
    out = _pieces(edit_tissues(tmp_path / "tissues.geojson", tif, split={"001": 2}))
    assert len(out) == 2 and all(v[0][1] for v in out.values())


def test_merge_keeps_an_enclosed_piece(tmp_path):
    ring = [[[0, 0], [100, 0], [100, 40], [40, 40], [40, 60], [100, 60], [100, 100], [0, 100], [0, 0]],
            [[100, 0], [140, 0], [140, 100], [100, 100], [100, 60], [100, 40], [100, 0]],
            [[50, 45], [90, 45], [90, 55], [50, 55], [50, 45]]]
    feats = [{"type": "Feature", "id": str(i), "geometry": {"type": "Polygon", "coordinates": [r]},
              "properties": {"classification": {"name": f"{i:03d}"}, "review": False}} for i, r in enumerate(ring, 1)]
    src = tmp_path / "t.geojson"
    src.write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    out = _pieces(edit_tissues(src, merge=[("001", "002")]))
    assert len(out) == 2 and len(out["001"]) == 2
    src.write_text(json.dumps({"type": "FeatureCollection", "features": feats[:2]}))
    out = _pieces(edit_tissues(src, merge=[("001", "002")]))               # an empty hole is filled
    assert len(out["001"]) == 1 and out["001"][0][0].equals(box(0, 0, 140, 100))


@pytest.mark.parametrize("kw, message", [
    (dict(split={"009": 2}), "no such piece"), (dict(split={"001": 1}), "at least 2"), (dict(), "nothing to do"),
    (dict(merge=[("001",)]), "at least two"), (dict(split={"001": 2}, merge=[("001", "002")]), "more than once"),
    (dict(split={"001": 60}), "cannot be cut")])
def test_bad_edits_write_nothing(slide, tmp_path, kw, message):
    tif, src, _ = slide
    with pytest.raises(ValueError, match=message):
        edit_tissues(src, tif, **kw)
    assert not (tmp_path / "tissues_edited.geojson").exists()
