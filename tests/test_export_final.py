import importlib.util

import numpy as np
import pytest

from slidereg.refine.relax import KIND, relax_window

# the SpatialData export needs the optional dependencies of the `final` extra
needs_final = pytest.mark.skipif(
    not all(importlib.util.find_spec(m) for m in ("spatialdata", "rasterio", "scanpy", "anndata", "h5py")),
    reason="needs the 'final' extra (spatialdata, rasterio, scanpy, anndata, h5py)")

A, B = 1_000_007, 1_000_011            # large label ids: never renumbered


def _two_cells():
    """Two 10 x 10 cells side by side (cols 2-11 = A, 12-21 = B), 3 x 3 nuclei in their centres."""
    S = np.zeros((14, 26), np.uint32)
    N = np.zeros_like(S)
    S[2:12, 2:12], S[2:12, 12:22] = A, B
    N[5:8, 5:8], N[5:8, 15:18] = A, B
    nuc = {A: (6.0, 6.0), B: (6.0, 16.0)}
    return S, N, nuc


def _moved(S, N, lab, dy, dx):
    """The translated masks of ``lab`` (integer shift), as relax_window expects them."""
    r, c = _crop = np.nonzero(S == lab)
    r0, c0 = r.min() + dy, c.min() + dx
    sl = (slice(r.min(), r.max() + 1), slice(c.min(), c.max() + 1))
    return r0, c0, S[sl] == lab, N[sl] == lab


def test_zero_shift_gives_stage2_exactly():
    S, N, nuc = _two_cells()
    out = relax_window(S, N, {B: _moved(S, N, B, 0, 0)}, nuc, {B: (0, 0)}, r_px=4)
    assert (out["F"] == S).all() and (out["FN"] == N).all() and not out["kind"].any()
    assert set(np.unique(out["F"])) == {0, A, B}


def test_overlap_split_by_depth_and_cells_keep_their_shape_elsewhere():
    S, N, nuc = _two_cells()
    out = relax_window(S, N, {B: _moved(S, N, B, 0, -4)}, nuc, {B: (0, -4)}, r_px=0)
    F = out["F"]
    # B claims cols 8-17; contested cols 8-11 are split at the middle of the overlap (interior rows: near the top and
    # bottom edges depth is limited by the row edge and the nucleus distance breaks the tie)
    assert (F[5:9, 8:10] == A).all() and (F[5:9, 10:12] == B).all()
    assert (F[2:12, 2:8] == A).all() and (F[2:12, 12:18] == B).all()     # single claims unchanged
    assert (F[2:12, 18:22] == 0).all()                                  # gap filling off: vacated stays empty
    assert (out["kind"][2:12, 8:12] == KIND["overlap"]).all()
    assert out["stats"]["won_overlap"][A] + out["stats"]["won_overlap"][B] == 40


def test_own_nucleus_is_protected():
    S, N, nuc = _two_cells()
    N[N == A] = 0
    N[5:8, 9:12] = A                                                    # A's nucleus at its right edge
    nuc[A] = (6.0, 10.0)
    out = relax_window(S, N, {B: _moved(S, N, B, 0, -3)}, nuc, {B: (0, -3)}, r_px=0)
    # by depth B would win col 11 (depth 3 vs 1), but it is A's nucleus
    assert (out["F"][5:8, 9:12] == A).all() and (out["FN"][5:8, 9:12] == A).all()
    assert (out["F"][3:5, 11] == B).all()                               # outside the nucleus depth decides
    assert (out["FN"][out["FN"] > 0] == out["F"][out["FN"] > 0]).all()


def test_gap_filled_only_within_radius_and_never_stage2_background():
    S, N, nuc = _two_cells()
    out = relax_window(S, N, {B: _moved(S, N, B, 0, 3)}, nuc, {B: (0, 3)}, r_px=2)
    F = out["F"]
    # B moved right by 3: cols 12-14 vacated by B; B never refills its own trailing edge, so A (col 11) takes the
    # pixels within 2 px (cols 12-13) and col 14 stays background
    assert (F[2:12, 12:14] == A).all() and (F[2:12, 14] == 0).all()
    assert (F[2:12, 22:25] == B).all()                                  # B's translated pixels
    assert (F[0:2] == 0).all() and (F[12:] == 0).all()                  # stage-2 background stays background
    assert (out["kind"][2:12, 12:14] == KIND["gap"]).all() and (out["kind"][2:12, 14] == KIND["vacated"]).all()


def test_gap_beyond_radius_stays_background():
    S, N, nuc = _two_cells()
    out = relax_window(S, N, {B: _moved(S, N, B, 0, 4)}, nuc, {B: (0, 4)}, r_px=1)
    F = out["F"]
    assert (F[2:12, 12] == A).all() and (F[2:12, 16] == B).all()
    assert (F[2:12, 13:16] == 0).all()
    assert (out["kind"][2:12, 13:16] == KIND["vacated"]).all()


def test_an_isolated_shifted_cell_moves_without_growing():
    S, N, nuc = _two_cells()
    S[S == A], N[N == A] = 0, 0
    nuc.pop(A)
    out = relax_window(S, N, {B: _moved(S, N, B, 0, 3)}, nuc, {B: (0, 3)}, r_px=4)
    assert (out["F"] == B).sum() == (S == B).sum() and (out["F"][2:12, 15:25] == B).all()


def test_split_neighbour_reverts_the_shifted_cell():
    # A is a thin bar; B shifted down would cut it in two pieces -> B reverts, A keeps its shape
    S = np.zeros((20, 20), np.uint32)
    N = np.zeros_like(S)
    S[8:10, 2:18] = A
    N[8:10, 2:4] = A
    S[1:7, 7:13] = B
    N[3:5, 9:11] = B
    nuc = {A: (8.5, 2.5), B: (3.5, 9.5)}
    out = relax_window(S, N, {B: _moved(S, N, B, 6, 0)}, nuc, {B: (6, 0)}, r_px=0)
    assert B in out["reverted"] and not out["unresolved"] and out["moved"] == set()
    assert (out["F"] == S).all() and (out["FN"] == N).all()


def test_shift_that_loses_its_own_nucleus_reverts():
    S, N, nuc = _two_cells()
    # B moved onto A's nucleus: its own nucleus pixels there are protected for A -> B's nucleus survives elsewhere,
    # so move far enough that every B nucleus pixel lands on A's nucleus
    out = relax_window(S, N, {B: _moved(S, N, B, 0, -10)}, nuc, {B: (0, -10)}, r_px=0)
    assert B in out["reverted"] and (out["F"] == S).all()


# ------------------------------------------------------------------------------------------- slide-level pieces
def _identity_ctx(S, N, shift_px, step=4, px=0.5):
    """Context of refine_cluster for an identity transform: canonical masks = stage-2 masks, same pixel size."""
    from slidereg.core.labels import LabelStats

    ny, nx = S.shape
    ii, jj = np.arange(0, ny + step, step), np.arange(0, nx + step, step)
    J, I = np.meshgrid(jj, ii)
    st, sn = LabelStats(int(S.max())), LabelStats(int(S.max()))
    st.add(LabelStats.tile(S, 0, 0))
    sn.add(LabelStats.tile(N, 0, 0))
    nrc = np.column_stack([sn.sr / np.maximum(sn.n_px, 1) - .5, sn.sc / np.maximum(sn.n_px, 1) - .5])
    nrc[sn.n_px == 0] = np.nan
    return dict(s2c=S, s2n=N, bbox=st.bbox(), step_px=step, xmap=(J + .5) * px, ymap=(I + .5) * px, mpx=px,
                canon_cell=S, canon_nuc=N, shift_px=shift_px, nuc_rc=nrc, r_px=2, max_iter=5), st


def _small_slide():
    S = np.zeros((40, 60), np.uint32)
    N = np.zeros_like(S)
    for k, c0 in enumerate(range(5, 50, 11)):                          # 5 cells in a row, touching neighbours
        S[10:22, c0:c0 + 11] = k + 1
        N[14:18, c0 + 4:c0 + 7] = k + 1
    return S, N


def test_cluster_with_zero_shift_changes_nothing_and_integer_shift_matches_relax_window():
    from slidereg.refine.clusters import build_clusters, refine_cluster

    S, N = _small_slide()
    ctx, st = _identity_ctx(S, N, {3: (0.0, 0.0)})
    cl = build_clusters(ctx["shift_px"], st.bbox(), S, S.shape, 4)
    assert len(cl) == 1 and cl[0]["shifted"] == [3] and {2, 3, 4} <= set(cl[0]["labels"])
    changed, rows = refine_cluster(cl[0], ctx)
    assert len(changed["row"]) == 0
    ctx, st = _identity_ctx(S, N, {3: (0.0, 3.0)})
    cl = build_clusters(ctx["shift_px"], st.bbox(), S, S.shape, 4)
    changed, rows = refine_cluster(cl[0], ctx)
    F = S.copy()
    F[changed["row"], changed["col"]] = changed["cell_final"]
    r0, r1, c0, c1 = cl[0]["window"]
    nuc = {k: (ctx["nuc_rc"][k, 0] - r0, ctx["nuc_rc"][k, 1] - c0) for k in range(1, 6)}
    ref = relax_window(S[r0:r1, c0:c1], N[r0:r1, c0:c1], {3: (10 - r0, 30 - c0, S[10:22, 27:38] == 3, N[10:22, 27:38] == 3)},
                       nuc, {3: (0, 3)}, 2)
    assert (F[r0:r1, c0:c1] == ref["F"]).all()
    assert {r["label_id"] for r in rows} >= {3, 4}


def test_two_clusters_far_apart_stay_separate():
    from slidereg.refine.clusters import build_clusters

    S, N = _small_slide()
    ctx, st = _identity_ctx(S, N, {1: (0.0, 1.0), 5: (0.0, -1.0)})
    cl = build_clusters(ctx["shift_px"], st.bbox(), S, S.shape, 2)
    assert sorted(len(c["shifted"]) for c in cl) == [1, 1]


@needs_final
def test_polygons_round_trip_to_the_mask():
    import zarr
    from rasterio import features

    from slidereg.core.labels import LabelStats
    from slidereg.export.polygons import polygons_from_labels

    S, _ = _small_slide()
    S[30:33, 5:8] = 2                                                 # cell 2 gets a second piece
    z = zarr.array(S, chunks=(16, 16))
    st = LabelStats(5)
    st.add(LabelStats.tile(S, 0, 0))
    g = polygons_from_labels(z, st.bbox(), st.n_px, [f"c{k}" for k in range(1, 6)], "final", tile=32, halo=64, workers=2)
    assert list(g.label_id) == [1, 2, 3, 4, 5] and list(g.cell_id) == ["c1", "c2", "c3", "c4", "c5"]
    assert g.loc[2, "n_parts"] == 2 and g.geometry[2].geom_type == "MultiPolygon"
    back = features.rasterize(zip(g.geometry, g.label_id), out_shape=S.shape, dtype="int32")
    assert (back == S).all()


def test_protein_aggregation_matches_brute_force():
    import zarr

    from slidereg.core.labels import LabelStats
    from slidereg.export.protein import aggregate_protein

    S, N = _small_slide()
    rng = np.random.default_rng(0)

    class Img:
        channel_names = ["DAPI", "CD3"]
        data = rng.integers(0, 60000, (2,) + S.shape).astype(np.uint16)

    st = LabelStats(5)
    st.add(LabelStats.tile(S, 0, 0))
    out = aggregate_protein(zarr.array(S, chunks=(16, 16)), zarr.array(N, chunks=(16, 16)), Img, st.bbox(), st.n_px, 5,
                            tile=16, halo=32, workers=2)
    for k in range(1, 6):
        cyto = (S == k) & (N != k)
        for j in range(2):
            v = Img.data[j][cyto]
            assert out["cytoplasm"]["n_px"][k - 1] == cyto.sum()
            assert np.isclose(out["cytoplasm"]["sum"][k - 1, j], v.sum())
            assert np.isclose(out["cytoplasm"]["median"][k - 1, j], np.median(v))
            assert np.isclose(out["nucleus"]["mean"][k - 1, j], Img.data[j][N == k].mean(), rtol=1e-5)


def test_transcripts_move_with_their_cell(tmp_path):
    import pandas as pd

    from slidereg.export.transcripts import transform_transcripts

    class Res:                                                         # T = identity (um)
        @staticmethod
        def to_moving_um(x, y):
            return x, y

    pd.DataFrame(dict(transcript_id=np.arange(3, dtype=np.uint64), cell_id=["b-1", "UNASSIGNED", "a-1"],
                      feature_name=["G1", "G2", "G1"], x_location=[5.2, 1.0, 1.2], y_location=[1.2, 1.0, 1.2],
                      qv=[30.0, 20, 40])).to_parquet(tmp_path / "transcripts.parquet")
    mask = np.zeros((20, 40), np.uint32)
    mask[0:6, 0:6] = 1
    mask[0:6, 6:16] = 2                                                 # final: b moved right by 2 um = 4 px
    s2 = np.zeros_like(mask)
    s2[0:6, 0:6], s2[0:6, 6:12] = 1, 2
    shift = np.array([[0.0, 0.0], [2.0, 0.0]])
    per, summ = transform_transcripts(tmp_path, Res, ["a-1", "b-1"], shift, 0.5, s2, mask, tmp_path / "out.parquet")
    t = pd.read_parquet(tmp_path / "out.parquet")
    assert list(t.label_id) == [2, 0, 1]
    assert np.allclose(t.x_final_um, [7.2, 1.0, 1.2]) and np.allclose(t.x_stage2_um, [5.2, 1.0, 1.2])
    assert np.allclose(t.x_final_px, t.x_final_um / 0.5) and (t.x == t.x_final_px).all()
    assert t.in_final_mask.tolist()[0] is True and pd.isna(t.in_final_mask[1])
    assert summ["n_assigned"] == 2 and list(per.n_transcripts) == [1, 1]


@needs_final
@pytest.mark.slow
def test_export_final_end_to_end(tmp_path):
    """A fake slide (3 Xenium cells, an H&E, a known transform, proposals that move cell 1 by 1 um) through the whole
    export: zarr elements, label ids, polygons, transcripts, checksum, tables, report."""
    import json

    import pandas as pd
    import spatialdata as sd
    from helpers import export_fixture

    from slidereg.refine.cell_anchor import add_translation
    from slidereg import export_final

    x, he, res = export_fixture(tmp_path)
    nb = pd.read_parquet(x / "cell_boundaries.parquet")
    nb = nb.assign(vertex_x=nb.groupby("cell_id").vertex_x.transform(lambda v: v.mean() + (v - v.mean()) / 2),
                   vertex_y=nb.groupby("cell_id").vertex_y.transform(lambda v: v.mean() + (v - v.mean()) / 2))
    nb.to_parquet(x / "nucleus_boundaries.parquet")
    pd.DataFrame(dict(transcript_id=np.arange(4, dtype=np.uint64), cell_id=["cell1-1", "cell1-1", "UNASSIGNED", "cell0-1"],
                      feature_name=["G1", "G2", "G1", "G3"], x_location=[100.0, 101.0, 60.0, 40.0],
                      y_location=[150.0, 151.0, 60.0, 50.0], qv=[30.0, 30, 20, 40])).to_parquet(x / "transcripts.parquet")
    cells = pd.read_parquet(x / "cells.parquet")
    a = cells.rename(columns={"x_centroid": "nuc_x_um", "y_centroid": "nuc_y_um"})[["cell_id", "nuc_x_um", "nuc_y_um"]]
    a["sx_um"], a["sy_um"] = [0.0, -1.0, 0.1], [0.0, 0.0, 0.0]
    a = add_translation(a, res)
    a["status"] = ["rejected", "accepted", "rejected"]
    a["reason"] = ["below_min_shift", "", "below_min_shift"]
    a["match_score"], a["contrast_before"], a["contrast_after"], a["tile_class"] = 0.8, 1.0, [1.0, 1.5, 1.0], "good"
    (tmp_path / "anchor").mkdir()
    a.to_parquet(tmp_path / "anchor" / "cell_anchor.parquet")
    (tmp_path / "anchor" / "independent.json").write_text(json.dumps(dict(null_control=dict(
        frac_passing_contrast_gate_real=0.5, frac_passing_contrast_gate_null=0.2))))
    out = tmp_path / "out"
    qc = export_final(x, he, tmp_path / "reg", out, tmp_path / "anchor", slide="mini", target_px_um=0.25, workers=2,
                      scale_factors=(2,), roi_um=20.0, samples_geojson=tmp_path / "s.geojson", archive=False)
    assert qc["decision"]["apply_shifts"] and qc["applied"]["n"] == 1 and qc["target_checksum"]["identical"]
    t = pd.read_parquet(out / "tables" / "cells.parquet")
    assert list(t.label_id) == [1, 2, 3] and t.cell_shifted.tolist() == [False, True, False]
    assert np.isclose(t.cell_final_x_um[1] - t.cell_stage2_x_px[1] * 0.25, a.tx_um[1], atol=0.3)
    assert len(pd.read_parquet(out / "tables" / "shifted_cells.parquet")) == 1
    s = sd.read_zarr(out / "mini.zarr")
    assert {"target", "xenium_dapi_stage2"} <= set(s.images) and {"cell_stage2", "cell_final", "nucleus_final"} <= set(s.labels)
    fin = np.asarray(s.labels["cell_final"]["scale0"]["image"])
    assert set(np.unique(fin)) == {0, 1, 2, 3}
    tx = s.points["transcripts"].compute()
    assert len(tx) == 4 and np.allclose(tx.x_final_um - tx.x_stage2_um, np.where(tx.label_id == 2, a.tx_um[1], 0.0))
    assert set(s.shapes["cell_final_polygons"].label_id) == {1, 2, 3}
    assert s.tables["table"].obs.label_id.tolist() == [1, 2, 3]
    assert (out / "REPORT.html").exists() and (out / "figures" / "roi_panels.png").exists()
    assert (out / "qc" / "window_qc.csv").exists() and "window_qc" in qc            # QC stats are part of every run
    # contrast QC column, samples, archives
    assert set(t.qc_contrast_status) <= {"pass", "fail", "not_measured"} and "contrast_final" in t
    assert t.sample_id.tolist() == ["A", "B", "B"]
    from slidereg.io.archive import open_zarr_targz

    with open_zarr_targz(out / "samples" / "mini__B.zarr.tar.gz", tmpdir=tmp_path / "x", clean=True) as arc:
        sb = sd.read_zarr(arc.path)
        assert sorted(sb.tables["table"].obs.label_id) == [2, 3] and "sample_polygon" in sb.shapes
        assert (sb.points["transcripts"].compute().label_id == 2).sum() == 2     # cell1-1's transcripts (+ others in the box)
    # sample polygons that hold no cell: a wrong unit is refused, one of several is left out
    kw = dict(slide="mini", target_px_um=0.25, workers=2, scale_factors=(2,), roi_um=20.0)
    with pytest.raises(ValueError, match="no cell lies in any of the sample polygons"):
        export_final(x, he, tmp_path / "reg", tmp_path / "none", tmp_path / "anchor", samples_geojson=tmp_path / "s.geojson", in_px_um=100.0, **kw)
    with pytest.raises(ValueError, match="in_px_um|other sample ids"):
        export_final(x, he, tmp_path / "reg", out, tmp_path / "anchor", samples_geojson=tmp_path / "s.geojson", in_px_um=0.25, **kw)
    assert not (tmp_path / "none").exists()
    qc2 = export_final(x, he, tmp_path / "reg", out, tmp_path / "anchor", slide="mini", target_px_um=0.25, workers=2,
                       scale_factors=(2,), roi_um=20.0, samples_geojson=tmp_path / "s.geojson")      # resume + pack
    assert (out / "mini.zarr.tar.gz").exists() and not (out / "mini.zarr").exists() and qc2["target_checksum"]["identical"]


@needs_final
@pytest.mark.slow
def test_another_xenium_run_is_a_target_like_any_other(tmp_path):
    """The same slide imaged again, 10 um further: its transform counts, though both images come from a Xenium."""
    import shutil

    import pandas as pd
    from helpers import export_fixture

    from slidereg import DisplacementField, RegistrationResult, export_final

    x, _, _ = export_fixture(tmp_path)
    shutil.copy(x / "cell_boundaries.parquet", x / "nucleus_boundaries.parquet")
    pd.DataFrame(dict(transcript_id=np.arange(1, dtype=np.uint64), cell_id=["cell0-1"], feature_name=["G1"],
                      x_location=[40.0], y_location=[50.0], qv=[30.0])).to_parquet(x / "transcripts.parquet")
    shutil.copytree(x, tmp_path / "again")
    f = DisplacementField(np.full((20, 20), 10.0), np.zeros((20, 20)), 20.0, (0.0, 0.0))
    res = RegistrationResult(op=(False, 0), field=f, fixed_extent_um=(255.0, 170.0), moving_extent_um=(255.0, 170.0), moving_px0_um=0.2125, fixed_px0_um=0.2125)
    run = dict(slide="s", workers=2, scale_factors=(2,), refine_cells=False, archive=False, qc_windows=10)
    qc = export_final(x, tmp_path / "again", res, tmp_path / "out", **run)
    t = pd.read_parquet(tmp_path / "out/tables/cells.parquet")
    assert np.allclose(t.cell_stage2_x_px * 0.2125 - t.x_centroid, 10, atol=0.2) and qc["grid"]["target_name"] == "xenium2" and "window_qc" in qc
    with pytest.raises(TypeError, match="no setting n_rois, r_gap; there are r_gap_um"):
        export_final(x, tmp_path / "again", res, tmp_path / "none", n_rois=8, r_gap=1)
    with pytest.raises(ValueError, match="the transform is needed"):
        export_final(x, tmp_path / "again", None, tmp_path / "none")
    (x / "transcripts.parquet").unlink()
    with pytest.raises(FileNotFoundError, match="no transcripts.parquet"):
        export_final(x, tmp_path / "again", res, tmp_path / "none")
    assert not (tmp_path / "none").exists()


def test_gap_pixels_not_connected_to_the_cell_stay_background():
    # A's corner is diagonal to the gap B leaves; the pixel within r of A's corner but only diagonally connected is
    # not given to A (it would be an island = a split cell)
    S = np.zeros((12, 12), np.uint32)
    N = np.zeros_like(S)
    S[0:4, 0:4] = A
    N[1:3, 1:3] = A
    S[4:8, 4:8] = B
    N[5:7, 5:7] = B
    nuc = {A: (1.5, 1.5), B: (5.5, 5.5)}
    out = relax_window(S, N, {B: _moved(S, N, B, 4, 4)}, nuc, {B: (4, 4)}, r_px=1.5)
    assert out["F"][4, 4] == 0 and not out["unresolved"] and not out["reverted"]
    assert (out["F"] == A).sum() == 16


@needs_final
@pytest.mark.slow
def test_one_sample_polygon_sets_sample_id_but_does_not_split(tmp_path):
    import json

    import pandas as pd
    from helpers import export_fixture

    from slidereg import export_final

    x, he, res = export_fixture(tmp_path)
    nb = pd.read_parquet(x / "cell_boundaries.parquet")
    nb.to_parquet(x / "nucleus_boundaries.parquet")
    pd.DataFrame(dict(transcript_id=np.arange(1, dtype=np.uint64), cell_id=["cell0-1"], feature_name=["G1"],
                      x_location=[40.0], y_location=[50.0], qv=[30.0])).to_parquet(x / "transcripts.parquet")
    a = pd.read_parquet(x / "cells.parquet")[["cell_id"]].assign(nuc_x_um=0.0, nuc_y_um=0.0, sx_um=np.nan, sy_um=np.nan,
                                                                  tx_um=np.nan, ty_um=np.nan, status="rejected",
                                                                  reason="no_match", match_score=np.nan,
                                                                  contrast_before=1.0, contrast_after=1.0, tile_class="")
    (tmp_path / "anchor").mkdir()
    a.to_parquet(tmp_path / "anchor" / "cell_anchor.parquet")
    (tmp_path / "anchor" / "independent.json").write_text(json.dumps(dict(null_control=dict(
        frac_passing_contrast_gate_real=0.1, frac_passing_contrast_gate_null=0.1))))
    gj = json.loads((tmp_path / "s.geojson").read_text())
    gj["features"] = gj["features"][:1]
    (tmp_path / "one.geojson").write_text(json.dumps(gj))
    out = tmp_path / "out"
    qc = export_final(x, he, tmp_path / "reg", out, tmp_path / "anchor", slide="one", target_px_um=0.25, workers=2,
                      scale_factors=(2,), roi_um=20.0, samples_geojson=tmp_path / "one.geojson")
    t = pd.read_parquet(out / "tables" / "cells.parquet")
    assert t.sample_id.tolist() == ["A", "", ""] and not (out / "samples").exists() and "samples" not in qc
    assert not qc["decision"]["apply_shifts"] and (out / "one.zarr.tar.gz").exists()        # null control failed

    # both pieces belong to one sample: no cell is lost, no split; other ids are refused in the same folder
    (tmp_path / "m.csv").write_text("piece,sample_id\nA,S\nB,S\n")
    kw = dict(slide="one", target_px_um=0.25, workers=2, scale_factors=(2,), roi_um=20.0,
              samples_geojson=tmp_path / "s.geojson", mapping=tmp_path / "m.csv")
    with pytest.raises(ValueError, match="new output folder"):
        export_final(x, he, tmp_path / "reg", out, tmp_path / "anchor", **kw)
    export_final(x, he, tmp_path / "reg", tmp_path / "out2", tmp_path / "anchor", **kw)
    t = pd.read_parquet(tmp_path / "out2" / "tables" / "cells.parquet")
    assert t.sample_id.tolist() == ["S", "S", "S"] and not (tmp_path / "out2" / "samples").exists()


@needs_final
def test_a_transform_of_other_images_is_refused(tmp_path):
    from helpers import export_fixture
    from slidereg import export_final

    x, he, res = export_fixture(tmp_path)
    for f in ("nucleus_boundaries", "transcripts"):
        (x / f"{f}.parquet").touch()
    with pytest.raises(ValueError, match="does not belong to .*he.tif: it was made for an image of 750 x 1100 pixels of 0.25 um"):
        export_final(x, he, tmp_path / "reg", tmp_path / "out", target_px_um=0.5)
    res.save(tmp_path / "reg/stage2")
    with pytest.raises(ValueError, match="holds two transforms: give the final one, .*stage2"):
        export_final(x, he, tmp_path / "reg", tmp_path / "out", target_px_um=0.25)
    assert not (tmp_path / "out").exists()
