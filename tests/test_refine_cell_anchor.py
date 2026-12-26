import numpy as np
import pandas as pd

from slidereg.refine.cell_anchor import apply_gate


def _tab(**kw):
    base = dict(cell_id=[1, 2, 3, 4], has_nucleus=[True] * 4, nuc_x_um=[0, 100, 200, 300.], nuc_y_um=[0, 0, 0, 0.],
                tx_um=[1.0, 5.0, 1.0, 0.1], ty_um=[0.0, 0.0, 0.0, 0.0], score=[0.8, 0.8, 0.4, 0.8], ncc0=[0.5] * 4,
                peak2=[0.3] * 4, contrast_before=[1.0] * 4, contrast_prop=[1.5] * 4)
    base.update(kw)
    return pd.DataFrame(base)


def test_gate_reasons():
    t = apply_gate(_tab())
    assert list(t.reason) == ["", "shift_too_large", "low_score", "below_min_shift"]
    assert list(t.status) == ["accepted", "rejected", "rejected", "rejected"]


def test_gate_needs_contrast_gain_and_clear_peak():
    t = apply_gate(_tab(contrast_prop=[1.02, 1.5, 1.5, 1.5], peak2=[0.3, 0.3, 0.3, 0.3]))
    assert t.reason[0] == "no_contrast_gain"
    t = apply_gate(_tab(peak2=[0.79, 0.3, 0.3, 0.3]))
    assert t.reason[0] == "ambiguous_peak"


def _fake_xenium(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq

    cells = pd.DataFrame(dict(cell_id=["a-1", "b-1", "c-1"], x_centroid=[10., 25., 50.], y_centroid=[10., 10., 10.]))
    cells.to_parquet(tmp_path / "cells.parquet")

    def boundaries(name, boxes):
        rows = []
        for cid, (x0, y0, x1, y1) in boxes.items():
            for vx, vy in ((x0, y0), (x1, y0), (x1, y1), (x0, y1)):
                rows.append((cid, vx, vy))
        pq.write_table(pa.table(dict(cell_id=[r[0] for r in rows], vertex_x=[r[1] for r in rows], vertex_y=[r[2] for r in rows])),
                       tmp_path / (name + ".parquet"))

    boundaries("cell_boundaries", {"a-1": (5, 5, 20, 15), "b-1": (18, 5, 33, 15), "c-1": (45, 5, 55, 15)})
    boundaries("nucleus_boundaries", {"a-1": (8, 8, 12, 12), "c-1": (48, 8, 52, 12)})
    return tmp_path


def test_canonical_masks_from_polygons_keep_ids_and_resolve_overlap_once(tmp_path):
    import zarr

    from slidereg.export.masks import build_canonical_masks

    x = _fake_xenium(tmp_path)
    rep = build_canonical_masks(x, tmp_path / "canon", force_rasterise=True)
    c = np.asarray(zarr.open(str(tmp_path / "canon" / "canonical_cell_labels.zarr"), mode="r")[:])
    n = np.asarray(zarr.open(str(tmp_path / "canon" / "canonical_nucleus_labels.zarr"), mode="r")[:])
    assert set(np.unique(c)) == {0, 1, 2, 3}                       # label = row + 1 of cells.parquet
    assert set(np.unique(n)) == {0, 1, 3}                          # cell b has no nucleus
    assert rep["conflict_pixels"]["cell"] > 0                      # a and b overlap by 2 um: resolved once, counted
    assert ((n > 0) & (n != c)).sum() == 0                         # nucleus inside its own cell
