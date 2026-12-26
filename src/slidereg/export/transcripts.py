"""Xenium transcripts in target coordinates."""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

from ..core.labels import values_at
from ..core.record import complete

log = logging.getLogger("slidereg")


def transform_transcripts(xenium_dir, res, cell_ids, shift_um, px_um, s2_mask, final_mask, out_parquet):
    """Every Xenium transcript in target coordinates. Stage 2: T(x, y); final: + the (dx, dy) of its cell if that cell's
    shift was applied (Xenium's cell assignment is kept). Writes ``out_parquet`` (all original columns, label_id,
    x/y_stage2_{px,um}, x/y_final_{px,um}, x / y = final px for SpatialData, in_stage2_mask / in_final_mask = the
    transcript lies inside its own cell's mask, NA when unassigned). Returns per-label counts and a summary."""
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq

    pf = pq.ParquetFile(Path(xenium_dir) / "transcripts.parquet")
    index = pd.Index(cell_ids)
    n = len(cell_ids)
    n_tx, out_s2, out_fin = np.zeros(n + 1, np.int64), np.zeros(n + 1, np.int64), np.zeros(n + 1, np.int64)
    sdx = np.r_[0.0, shift_um[:, 0]]
    sdy = np.r_[0.0, shift_um[:, 1]]
    features = set()

    def inside(mask, x, y, lab):
        return values_at(mask, np.floor(y).astype(np.int64), np.floor(x).astype(np.int64)) == lab

    with complete(out_parquet) as part:
        writer = None
        for g in range(pf.num_row_groups):
            t = pf.read_row_group(g).to_pandas()
            lab = (index.get_indexer(t.cell_id.astype(str)) + 1).astype(np.int64)
            lab[lab < 0] = 0
            xs, ys = res.to_moving_um(t.x_location.values.astype(np.float64), t.y_location.values.astype(np.float64))
            xf, yf = xs + sdx[lab], ys + sdy[lab]
            t["label_id"] = lab.astype(np.uint32)
            t["x_stage2_um"], t["y_stage2_um"], t["x_final_um"], t["y_final_um"] = xs, ys, xf, yf
            for k in ("x_stage2", "y_stage2", "x_final", "y_final"):
                t[k + "_px"] = t[k + "_um"] / px_um
            t["x"], t["y"] = t.x_final_px, t.y_final_px
            a = lab > 0
            i2 = inside(s2_mask, t.x_stage2_px.values, t.y_stage2_px.values, lab)
            i1 = inside(final_mask, t.x_final_px.values, t.y_final_px.values, lab)
            t["in_stage2_mask"] = pd.array(np.where(a, i2, False), dtype="boolean")
            t["in_final_mask"] = pd.array(np.where(a, i1, False), dtype="boolean")
            t.loc[~a, ["in_stage2_mask", "in_final_mask"]] = pd.NA
            features.update(t.feature_name.astype(str).unique().tolist())
            np.add.at(n_tx, lab[a], 1)
            np.add.at(out_s2, lab[a & ~i2], 1)
            np.add.at(out_fin, lab[a & ~i1], 1)
            tb = pa.Table.from_pandas(t, preserve_index=False)
            if writer is None:
                writer = pq.ParquetWriter(part, tb.schema, compression="zstd")
            writer.write_table(tb)
            if (g + 1) % 20 == 0:
                log.info("transcripts row group %d/%d", g + 1, pf.num_row_groups)
        writer.close()
    m = n_tx[1:] > 0
    summary = dict(n_transcripts=int(pf.metadata.num_rows), n_assigned=int(n_tx.sum()),
                   frac_assigned_outside_stage2_mask=float(out_s2.sum() / max(n_tx.sum(), 1)),
                   frac_assigned_outside_final_mask=float(out_fin.sum() / max(n_tx.sum(), 1)),
                   cells_with_transcripts=int(m.sum()), features=sorted(features))
    return pd.DataFrame(dict(n_transcripts=n_tx[1:], n_tx_outside_stage2_mask=out_s2[1:],
                             n_tx_outside_final_mask=out_fin[1:])), summary


def split_points(points_parquet, boxes, out_dir):
    """One pass over the transcripts: those inside each sample box (target px) -> ``out_dir/<sample>.parquet``."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    out_dir.mkdir(parents=True, exist_ok=True)
    pf = pq.ParquetFile(points_parquet)
    writers = {}
    for g in range(pf.num_row_groups):
        tb = pf.read_row_group(g)
        x, y = tb["x"].to_numpy(), tb["y"].to_numpy()
        for name, (x0, y0, x1, y1) in boxes.items():
            m = (x >= x0) & (x < x1) & (y >= y0) & (y < y1)
            if m.any():
                if name not in writers:
                    writers[name] = pq.ParquetWriter(out_dir / f"{name}.parquet", tb.schema, compression="zstd")
                writers[name].write_table(tb.filter(pa.array(m)))
    for w in writers.values():
        w.close()
