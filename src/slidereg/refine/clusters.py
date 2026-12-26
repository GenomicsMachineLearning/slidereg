"""The accepted per-cell shifts of a whole slide: read them, group them into independent windows, apply them (``relax``).

Outside the windows the final masks equal the stage-2 masks by construction; every changed pixel is recorded.
"""
from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ..core.labels import LabelStats, create_zarr, tiles
from ..core.parallel import resolve_workers
from .cell_anchor import add_translation, contrast_table
from .relax import relax_window

log = logging.getLogger("slidereg")


def load_shifts(anchor_dir, res2, cell_ids, px_um, null_ratio_min):
    """Per-cell proposals of a ``cell_anchor`` run (rows aligned to ``cell_ids``) and the slide decision.

    The proposals must belong to this stage-2 transform: t is recomputed from the matcher shift s with ``res2``
    (t = T2(c - s) - T2(c)) and must agree with the stored t. Shifts are applied only if the null control passes."""
    import pandas as pd

    d = Path(anchor_dir)
    tab = pd.read_parquet(d / "cell_anchor.parquet")
    ind = json.loads((d / "independent.json").read_text())["null_control"]
    tab = tab.set_index("cell_id").reindex(cell_ids)
    q = tab[tab.sx_um.notna()].reset_index()
    t = add_translation(q.rename(columns={"tx_um": "tx_old", "ty_um": "ty_old"}), res2)
    dev = float(np.nanmax(np.hypot(t.tx_um - t.tx_old, t.ty_um - t.ty_old))) if len(t) else 0.0
    ratio = ind["frac_passing_contrast_gate_real"] / max(ind["frac_passing_contrast_gate_null"], 1e-12)
    decision = dict(anchor_dir=str(d), n_candidates=ind.get("n_candidates"), proposals_match_stage2=bool(dev < 1e-3), max_t_recompute_dev_um=dev,
                    null_pass_rate_real=ind["frac_passing_contrast_gate_real"],
                    null_pass_rate_null=ind["frac_passing_contrast_gate_null"], null_ratio=ratio,
                    null_ratio_min=null_ratio_min, null_control_passed=bool(ratio >= null_ratio_min))
    decision["apply_shifts"] = decision["null_control_passed"] and decision["proposals_match_stage2"]
    out = pd.DataFrame(dict(
        cell_anchor_proposed=tab.sx_um.notna().values, cell_anchor_accepted=(tab.status == "accepted").values,
        anchor_status=tab.status.fillna("no_proposal").values,
        anchor_reason=tab.reason.replace("", "accepted").fillna("no_proposal").values,
        anchor_dx_um=tab.tx_um.values, anchor_dy_um=tab.ty_um.values,
        anchor_shift_um=np.hypot(tab.tx_um.values, tab.ty_um.values), anchor_confidence=tab.match_score.values,
        anchor_contrast_before=tab.contrast_before.values, anchor_contrast_after=tab.contrast_after.values,
        tile_class=tab.tile_class.fillna("").values))
    out["anchor_dx_px"], out["anchor_dy_px"] = out.anchor_dx_um / px_um, out.anchor_dy_um / px_um
    return out, decision


def no_shifts(res2, pair, image, cell_ids, workers=None):
    """What ``load_shifts`` returns when the cell refinement is switched off: every cell stays where the registration puts
    it. The nucleus-outline contrast is still measured, for the QC columns of the cell table."""
    import pandas as pd

    con = contrast_table(res2, pair.nuclei_dir, image, pair.moving.channel, cell_ids, workers=workers)
    con = con.drop_duplicates("cell_id").set_index("cell_id").contrast.reindex(cell_ids).values
    nan = np.full(len(cell_ids), np.nan)
    out = pd.DataFrame(dict(
        cell_anchor_proposed=False, cell_anchor_accepted=False, anchor_status="not_run", anchor_reason="not_run",
        anchor_dx_um=nan, anchor_dy_um=nan, anchor_shift_um=nan, anchor_confidence=nan, anchor_contrast_before=con,
        anchor_contrast_after=nan, tile_class="", anchor_dx_px=nan, anchor_dy_px=nan))
    return out, dict(anchor_dir=None, cell_refinement=False, apply_shifts=False)


def build_clusters(shift_px, bbox, stage2_cell, shape, pad_px, workers=None):
    """Independent windows. ``shift_px``: {label: (dy, dx)} of the shifted cells; ``bbox``: (n + 1, 4) stage-2 boxes
    (r0, r1, c0, c1). A shifted cell is linked to every cell present in its affected box (stage-2 box U translated box,
    + ``pad_px``) and to every shifted cell whose affected box overlaps its own; a cluster is a connected component.
    Returns a list of dict(shifted=[labels], labels=[labels], window=(r0, r1, c0, c1))."""
    import shapely
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    labs = np.array(sorted(shift_px), np.int64)
    if len(labs) == 0:
        return []
    d = np.array([shift_px[k] for k in labs])
    b = bbox[labs].astype(np.float64)
    aff = np.column_stack([np.minimum(b[:, 0], np.floor(b[:, 0] + d[:, 0])) - pad_px,
                           np.maximum(b[:, 1], np.ceil(b[:, 1] + d[:, 0])) + pad_px,
                           np.minimum(b[:, 2], np.floor(b[:, 2] + d[:, 1])) - pad_px,
                           np.maximum(b[:, 3], np.ceil(b[:, 3] + d[:, 1])) + pad_px])
    aff = np.column_stack([aff[:, 0].clip(0, shape[0]), aff[:, 1].clip(0, shape[0]),
                           aff[:, 2].clip(0, shape[1]), aff[:, 3].clip(0, shape[1])]).astype(np.int64)

    def present(k):
        r0, r1, c0, c1 = aff[k]
        u = np.unique(np.asarray(stage2_cell[r0:r1, c0:c1]))
        return u[u > 0].astype(np.int64)

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        inside = list(ex.map(present, range(len(labs))))
    src = [np.full(len(u), labs[k]) for k, u in enumerate(inside)]
    dst = list(inside)
    boxes = shapely.box(aff[:, 2], aff[:, 0], aff[:, 3], aff[:, 1])
    i, j = shapely.STRtree(boxes).query(boxes, predicate="intersects")
    src.append(labs[i])
    dst.append(labs[j])
    src, dst = np.concatenate(src), np.concatenate(dst)
    n = len(bbox)
    g = coo_matrix((np.ones(len(src), np.int8), (src, dst)), shape=(n, n))
    _, comp = connected_components(g, directed=False)
    nodes = np.unique(np.concatenate([labs, dst]))
    is_shifted = np.isin(nodes, labs)
    order = np.argsort(comp[nodes], kind="stable")
    nodes, is_shifted = nodes[order], is_shifted[order]
    cuts = np.flatnonzero(np.diff(comp[nodes])) + 1
    aff_of = dict(zip(labs.tolist(), aff))
    out = []
    for grp, sh in zip(np.split(nodes, cuts), np.split(is_shifted, cuts)):
        bb = bbox[grp]
        r0, r1, c0, c1 = bb[:, 0].min(), bb[:, 1].max(), bb[:, 2].min(), bb[:, 3].max()
        for k in grp[sh]:
            a = aff_of[int(k)]
            r0, r1, c0, c1 = min(r0, a[0]), max(r1, a[1]), min(c0, a[2]), max(c1, a[3])
        out.append(dict(shifted=grp[sh].tolist(), labels=grp.tolist(),
                        window=(int(max(r0 - pad_px, 0)), int(min(r1 + pad_px, shape[0])),
                                int(max(c0 - pad_px, 0)), int(min(c1 + pad_px, shape[1])))))
    return out


def refine_cluster(cl, ctx):
    """Translated masks of the cluster's shifted cells (one resampling from the canonical Xenium masks at
    T^-1(q - t)), then ``relax_window``. Returns (changed pixels, per-label rows)."""
    from scipy.ndimage import map_coordinates

    r0, r1, c0, c1 = cl["window"]
    S = np.asarray(ctx["s2c"][r0:r1, c0:c1])
    N = np.asarray(ctx["s2n"][r0:r1, c0:c1])
    bbox, step, mpx = ctx["bbox"], ctx["step_px"], ctx["mpx"]
    crops = {}
    for k in cl["shifted"]:
        dy, dx = ctx["shift_px"][k]
        b = bbox[k]
        a0, a1 = int(np.floor(b[0] + dy)) - 2, int(np.ceil(b[1] + dy)) + 2
        e0, e1 = int(np.floor(b[2] + dx)) - 2, int(np.ceil(b[3] + dx)) + 2
        rr, cc = np.meshgrid((np.arange(a0, a1) - dy) / step, (np.arange(e0, e1) - dx) / step, indexing="ij")
        X = map_coordinates(ctx["xmap"], [rr, cc], order=1, mode="nearest")
        Y = map_coordinates(ctx["ymap"], [rr, cc], order=1, mode="nearest")
        crops[k] = (a0, e0, np.floor(X / mpx).astype(np.int64), np.floor(Y / mpx).astype(np.int64))
    if crops:
        xs = np.concatenate([v[2].ravel() for v in crops.values()])
        ys = np.concatenate([v[3].ravel() for v in crops.values()])
        zc, zn = ctx["canon_cell"], ctx["canon_nuc"]
        g0, g1 = max(int(ys.min()), 0), min(int(ys.max()) + 1, zc.shape[0])
        h0, h1 = max(int(xs.min()), 0), min(int(xs.max()) + 1, zc.shape[1])
        WC, WN = np.asarray(zc[g0:g1, h0:h1]), np.asarray(zn[g0:g1, h0:h1])
    moved = {}
    for k, (a0, e0, xi, yi) in crops.items():
        ok = (yi >= g0) & (yi < g1) & (xi >= h0) & (xi < h1)
        yy, xx = np.clip(yi - g0, 0, g1 - g0 - 1), np.clip(xi - h0, 0, h1 - h0 - 1)
        moved[k] = (a0 - r0, e0 - c0, ok & (WC[yy, xx] == k), ok & (WN[yy, xx] == k))
    nrc = ctx["nuc_rc"]
    labs = np.unique(np.concatenate([S.ravel(), np.asarray(cl["shifted"], np.uint32)]))
    nuc_rc0 = {int(k): (nrc[k, 0] - r0, nrc[k, 1] - c0) for k in labs[labs > 0] if np.isfinite(nrc[k, 0])}
    sh = {k: ctx["shift_px"][k] for k in cl["shifted"]}
    out = relax_window(S, N, moved, nuc_rc0, sh, ctx["r_px"], ctx["max_iter"])
    F, FN, kind = out["F"], out["FN"], out["kind"]
    rr, cc = np.nonzero((kind > 0) | (F != S) | (FN != N))
    changed = dict(row=(rr + r0).astype(np.int32), col=(cc + c0).astype(np.int32), cell_stage2=S[rr, cc],
                   cell_final=F[rr, cc], nucleus_stage2=N[rr, cc], nucleus_final=FN[rr, cc], kind=kind[rr, cc])
    st = out["stats"]
    rows = []
    touched = set(st["lost_overlap"]) | set(st["won_overlap"]) | set(st["gap"]) | set(out["unresolved"])
    for k in touched | set(cl["shifted"]) | set(out["reverted"]):
        rows.append(dict(label_id=int(k), cluster_size=len(cl["shifted"]), shift_applied=k in out["moved"],
                         revert_reason=out["reverted"].get(k, ""), unresolved_reason=out["unresolved"].get(k, ""),
                         n_px_source=st["claim"].get(k, 0), n_px_lost_overlap=st["lost_overlap"].get(k, 0),
                         n_px_won_overlap=st["won_overlap"].get(k, 0), n_px_gap_gained=st["gap"].get(k, 0)))
    return changed, rows


def refine_all(clusters, ctx, workers=None):
    """``refine_cluster`` over every cluster (threads). Returns (DataFrame of changed pixels, DataFrame per label)."""
    import pandas as pd

    parts, rows = [], []
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, (ch, rw) in enumerate(ex.map(lambda c: refine_cluster(c, ctx), clusters)):
            parts.append(ch)
            rows.extend(rw)
            if (k + 1) % 2000 == 0:
                log.info("cluster %d/%d", k + 1, len(clusters))
    cols = ["row", "col", "cell_stage2", "cell_final", "nucleus_stage2", "nucleus_final", "kind"]
    changed = pd.DataFrame({c: np.concatenate([p[c] for p in parts]) if parts else np.zeros(0) for c in cols})
    per = pd.DataFrame(rows, columns=["label_id", "cluster_size", "shift_applied", "revert_reason", "unresolved_reason",
                                      "n_px_source", "n_px_lost_overlap", "n_px_won_overlap", "n_px_gap_gained"])
    return changed, per


def write_final(work, changed, shape, n_cells, tile=4096, workers=None):
    """final = stage 2 with the recorded changes applied (tile by tile; tiles align with chunks). Returns LabelStats."""
    import zarr

    s2c = zarr.open(str(work / "stage2_cell.zarr"), mode="r")
    s2n = zarr.open(str(work / "stage2_nucleus.zarr"), mode="r")
    px = s2c.attrs["pixel_size_um"]
    note = "uint32 on the target pixel grid; value = Xenium label_id; final = stage 2 + per-cell shifts + relaxation"
    fc = create_zarr(work / "final_cell.zarr", shape, pixel_size_um=px, note=note)
    fn = create_zarr(work / "final_nucleus.zarr", shape, pixel_size_um=px, note=note)
    key = (changed.row.values // tile) * 1_000_000 + changed.col.values // tile
    groups = {k: g for k, g in changed.groupby(key)} if len(changed) else {}

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile, shape[0]), min(c0 + tile, shape[1])
        a, b = np.asarray(s2c[r0:r1, c0:c1]), np.asarray(s2n[r0:r1, c0:c1])
        g = groups.get((r0 // tile) * 1_000_000 + c0 // tile)
        if g is not None:
            a[g.row.values - r0, g.col.values - c0] = g.cell_final.values
            b[g.row.values - r0, g.col.values - c0] = g.nucleus_final.values
        fc[r0:r1, c0:c1], fn[r0:r1, c0:c1] = a, b
        return LabelStats.tile(a, r0, c0), LabelStats.tile(b, r0, c0)

    sc, sn = LabelStats(n_cells), LabelStats(n_cells)
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for a, b in ex.map(do, tiles(shape, tile)):
            sc.add(a)
            sn.add(b)
    return sc, sn
