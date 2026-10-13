"""Legacy cell-anchor code (rigid move of whole polygons + polygon topology checks), moved out of slidereg.cellanchor.
export-final applies the per-cell shifts with a topology-constrained relaxation of the label masks instead. Not imported."""
from __future__ import annotations

import logging

import numpy as np

log = logging.getLogger("slidereg")

# ----------------------------------------------------------------------------------------------------------- geometry
def moved_polygons(res2, gdf, tab, to="um"):
    """Stage-2 polygons (H&E um) and refined polygons (the same + the cell's accepted t on every vertex)."""
    import shapely

    from .apply import transform_points

    xy = shapely.get_coordinates(gdf.geometry.values)
    het = transform_points(xy, res2, to=to)
    st2 = shapely.set_coordinates(gdf.geometry.values.copy(), het)
    counts = shapely.get_num_coordinates(gdf.geometry.values)
    per = np.repeat(np.arange(len(gdf)), counts)
    tt = tab.set_index("cell_id")
    acc = (tt.status == "accepted")
    tx = np.where(acc, tt.tx_um, 0.0)
    ty = np.where(acc, tt.ty_um, 0.0)
    lut_x = pd_series_reindex(tx, tt.index, gdf.cell_id.values)
    lut_y = pd_series_reindex(ty, tt.index, gdf.cell_id.values)
    ref = shapely.set_coordinates(gdf.geometry.values.copy(), het + np.column_stack([lut_x[per], lut_y[per]]))
    return st2, ref


def pd_series_reindex(values, index, ids):
    import pandas as pd

    return pd.Series(np.asarray(values), index=index).reindex(ids).fillna(0.0).to_numpy()


def _pair_overlap(geoms_a, geoms_b, ia, ib):
    import shapely

    return shapely.area(shapely.intersection(shapely.make_valid(geoms_a[ia]), shapely.make_valid(geoms_b[ib])))


def topology_pass(tab, res2, cells, nuclei, p=None):
    """Reject accepted cells until (a) none has a NEW overlap with another cell / nucleus (beyond ``overlap_tol_cell`` / ``overlap_tol_nucleus`` of the
    smaller polygon; cell boundaries tile the tissue and share edges, so any rigid move overlaps a neighbour by about shift x shared edge, over what the stage-2 polygons already overlapped) and (b) no two accepted neighbours (nucleus
    centroids within ``nb_radius_um``) move apart or together by more than ``max_pair_rel_um``. The lower-score cell of a
    violating pair is rejected. Returns the table and the final polygons (stage 2, refined) of cells and nuclei."""
    import shapely
    from scipy.spatial import cKDTree

    p = dict(CELL_ANCHOR, **(p or {}))
    t = tab.copy()
    idx = {c: i for i, c in enumerate(t.cell_id.values)}
    score = t.score.fillna(0).values
    for it in range(p["max_iter"]):
        n_rej = 0
        acc = (t.status == "accepted").values
        if not acc.any():
            break
        rej = np.zeros(len(t), bool)
        for kind, gdf in (("cell", cells), ("nucleus", nuclei)):
            st2, ref = moved_polygons(res2, gdf, t)
            g_ids = gdf.cell_id.values
            row = np.array([idx.get(c, -1) for c in g_ids])
            moved = np.nonzero(acc[np.clip(row, 0, None)] & (row >= 0))[0]
            tree = shapely.STRtree(ref)
            a, b = tree.query(ref[moved], predicate="intersects")
            a = moved[a]
            keep = a != b
            a, b = a[keep], b[keep]
            if len(a):
                new = _pair_overlap(ref, ref, a, b)
                base = _pair_overlap(st2, st2, a, b)
                small = np.minimum(shapely.area(ref[a]), shapely.area(ref[b]))
                bad = (new - base) > p["overlap_tol_" + kind] * small + p["overlap_abs_um2"]
                for i, j in zip(a[bad], b[bad]):
                    ri, rj = row[i], row[j]
                    cand = [r for r in (ri, rj) if r >= 0 and acc[r] and not rej[r]]
                    if cand:
                        rej[min(cand, key=lambda r: score[r])] = True
        t.loc[rej, ["status", "reason"]] = ["rejected", "new_overlap"]
        n_rej += int(rej.sum())
        # (b) conflicting shifts of neighbours
        acc = (t.status == "accepted").values
        ai = np.nonzero(acc)[0]
        if len(ai) > 1:
            P = t[["nuc_x_um", "nuc_y_um"]].values[ai]
            T = t[["tx_um", "ty_um"]].values[ai]
            pairs = cKDTree(P).query_pairs(p["nb_radius_um"], output_type="ndarray")
            if len(pairs):
                rel = np.hypot(*(T[pairs[:, 0]] - T[pairs[:, 1]]).T)
                bad = pairs[rel > p["max_pair_rel_um"]]
                rej2 = np.zeros(len(t), bool)
                for i, j in bad:
                    ri, rj = ai[i], ai[j]
                    rej2[ri if score[ri] < score[rj] else rj] = True
                t.loc[rej2, ["status", "reason"]] = ["rejected", "neighbour_conflict"]
                n_rej += int(rej2.sum())
        log.info("topology pass %d: %d cells rejected", it + 1, n_rej)
        if n_rej == 0:
            break
    return t


def topology_report(t, res2, cells, nuclei, p=None):
    """Overlap and neighbourhood statistics of the final result vs stage 2."""
    import shapely
    from scipy.spatial import cKDTree

    p = dict(CELL_ANCHOR, **(p or {}))
    out = {}
    acc = (t.status == "accepted")
    idx = {c: i for i, c in enumerate(t.cell_id.values)}
    for kind, gdf in (("cell", cells), ("nucleus", nuclei)):
        st2, ref = moved_polygons(res2, gdf, t)
        row = np.array([idx.get(c, -1) for c in gdf.cell_id.values])
        isacc = np.zeros(len(gdf), bool)
        isacc[row >= 0] = acc.values[row[row >= 0]]
        out[kind] = {}
        for name, g in (("stage2", st2), ("refined", ref)):
            tree = shapely.STRtree(g)
            a, b = tree.query(g, predicate="intersects")
            k = a < b
            a, b = a[k], b[k]
            ov = _pair_overlap(g, g, a, b) if len(a) else np.zeros(0)
            small = np.minimum(shapely.area(g[a]), shapely.area(g[b])) if len(a) else np.zeros(0)
            out[kind][name] = dict(n_overlapping_pairs=int((ov > 1e-6).sum()), overlap_area_um2=float(ov.sum()),
                                   pairs_overlap_gt5pct=int((ov > 0.05 * small).sum()))
        out[kind]["invalid_refined"] = int((~shapely.is_valid(ref)).sum())
        out[kind]["invalid_stage2"] = int((~shapely.is_valid(st2)).sum())
    # neighbourhood rearrangement: k nearest nuclei (nucleus centroids) before / after
    has = t.has_nucleus.values
    P0 = t[["nuc_x_um", "nuc_y_um"]].values[has]
    tx = np.where(acc, t.tx_um, 0.0)[has]
    ty = np.where(acc, t.ty_um, 0.0)[has]
    # (centroids in the fixed frame move by ~ -s; work in H&E um instead)
    c0 = np.column_stack(res2.to_moving_um(P0[:, 0], P0[:, 1]))
    c1 = c0 + np.column_stack([tx, ty])
    for k in (3, 6):
        n0 = cKDTree(c0).query(c0, k + 1)[1][:, 1:]
        n1 = cKDTree(c1).query(c1, k + 1)[1][:, 1:]
        same = np.array([set(a) == set(b) for a, b in zip(n0, n1)])
        out["knn_%d_changed_frac" % k] = float(1 - same.mean())
        out["knn_%d_changed_frac_accepted" % k] = float(1 - same[acc.values[has]].mean()) if acc.any() else 0.0
    d0 = cKDTree(c0).query(c0, 2)[0][:, 1]
    d1 = cKDTree(c1).query(c1, 2)[0][:, 1]
    out["nn_distance_change_um"] = dict(median_abs=float(np.median(np.abs(d1 - d0))), p99_abs=float(np.percentile(np.abs(d1 - d0), 99)),
                                        min_nn_dist_stage2=float(d0.min()), min_nn_dist_refined=float(d1.min()))
    return out


