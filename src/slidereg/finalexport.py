"""Final registered export: stage-2 masks, per-cell shifts with topology-constrained relaxation, one SpatialData zarr.

The tissue transform T (base -> stage 1 -> stage 2, Xenium um -> target um) is stored and is not re-estimated. On top of it
every Xenium cell may get its own residual translation t (target um) from the cell-anchor matcher (``cellanchor``, frozen
gates). Shifts are applied only if the slide passes the null control (real proposals pass the contrast gate at least
``null_ratio_min`` times as often as the same proposals rotated by a random angle); otherwise final = stage 2.

Masks (all on the TARGET pixel grid, values = Xenium ``label_id`` = row index + 1 of ``cells.parquet``, never renumbered):

* ``stage2``: target pixel q takes the canonical Xenium label at T^-1(q) (nearest neighbour).
* ``final``: a shifted cell c claims the pixels q with canonical label c at T^-1(q - t_c) (one resampling from the original
  mask, so t = 0 gives stage 2 exactly); unshifted cells claim their stage-2 pixels. Pixels with one claimant keep it.
  Pixels with several: a claimant's own nucleus pixel is protected, else the deepest claimant (Euclidean distance to the
  edge of its own translated mask) wins, ties go to the nearest nucleus centroid. Gaps (covered at stage 2, unclaimed
  now) within ``min(r_gap_um, r_allow_um)`` of a final cell go to the nearest one (ties: nucleus distance); stage-2
  background is never filled. A cell that ends up empty, without its nucleus, or in more pieces than at stage 2 is
  repaired by reverting the responsible shifted cell(s) to stage 2, iterating up to ``max_iter``; cells still broken are
  flagged, never dropped.

Everything is processed in independent windows ("clusters" of shifted cells and the cells they touch); outside them
final = stage 2 by construction. Every changed pixel is recorded (``qc/changed_pixels_*.parquet``).
"""
from __future__ import annotations

import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

FINAL = dict(r_gap_um=1.0, r_allow_um=1.0, max_iter=10, null_ratio_min=2.0, area_flag=0.2, top_frac=0.005,
             contrast_fail_quantile=0.05, n_rois=8, roi_um=40.0, seed=0, tile_px=4096, step_px=16,
             qc_windows=800, qc_win_um=60.0, qc_roi_um=120.0, qc_outline_panels=6,
             scale_factors=(2, 2, 2, 2), in_px_um=0.2125, margin_um=100.0)
KIND = dict(unchanged=0, moved=1, overlap=2, gap=3, vacated=4)        # codes of the per-pixel change map
WORK_CHUNK = 512


# ===================================================================================== window-level relaxation (pure)
def _crop_slices(mask):
    rr, cc = np.nonzero(mask)
    return slice(rr.min(), rr.max() + 1), slice(cc.min(), cc.max() + 1)


def _depth(mask):
    """Distance (px) of each pixel of ``mask`` to the nearest pixel outside it (1 on the edge)."""
    from scipy.ndimage import distance_transform_edt

    return distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1]


def _n_parts(mask):
    from scipy.ndimage import label

    return int(label(mask)[1]) if mask.any() else 0                     # 4-connectivity, as the polygons


def _count(lab):
    u, n = np.unique(lab, return_counts=True)
    return dict(zip(u.tolist(), n.tolist()))


def _resolve(S, N, moved, nuc_rc, r_px):
    """One relaxation pass. Returns F, FN, kind map, per-label pixel counters (dicts)."""
    from scipy.ndimage import label as cc_label

    shape, size = S.shape, S.size
    shifted = np.fromiter(moved, np.int64, len(moved))
    U = np.where(np.isin(S, shifted), 0, S)
    UN = np.where(np.isin(N, shifted), 0, N)
    idx = [np.flatnonzero(U)]
    lab = [U.ravel()[idx[0]].astype(np.int64)]
    prot = [UN.ravel()[idx[0]] == lab[0]]
    for c, (r0, c0, cm, nm) in moved.items():                         # translated masks of the shifted cells
        rr, cc = np.nonzero(cm)
        inside = nm[rr, cc]
        rr, cc = rr + r0, cc + c0
        ok = (rr >= 0) & (cc >= 0) & (rr < shape[0]) & (cc < shape[1])
        idx.append(rr[ok] * shape[1] + cc[ok])
        lab.append(np.full(ok.sum(), c, np.int64))
        prot.append(inside[ok])
    idx, lab, prot = np.concatenate(idx), np.concatenate(lab), np.concatenate(prot)
    n_claims = np.bincount(idx, minlength=size)
    contested = n_claims[idx] > 1
    depth = np.zeros(len(idx))
    ndist = np.full(len(idx), np.inf)
    for c in np.unique(lab[contested]):                                # depth only where it decides something
        m = contested & (lab == c)
        own = np.zeros(size, bool)
        own[idx[lab == c]] = True
        own = own.reshape(shape)
        sl = _crop_slices(own)
        r, k = np.divmod(idx[m], shape[1])
        depth[m] = _depth(own[sl])[r - sl[0].start, k - sl[1].start]
        if c in nuc_rc:
            ndist[m] = np.hypot(r - nuc_rc[c][0], k - nuc_rc[c][1])
    # protected (own nucleus) > deeper inside its own translated mask > nearer nucleus; winner = last record
    order = np.lexsort((-ndist, depth, prot, idx))
    last = np.r_[idx[order][1:] != idx[order][:-1], True]
    w = order[last]
    F = np.zeros(size, np.uint32)
    FN = np.zeros(size, np.uint32)
    F[idx[w]] = lab[w]
    wp = w[prot[w]]
    FN[idx[wp]] = lab[wp]
    F, FN = F.reshape(shape), FN.reshape(shape)
    lost = contested & (F.ravel()[idx] != lab)
    stats = dict(claim=_count(lab), lost_overlap=_count(lab[lost]), won_overlap=_count(lab[contested & ~lost]))
    kind = np.zeros(shape, np.uint8)
    kind.ravel()[idx[contested]] = KIND["overlap"]
    # gaps: covered at stage 2, unclaimed now -> nearest final cell within r_px (ties: nucleus distance); never the cell
    # that vacated the pixel (it moved away on purpose; refilling its trailing edge would grow it instead of moving it)
    gr, gc = np.nonzero((S > 0) & (F == 0))
    owner = S[gr, gc].astype(np.int64)
    best_l = np.zeros(len(gr), np.int64)
    if len(gr) and r_px >= 1:
        best_d = np.full(len(gr), np.inf)
        best_n = np.full(len(gr), np.inf)
        R = int(np.floor(r_px))
        offs = sorted((dy * dy + dx * dx, dy, dx) for dy in range(-R, R + 1) for dx in range(-R, R + 1)
                      if 0 < dy * dy + dx * dx <= r_px * r_px)
        for _, dy, dx in offs:
            rr, cc = gr + dy, gc + dx
            ok = (rr >= 0) & (cc >= 0) & (rr < shape[0]) & (cc < shape[1])
            cand = np.zeros(len(gr), np.int64)
            cand[ok] = F[rr[ok], cc[ok]]
            nd = np.full(len(gr), np.inf)
            for c in np.unique(cand[cand > 0]):
                if c in nuc_rc:
                    m = cand == c
                    nd[m] = np.hypot(gr[m] - nuc_rc[c][0], gc[m] - nuc_rc[c][1])
            d = np.hypot(dy, dx)
            better = (cand > 0) & (cand != owner) & ((d < best_d) | ((d == best_d) & (nd < best_n)))
            best_l[better], best_d[better], best_n[better] = cand[better], d, nd[better]
    filled = best_l > 0
    F[gr[filled], gc[filled]] = best_l[filled]
    # a gained gap pixel must be connected (4-neighbours) to the body of its cell; islands stay background
    for c in np.unique(best_l[filled]):
        m = F == c
        sl = _crop_slices(m)
        comp = cc_label(m[sl])[0]
        gained = np.zeros(m.shape, bool)
        gained[gr[best_l == c], gc[best_l == c]] = True
        island = (comp > 0) & ~np.isin(comp, np.unique(comp[m[sl] & ~gained[sl]]))
        rr, cc = np.nonzero(island)
        F[rr + sl[0].start, cc + sl[1].start] = 0
    best_l[F[gr, gc] == 0] = 0
    filled = best_l > 0
    kind[gr[filled], gc[filled]] = KIND["gap"]
    stats["gap"] = _count(best_l[filled])
    kind[((F != S) | (FN != N)) & (kind == 0)] = KIND["moved"]
    kind[(S > 0) & (F == 0)] = KIND["vacated"]
    return F, FN, kind, stats


def relax_window(S, N, moved, nuc_rc0, shifts_px, r_px, max_iter=10):
    """Topology-constrained relaxation inside one window.

    S, N: stage-2 cell / nucleus labels (2D; a nucleus carries its cell's label). moved: {label: (r0, c0, cell_mask,
    nucleus_mask)}: the translated masks of the shifted cells (bool crops placed at window row r0, col c0). nuc_rc0:
    {label: (row, col)} stage-2 nucleus centroids (window px); shifts_px: {label: (dy, dx)} of the shifted cells (the
    centroids used for tie-breaks move with them). r_px: gap radius (px) = min(r_gap, r_allow).

    Returns dict(F, FN, kind, stats, reverted={label: reason}, unresolved={label: reason}, moved=set of labels whose
    shift stands)."""
    from scipy.ndimage import binary_dilation

    moved = dict(moved)
    reverted, broken, parts0 = {}, {}, {}
    for it in range(max_iter + 1):
        nuc_rc = {k: (v[0] + shifts_px[k][0], v[1] + shifts_px[k][1]) if k in moved else v for k, v in nuc_rc0.items()}
        F, FN, kind, stats = _resolve(S, N, moved, nuc_rc, r_px)
        ch = kind > 0
        cand = np.union1d(np.union1d(S[ch], F[ch]), np.fromiter(moved, np.int64, len(moved)))
        broken = {}
        for c in cand[cand > 0].tolist():
            fin = F == c
            if not fin.any():
                broken[c] = "empty_cell"
            elif (N == c).any() and not (FN == c).any():
                broken[c] = "lost_nucleus"
            else:
                if c not in parts0:
                    st = S == c
                    parts0[c] = _n_parts(st[_crop_slices(st)]) if st.any() else 1
                if _n_parts(fin[_crop_slices(fin)]) > max(parts0[c], 1):
                    broken[c] = "split"
        if not broken or it == max_iter:
            break
        culprits = set()
        for c in broken:
            if c in moved:                                             # a shifted cell broke: undo its own shift
                culprits.add(c)
                continue
            took = [k for k in np.unique(F[(S == c) & (F != c)]).tolist() if k in moved]
            if not took:                                               # else the shifted cells right next to it
                ring = binary_dilation(S == c, iterations=2)
                took = [k for k, mv in moved.items() if _touches(ring, mv)]
            culprits.update(took)
        if not culprits:
            break
        for c in culprits:
            reverted[c] = "self_" + broken[c] if c in broken else "broke_neighbour"
            moved.pop(c)
    return dict(F=F, FN=FN, kind=kind, stats=stats, reverted=reverted, unresolved=broken, moved=set(moved))


def _touches(ring, mv):
    r0, c0, cm, _ = mv
    h, w = cm.shape
    a0, b0 = max(r0, 0), max(c0, 0)
    a1, b1 = min(r0 + h, ring.shape[0]), min(c0 + w, ring.shape[1])
    if a1 <= a0 or b1 <= b0:
        return False
    return bool((ring[a0:a1, b0:b1] & cm[a0 - r0:a1 - r0, b0 - c0:b1 - c0]).any())


# ========================================================================================== slide-level passes
def _zopen(path, shape, dtype=np.uint32, chunk=WORK_CHUNK, **attrs):
    import zarr

    z = zarr.open(str(path), mode="w", shape=shape, chunks=(chunk, chunk), dtype=dtype)
    z.attrs.update(attrs)
    return z


def _tiles(shape, tile):
    return [(r, c) for r in range(0, shape[0], tile) for c in range(0, shape[1], tile)]


class LabelStats:
    """Pixel count, centroid (px, target grid) and bounding box of every label (index = label_id), merged over tiles."""

    def __init__(self, n):
        self.n_px = np.zeros(n + 1)
        self.sr, self.sc = np.zeros(n + 1), np.zeros(n + 1)
        self.r0 = np.full(n + 1, np.iinfo(np.int64).max)
        self.c0 = self.r0.copy()
        self.r1 = np.full(n + 1, -1)
        self.c1 = self.r1.copy()

    @staticmethod
    def tile(lab, r0, c0):
        """Per-tile partial statistics (thread-safe: no shared state)."""
        from scipy.ndimage import find_objects

        if not lab.any():
            return None
        n = int(lab.max())
        cnt = np.bincount(lab.ravel(), minlength=n + 1)
        ids = np.nonzero(cnt[1:])[0] + 1
        rr, cc = np.nonzero(lab)
        lk = lab[rr, cc]
        sr = np.bincount(lk, weights=rr + r0 + .5, minlength=n + 1)[ids]
        sc = np.bincount(lk, weights=cc + c0 + .5, minlength=n + 1)[ids]
        sl = find_objects(lab.astype(np.int64))
        bb = np.array([(sl[k - 1][0].start, sl[k - 1][0].stop, sl[k - 1][1].start, sl[k - 1][1].stop) for k in ids])
        return ids, cnt[ids], sr, sc, bb + np.array([r0, r0, c0, c0])

    def add(self, part):
        if part is None:
            return
        ids, cnt, sr, sc, bb = part
        self.n_px[ids] += cnt
        self.sr[ids] += sr
        self.sc[ids] += sc
        np.minimum.at(self.r0, ids, bb[:, 0])
        np.maximum.at(self.r1, ids, bb[:, 1])
        np.minimum.at(self.c0, ids, bb[:, 2])
        np.maximum.at(self.c1, ids, bb[:, 3])

    def frame(self, prefix, px_um):
        import pandas as pd

        with np.errstate(invalid="ignore", divide="ignore"):
            y, x = self.sr / self.n_px, self.sc / self.n_px
        d = pd.DataFrame({f"{prefix}_n_px": self.n_px, f"{prefix}_area_um2": self.n_px * px_um ** 2,
                          f"{prefix}_x_px": x, f"{prefix}_y_px": y, f"{prefix}_x_um": x * px_um, f"{prefix}_y_um": y * px_um})
        return d.iloc[1:].reset_index(drop=True)

    def bbox(self):
        return np.column_stack([self.r0, self.r1, self.c0, self.c1])


def warp_stage2(res, canonical_dir, xen_img, shape, px_um, work, n_cells, workers=None, tile=4096, step_px=16):
    """Stage-2 cell / nucleus labels (nearest neighbour from the canonical Xenium masks) and the Xenium DAPI (bilinear,
    uint16) on the target grid: ``work/stage2_{cell,nucleus}.zarr``, ``work/xenium_dapi_stage2.zarr``, the inverse map
    (``work/inverse_map.npz``). Returns (LabelStats cell, LabelStats nucleus, inverse-map info)."""
    import zarr
    from scipy.ndimage import map_coordinates

    from .channels import resolve_channel_index
    from .codexmasks import interpolated_inverse_error, inverse_map

    xmap, ymap, inv = inverse_map(res, shape, px_um, step_px)
    inv["interpolated"] = interpolated_inverse_error(res, xmap, ymap, shape, px_um, step_px)
    np.savez(work / "inverse_map.npz", xmap=xmap, ymap=ymap, step_px=step_px, px_um=px_um)
    zc = zarr.open(str(Path(canonical_dir) / "canonical_cell_labels.zarr"), mode="r")
    zn = zarr.open(str(Path(canonical_dir) / "canonical_nucleus_labels.zarr"), mode="r")
    mpx = float(zc.attrs["pixel_size_um"])
    dci = resolve_channel_index("DAPI", xen_img.channel_names) if "DAPI" in xen_img.channel_names else 0
    note = "uint32 on the target pixel grid; value = Xenium label_id (row + 1 of cells.parquet); 0 = background"
    oc = _zopen(work / "stage2_cell.zarr", shape, pixel_size_um=px_um, note=note)
    on = _zopen(work / "stage2_nucleus.zarr", shape, pixel_size_um=px_um, note=note)
    od = _zopen(work / "xenium_dapi_stage2.zarr", shape, np.uint16, pixel_size_um=px_um,
                note="Xenium DAPI (morphology_focus level 0) through the stage-2 transform, bilinear")

    def do(job):
        r0, c0 = job
        r1, c1 = min(r0 + tile, shape[0]), min(c0 + tile, shape[1])
        rr, cc = np.meshgrid(np.arange(r0, r1) / step_px, np.arange(c0, c1) / step_px, indexing="ij")
        X = map_coordinates(xmap, [rr, cc], order=1, mode="nearest")
        Y = map_coordinates(ymap, [rr, cc], order=1, mode="nearest")
        del rr, cc
        xi, yi = np.floor(X / mpx).astype(np.int64), np.floor(Y / mpx).astype(np.int64)
        ok = (xi >= 0) & (yi >= 0) & (xi < zc.shape[1]) & (yi < zc.shape[0])
        if not ok.any():
            return None, None
        a0, a1, b0, b1 = yi[ok].min(), yi[ok].max() + 1, xi[ok].min(), xi[ok].max() + 1
        yy, xx = np.clip(yi - a0, 0, a1 - a0 - 1), np.clip(xi - b0, 0, b1 - b0 - 1)
        cell = np.where(ok, np.asarray(zc[a0:a1, b0:b1])[yy, xx], 0).astype(np.uint32)
        nuc = np.where(ok, np.asarray(zn[a0:a1, b0:b1])[yy, xx], 0).astype(np.uint32)
        oc[r0:r1, c0:c1], on[r0:r1, c0:c1] = cell, nuc
        # DAPI: bilinear at the same inverse positions (pixel centres)
        u, v = X / xen_img.px_um - .5, Y / xen_img.px_um - .5
        inside = (u > -1) & (v > -1) & (u < xen_img.shape[1]) & (v < xen_img.shape[0])
        if inside.any():
            g0, g1 = max(int(np.floor(v[inside].min())) - 1, 0), min(int(np.ceil(v[inside].max())) + 2, xen_img.shape[0])
            h0, h1 = max(int(np.floor(u[inside].min())) - 1, 0), min(int(np.ceil(u[inside].max())) + 2, xen_img.shape[1])
            win = np.asarray(xen_img.data[dci, g0:g1, h0:h1], dtype=np.float32)
            val = map_coordinates(win, [v - g0, u - h0], order=1, mode="constant", cval=0.0)
            od[r0:r1, c0:c1] = np.clip(np.rint(np.where(inside, val, 0)), 0, 65535).astype(np.uint16)
        return LabelStats.tile(cell, r0, c0), LabelStats.tile(nuc, r0, c0)

    sc, sn = LabelStats(n_cells), LabelStats(n_cells)
    jobs = _tiles(shape, tile)
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, (a, b) in enumerate(ex.map(do, jobs)):
            sc.add(a)
            sn.add(b)
            if (k + 1) % 20 == 0:
                log.info("stage-2 warp tile %d/%d", k + 1, len(jobs))
    return sc, sn, inv


# ------------------------------------------------------------------------------------------------- shifts
def load_shifts(anchor_dir, res2, cell_ids, px_um, null_ratio_min):
    """Per-cell proposals of a ``cell_anchor`` run (rows aligned to ``cell_ids``) and the slide decision.

    The proposals must belong to this stage-2 transform: t is recomputed from the matcher shift s with ``res2``
    (t = T2(c - s) - T2(c)) and must agree with the stored t. Shifts are applied only if the null control passes."""
    import pandas as pd

    from .cellanchor import add_translation

    d = Path(anchor_dir)
    tab = pd.read_parquet(d / "cell_anchor.parquet")
    ind = json.loads((d / "independent.json").read_text())["null_control"]
    tab = tab.set_index("cell_id").reindex(cell_ids)
    q = tab[tab.sx_um.notna()].reset_index()
    t = add_translation(q.rename(columns={"tx_um": "tx_old", "ty_um": "ty_old"}), res2)
    dev = float(np.nanmax(np.hypot(t.tx_um - t.tx_old, t.ty_um - t.ty_old))) if len(t) else 0.0
    ratio = ind["frac_passing_contrast_gate_real"] / max(ind["frac_passing_contrast_gate_null"], 1e-12)
    decision = dict(anchor_dir=str(d), proposals_match_stage2=bool(dev < 1e-3), max_t_recompute_dev_um=dev,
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


# ------------------------------------------------------------------------------------------------ clusters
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
    fc = _zopen(work / "final_cell.zarr", shape, pixel_size_um=px, note=note)
    fn = _zopen(work / "final_nucleus.zarr", shape, pixel_size_um=px, note=note)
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
        for a, b in ex.map(do, _tiles(shape, tile)):
            sc.add(a)
            sn.add(b)
    return sc, sn


# ---------------------------------------------------------------------------------- owner tiles (whole cells)
def _owner_jobs(bbox, n_px, shape, tile, halo):
    """Each label belongs to the tile holding its box's top-left corner; the tile is read with ``halo`` extra rows / cols
    so every owned label lies inside it. Labels larger than ``halo`` are returned separately (read one by one)."""
    ids = np.nonzero(n_px > 0)[0]
    b = bbox[ids]
    big = ((b[:, 1] - b[:, 0]) > halo) | ((b[:, 3] - b[:, 2]) > halo)
    key = (b[:, 0] // tile) * 1_000_000 + b[:, 2] // tile
    jobs = []
    for k in np.unique(key[~big]):
        r0, c0 = int(k // 1_000_000) * tile, int(k % 1_000_000) * tile
        jobs.append(((r0, min(r0 + tile + halo, shape[0]), c0, min(c0 + tile + halo, shape[1])), ids[~big][key[~big] == k]))
    for i in ids[big]:
        jobs.append((tuple(int(v) for v in bbox[i]), np.array([i])))
    return jobs


def polygons_from_labels(z, bbox, n_px, cell_ids, state, tile=4096, halo=512, workers=None):
    """Exact pixel-edge outlines (``rasterio.features.shapes``, 4-connectivity) of every label of the mask ``z``, in
    target pixels (x = column, y = row, edge based). One feature per label: a Polygon, or a MultiPolygon if the mask is
    in several pieces (``n_parts``). Columns: label_id, cell_id, state, n_parts, geometry."""
    import geopandas as gpd
    import shapely
    from rasterio import features
    from rasterio.transform import Affine

    def do(job):
        (r0, r1, c0, c1), owned = job
        lab = np.asarray(z[r0:r1, c0:c1]).astype(np.int32)
        flag = np.zeros(int(lab.max()) + 1, bool)
        flag[owned[owned <= lab.max()]] = True
        geoms = {}
        for g, v in features.shapes(lab, mask=flag[lab], connectivity=4, transform=Affine.translation(c0, r0)):
            geoms.setdefault(int(v), []).append(shapely.geometry.shape(g))
        return [(k, gs[0] if len(gs) == 1 else shapely.MultiPolygon(gs), len(gs)) for k, gs in geoms.items()]

    rows = []
    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for part in ex.map(do, _owner_jobs(bbox, n_px, z.shape, tile, halo)):
            rows.extend(part)
    lab = np.array([r[0] for r in rows], np.int64)
    gdf = gpd.GeoDataFrame(dict(label_id=lab, cell_id=np.asarray(cell_ids)[lab - 1], state=state,
                                n_parts=np.array([r[2] for r in rows], np.int16)), geometry=[r[1] for r in rows])
    gdf = gdf.sort_values("label_id")
    gdf.index = gdf.label_id.values
    return gdf


# ------------------------------------------------------------------------------------------- CODEX protein
def aggregate_protein(cell_z, nuc_z, image, bbox, n_px, n_cells, tile=4096, halo=512, workers=None):
    """Per label and compartment (nucleus = nucleus mask, cell = cell mask, cytoplasm = cell minus its own nucleus):
    pixel count and, for every channel of ``image`` (uint16), mean, sum and median over the compartment's pixels.
    Returns {compartment: dict(n_px=(n,), mean=(n, C), sum=(n, C), median=(n, C))} (row = label_id - 1)."""
    C = len(image.channel_names)
    out = {k: dict(n_px=np.zeros(n_cells), mean=np.full((n_cells, C), np.nan, np.float32),
                   sum=np.zeros((n_cells, C)), median=np.full((n_cells, C), np.nan, np.float32))
           for k in ("nucleus", "cell", "cytoplasm")}

    def do(job):
        (r0, r1, c0, c1), owned = job
        cell = np.asarray(cell_z[r0:r1, c0:c1])
        nuc = np.asarray(nuc_z[r0:r1, c0:c1])
        flag = np.zeros(n_cells + 1, bool)
        flag[owned] = True
        data = np.stack([np.asarray(image.data[ci, r0:r1, c0:c1]) for ci in range(C)])
        res = {}
        for comp, L in (("nucleus", nuc), ("cell", cell), ("cytoplasm", np.where(nuc == cell, 0, cell))):
            m = flag[L] & (L > 0)
            lk = L[m].astype(np.uint64)
            if len(lk) == 0:
                continue
            o = np.argsort(lk, kind="stable")
            ls = lk[o]
            starts = np.r_[0, np.flatnonzero(np.diff(ls)) + 1]
            cnt = np.diff(np.r_[starts, len(ls)])
            ids = ls[starts].astype(np.int64)
            S, M = np.zeros((len(ids), C)), np.zeros((len(ids), C), np.float32)
            for j in range(C):
                v = data[j][m]
                S[:, j] = np.add.reduceat(v[o].astype(np.float64), starts)
                srt = np.sort((lk << np.uint64(16)) | v.astype(np.uint64)) & np.uint64(0xFFFF)   # sorted within label
                M[:, j] = (srt[starts + (cnt - 1) // 2].astype(np.float32) + srt[starts + cnt // 2]) / 2
            res[comp] = (ids, cnt, S, M)
        return res

    with ThreadPoolExecutor(resolve_workers(workers)) as ex:
        for k, res in enumerate(ex.map(do, _owner_jobs(bbox, n_px, cell_z.shape, tile, halo))):
            for comp, (ids, cnt, S, M) in res.items():
                o = out[comp]
                o["n_px"][ids - 1], o["sum"][ids - 1], o["median"][ids - 1] = cnt, S, M
                o["mean"][ids - 1] = S / cnt[:, None]
            if (k + 1) % 20 == 0:
                log.info("protein aggregation job %d", k + 1)
    return out


# ---------------------------------------------------------------------------------------------- transcripts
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
    writer = None
    features = set()
    H, W = final_mask.shape

    def inside(mask, x, y, lab):
        c, r = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
        ok = (r >= 0) & (c >= 0) & (r < H) & (c < W)
        v = np.zeros(len(lab), np.uint32)
        v[ok] = mask[r[ok], c[ok]]
        return v == lab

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
            writer = pq.ParquetWriter(out_parquet, tb.schema, compression="zstd")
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


# --------------------------------------------------------------------------------------------- cell table + QC
def cell_table(cells, s2c, s2n, fc, fn, shifts, per, changed, tx_counts, polys_parts, px_um, p, samples=None):
    """One row per Xenium cell (cells.parquet order; label_id = row + 1): Xenium metadata, stage-2 and final masks,
    proposals, applied shifts, relaxation counters, transcript QC and flags."""
    import pandas as pd

    t = cells.reset_index(drop=True).copy()
    t.insert(0, "label_id", np.arange(1, len(t) + 1, dtype=np.uint32))
    t = pd.concat([t, s2c.frame("cell_stage2", px_um), s2n.frame("nucleus_stage2", px_um),
                   fc.frame("cell_final", px_um), fn.frame("nucleus_final", px_um), shifts], axis=1)
    per = per.drop_duplicates("label_id").set_index("label_id").reindex(t.label_id.values)
    t["shift_applied"] = per.shift_applied.fillna(False).astype(bool).values
    t["cluster_size"] = per.cluster_size.fillna(0).astype(int).values
    t["revert_reason"] = per.revert_reason.fillna("").values
    t["unresolved_reason"] = per.unresolved_reason.fillna("").values
    src = per.n_px_source.fillna(-1).values
    t["n_px_source"] = np.where(src >= 0, src, t.cell_stage2_n_px)            # translated mask, or stage 2
    for k in ("lost_overlap", "won_overlap", "gap_gained"):
        t[f"n_px_{k}"] = per[f"n_px_{k}"].fillna(0).astype(np.int64).values
        t[f"area_um2_{k}"] = t[f"n_px_{k}"] * px_um ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        t["frac_px_reassigned_overlap"] = t.n_px_lost_overlap / t.n_px_source
        t["frac_px_won_overlap"] = t.n_px_won_overlap / t.cell_final_n_px
        t["frac_px_gap_gained"] = t.n_px_gap_gained / t.cell_final_n_px
        t["frac_source_px_kept"] = (t.n_px_source - t.n_px_lost_overlap) / t.n_px_source
        t["frac_final_px_from_source"] = (t.n_px_source - t.n_px_lost_overlap) / t.cell_final_n_px
        t["cell_area_change"] = t.cell_final_n_px / t.cell_stage2_n_px - 1
        t["nucleus_area_change"] = t.nucleus_final_n_px / t.nucleus_stage2_n_px - 1
    moved_px = changed[changed.cell_stage2 != changed.cell_final]
    touched = np.union1d(moved_px.cell_stage2.values, moved_px.cell_final.values)
    t["cell_shifted"] = t.shift_applied & t.label_id.isin(touched)
    t["boundary_relaxed"] = (t.n_px_lost_overlap + t.n_px_won_overlap + t.n_px_gap_gained) > 0
    t["final_dx_um"] = np.where(t.shift_applied, t.anchor_dx_um, 0.0)
    t["final_dy_um"] = np.where(t.shift_applied, t.anchor_dy_um, 0.0)
    t = pd.concat([t, tx_counts], axis=1)
    t["n_parts_stage2"] = polys_parts["stage2"].reindex(t.label_id.values).fillna(0).astype(int).values
    t["n_parts_final"] = polys_parts["final"].reindex(t.label_id.values).fillna(0).astype(int).values
    if samples is not None:
        t["sample_id"], t["n_polygons"] = samples.sample_id.values, samples.n_polygons.values
    # nucleus-outline contrast at the final position (stage 2, or the applied shift); a cell fails when its contrast is
    # in the lowest ``contrast_fail_quantile`` of all measured cells (on the test slides that cut sits at contrast ~ 0)
    t["contrast_stage2"] = t.anchor_contrast_before
    t["contrast_final"] = np.where(t.shift_applied, t.anchor_contrast_after, t.anchor_contrast_before)
    t["contrast_percentile"] = t.contrast_final.rank(pct=True)
    thr = float(t.contrast_final.quantile(p["contrast_fail_quantile"]))
    t["qc_contrast_status"] = np.where(t.contrast_final.isna(), "not_measured", np.where(t.contrast_final < thr, "fail", "pass"))
    t.attrs["contrast_fail_threshold"] = thr
    big = (t.cell_area_change.abs() > p["area_flag"]) | (t.nucleus_area_change.abs() > p["area_flag"])
    flags = {"empty_cell_final": t.cell_final_n_px == 0,
             "empty_nucleus_final": (t.nucleus_final_n_px == 0) & (t.nucleus_stage2_n_px > 0),
             "multipart_final": t.n_parts_final > 1, "large_area_change": big,
             "reverted": t.revert_reason != "", "unresolved_topology": t.unresolved_reason != "",
             "low_contrast": t.qc_contrast_status == "fail"}
    for k, v in flags.items():
        t["flag_" + k] = v.values
    t["qc_flags"] = ["; ".join(k for k, v in zip(flags, vals) if v) for vals in zip(*[f.values for f in flags.values()])]
    return t


def refinement_qc(t, changed, decision, px_um, p):
    """The cell-level refinement QC (slide summary)."""
    acc, app, sh = t.cell_anchor_accepted, t.shift_applied, t.cell_shifted
    q = lambda s: dict(n=int(s.notna().sum()), median=float(s.median()), p90=float(s.quantile(.9)),
                       p99=float(s.quantile(.99)), max=float(s.max())) if s.notna().any() else None
    kinds = changed.kind.value_counts().reindex(range(5), fill_value=0)
    src = t.n_px_source.sum()
    kept = (t.n_px_source - t.n_px_lost_overlap).sum()
    r = dict(n_cells=int(len(t)), decision=decision,
             proposed=dict(n=int(t.cell_anchor_proposed.sum()), frac=float(t.cell_anchor_proposed.mean())),
             accepted=dict(n=int(acc.sum()), frac=float(acc.mean())),
             applied=dict(n=int(app.sum()), frac=float(app.mean()), reverted=int((acc & ~app & decision["apply_shifts"]).sum())),
             shifted_pixels_changed=dict(n=int(sh.sum()), frac=float(sh.mean())),
             shift_um_accepted=q(t.anchor_shift_um[acc]), shift_um_applied=q(t.anchor_shift_um[app]),
             contrast_applied=dict(before_median=float(t.anchor_contrast_before[app].median()) if app.any() else None,
                                   after_median=float(t.anchor_contrast_after[app].median()) if app.any() else None),
             rejection_reasons={k: int(v) for k, v in t.anchor_reason.value_counts().items()},
             pixels=dict(overlap_resolved=int(kinds[KIND["overlap"]]), overlap_resolved_um2=float(kinds[KIND["overlap"]] * px_um ** 2),
                         gap_filled=int(kinds[KIND["gap"]]), gap_filled_um2=float(kinds[KIND["gap"]] * px_um ** 2),
                         vacated_background=int(kinds[KIND["vacated"]]), moved=int(kinds[KIND["moved"]]),
                         frac_final_px_identical_to_source=float(kept / max(t.cell_final_n_px.sum(), 1)),
                         frac_source_px_kept=float(kept / max(src, 1))),
             boundary_relaxed=int(t.boundary_relaxed.sum()),
             area_change_cell=q(t.cell_area_change[t.boundary_relaxed | sh]),
             area_change_nucleus=q(t.nucleus_area_change[t.boundary_relaxed | sh]),
             flags={c[5:]: int(t[c].sum()) for c in t.columns if c.startswith("flag_")},
             retained_cells=dict(stage2=int((t.cell_stage2_n_px > 0).sum()), final=int((t.cell_final_n_px > 0).sum())),
             lost_cell_ids=t.cell_id[(t.cell_stage2_n_px > 0) & (t.cell_final_n_px == 0)].tolist(),
             empty_nucleus_cell_ids=t.cell_id[t.flag_empty_nucleus_final].tolist())
    c = t.contrast_final
    r["contrast_qc"] = dict(quantile=p["contrast_fail_quantile"], threshold=t.attrs.get("contrast_fail_threshold"),
                            n_measured=int(c.notna().sum()), n_fail=int((t.qc_contrast_status == "fail").sum()),
                            n_not_measured=int((t.qc_contrast_status == "not_measured").sum()),
                            frac_contrast_below_0=float((c[c.notna()] < 0).mean()),
                            median_stage2=float(t.contrast_stage2.median()), median_final=float(c.median()))
    return r


# --------------------------------------------------------------------------------------------------- SpatialData
def target_dask(path, kind=None):
    """Level 0 of the target image as a (C, Y, X) dask array, exactly as stored in the file (no resampling)."""
    import dask.array as da
    import tifffile
    import zarr

    tf = tifffile.TiffFile(str(path))
    s = tf.series[0]
    a = da.from_zarr(zarr.open(s.aszarr(level=0), mode="r"))
    if s.axes in ("YXS", "YXC"):
        a = a.transpose(2, 0, 1)
    elif s.axes == "YX":
        a = a[None]
    return a.rechunk((1, 1024, 1024))


def digest(arr, rows=2048):
    """sha256 of a (C, Y, X) array (zarr or dask), read in row bands: the same value means the same pixels."""
    import hashlib

    h = hashlib.sha256()
    for r in range(0, arr.shape[1], rows):
        band = arr[:, r:r + rows]
        band = band.compute() if hasattr(band, "compute") else np.asarray(band)
        h.update(np.ascontiguousarray(band).tobytes())
    return h.hexdigest()


def write_spatialdata(path, target, channels, work, adata, protein, polygons, points_parquet, features, px_um, scale_factors,
                      meta):
    """One SpatialData zarr. Coordinate systems: ``global`` = target pixels (identity), ``um`` = target um."""
    import dask.array as da
    import dask.dataframe as dd
    import pandas as pd
    import spatialdata as sd
    from spatialdata.models import Image2DModel, Labels2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import Identity, Scale

    tr = {"global": Identity(), "um": Scale([px_um, px_um], axes=("x", "y"))}
    sf = list(scale_factors)
    images = dict(
        target=Image2DModel.parse(target, dims=("c", "y", "x"), c_coords=list(channels), transformations=tr,
                                  scale_factors=sf, chunks=(1, 1024, 1024)),
        xenium_dapi_stage2=Image2DModel.parse(da.from_zarr(str(work / "xenium_dapi_stage2.zarr"))[None], dims=("c", "y", "x"),
                                              c_coords=["DAPI"], transformations=tr, scale_factors=sf, chunks=(1, 1024, 1024)))
    labels = {f"{k}_{s}": Labels2DModel.parse(da.from_zarr(str(work / f"{s}_{k}.zarr")), dims=("y", "x"), transformations=tr,
                                              scale_factors=sf, chunks=(1024, 1024))
              for s in ("stage2", "final") for k in ("cell", "nucleus")}
    shapes = {name: ShapesModel.parse(g, transformations=tr) for name, g in polygons.items()}
    pts = dd.read_parquet(str(points_parquet))
    pts["feature_name"] = pts.feature_name.astype(str).astype(pd.CategoricalDtype(features))   # known categories
    points = dict(transcripts=PointsModel.parse(pts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                instance_key="label_id", transformations=tr, sort=True))
    tables = {}
    adata.obs["region"] = pd_cat("cell_final", adata.n_obs)
    tables["table"] = TableModel.parse(adata, region="cell_final", region_key="region", instance_key="label_id")
    if protein is not None:
        protein.obs["region"] = pd_cat("cell_final", protein.n_obs)
        tables["codex_protein"] = TableModel.parse(protein, region="cell_final", region_key="region", instance_key="label_id")
    sdata = sd.SpatialData(images=images, labels=labels, shapes=shapes, points=points, tables=tables)
    sdata.write(str(path), overwrite=True)
    (Path(path) / "slidereg_final_export.json").write_text(json.dumps(meta, indent=1, default=str))
    return sdata


def pd_cat(value, n):
    import pandas as pd

    return pd.Categorical([value] * n)


def protein_anndata(protein, channels, cell_ids):
    """CODEX aggregates as AnnData: X = whole-cell mean; layers ``<compartment>_<stat>``; obs = pixel counts."""
    import anndata as ad
    import pandas as pd

    obs = pd.DataFrame(dict(cell_id=np.asarray(cell_ids), label_id=np.arange(1, len(cell_ids) + 1, dtype=np.uint32)))
    for comp, d in protein.items():
        obs[f"{comp}_n_px"] = d["n_px"]
    obs.index = obs.cell_id.astype(str).values
    a = ad.AnnData(X=protein["cell"]["mean"].astype(np.float32), obs=obs, var=pd.DataFrame(index=list(channels)))
    for comp, d in protein.items():
        for stat in ("mean", "sum", "median"):
            a.layers[f"{comp}_{stat}"] = np.asarray(d[stat], np.float32 if stat != "sum" else np.float64)
    return a


def protein_frame(protein, channels, prefix=""):
    """Wide table (one row per label, row = label_id - 1) of the protein aggregates, for QC parquet files."""
    import pandas as pd

    cols = {}
    for comp, d in protein.items():
        cols[f"{prefix}{comp}_n_px"] = d["n_px"]
        for stat in ("mean", "sum", "median"):
            for j, ch in enumerate(channels):
                cols[f"{prefix}{comp}_{stat}_{ch}"] = d[stat][:, j]
    return pd.DataFrame(cols)


def nuclear_enrichment(protein, channels, marker="DAPI"):
    """median over cells of log2((nucleus mean + 1) / (cytoplasm mean + 1)) for one marker (rises when the nucleus mask
    sits on the nuclei)."""
    j = list(channels).index(marker)
    e = np.log2((protein["nucleus"]["mean"][:, j] + 1) / (protein["cytoplasm"]["mean"][:, j] + 1))
    e = e[np.isfinite(e)]
    return dict(marker=marker, median=float(np.median(e)), mean=float(np.mean(e)), n=int(len(e)))


# ---------------------------------------------------------------------------------------------- sample archives
def _split_points(points_parquet, boxes, out_dir):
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


def export_sample_archives(zpath, out_dir, slide, sample_polys, t, res2, px_um, p, points_parquet, features, workers=None):
    """One ``<slide>__<sample>.zarr.tar.gz`` per sample polygon, cut from the whole-slide zarr: every element cropped to
    the polygon's box (+ ``margin_um``) on the target grid (``spatialdata.bounding_box_query``; labels and transcripts
    in the box are kept as they are), the tables and cell polygons reduced to the sample's cells (centroid in the
    polygon), and the sample polygon added. Existing archives are kept. Returns one summary row per sample."""
    import geopandas as gpd
    import pandas as pd
    import shapely
    import spatialdata as sd
    from spatialdata.models import ShapesModel
    from spatialdata.transformations import Identity, Scale

    from .archive import build_zarr_targz

    import dask.dataframe as dd
    from spatialdata.models import PointsModel

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    whole, rows = None, []
    tr = {"global": Identity(), "um": Scale([px_um, px_um], axes=("x", "y"))}
    polys_px, boxes = {}, {}
    for name, poly in sample_polys.items():
        polys_px[name] = shapely.transform(poly, lambda xy: np.column_stack(res2.to_moving_um(xy[:, 0], xy[:, 1])) / px_um)
        x0, y0, x1, y1 = polys_px[name].bounds
        m = p["margin_um"] / px_um
        boxes[name] = [x0 - m, y0 - m, x1 + m, y1 + m]
    pdir = Path(points_parquet).parent / "sample_points"
    todo = {k: b for k, b in boxes.items() if not (out_dir / f"{slide}__{k}.zarr.tar.gz").exists()}
    if todo and not pdir.exists():
        _split_points(points_parquet, boxes, pdir.with_name("sample_points_tmp"))      # all samples, one pass
        pdir.with_name("sample_points_tmp").rename(pdir)
    for name, poly_px in polys_px.items():
        f = out_dir / f"{slide}__{name}.zarr.tar.gz"
        box = boxes[name]
        q = t[t.sample_id == name]
        rows.append(dict(sample_id=name, file=f.name, n_cells=int(len(q)), n_shifted=int(q.cell_shifted.sum()),
                         n_low_contrast=int((q.qc_contrast_status == "fail").sum()),
                         frac_low_contrast=float((q.qc_contrast_status == "fail").mean()) if len(q) else None,
                         box_px=[round(v) for v in box]))
        if f.exists():
            continue
        if whole is None:
            if zpath is None or not Path(zpath).exists():
                raise FileNotFoundError(f"{zpath} is needed to cut the missing sample archive {f.name}")
            whole = sd.read_zarr(str(zpath))
            whole = whole.subset([k for k in whole.images] + [k for k in whole.labels] + [k for k in whole.shapes]
                                 + [k for k in whole.tables])                     # points come from the split files
        crop = sd.bounding_box_query(whole, axes=("x", "y"), min_coordinate=box[:2], max_coordinate=box[2:],
                                     target_coordinate_system="global", filter_table=False)
        if (pdir / f"{name}.parquet").exists():
            pts = dd.read_parquet(str(pdir / f"{name}.parquet"))
            pts["feature_name"] = pts.feature_name.astype(str).astype(pd.CategoricalDtype(features))
            crop.points["transcripts"] = PointsModel.parse(pts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                           instance_key="label_id", transformations=tr, sort=True)
        keep = set(q.label_id.tolist())
        for k in list(crop.tables):
            tb = crop.tables[k]
            crop.tables[k] = tb[tb.obs.label_id.isin(keep).values].copy()
        for k in list(crop.shapes):
            crop.shapes[k] = crop.shapes[k][crop.shapes[k].label_id.isin(keep)]
        crop.shapes["sample_polygon"] = ShapesModel.parse(
            gpd.GeoDataFrame({"sample_id": [name]}, geometry=[polys_px[name]], index=[name]), transformations=tr)
        meta = dict(json.loads((Path(zpath) / "slidereg_final_export.json").read_text()), sample_id=name, box_px=box,
                    cell_assignment="first sample polygon containing the Xenium cell centroid")

        def build(zdir, crop=crop, meta=meta):
            crop.write(str(zdir))
            (Path(zdir) / "slidereg_final_export.json").write_text(json.dumps(meta, indent=1, default=str))

        build_zarr_targz(build, f, workers=workers)
        log.info("sample %s: %d cells -> %s", name, len(q), f.name)
    pd.DataFrame(rows).to_csv(out_dir / f"{slide}__samples.csv", index=False)
    return rows


# ------------------------------------------------------------------------------------------------- ROI figures
def select_rois(t, changed, shape, px_um, p):
    """8 ROIs of ``roi_um``: 2 most shifted cells, 2 most overlap pixels resolved, 2 most gap pixels filled, 1 with a
    reverted / unresolved cell, 1 random control (good tile, >= 20 cells, nothing changed). Fixed seed."""
    import pandas as pd

    w = int(round(p["roi_um"] / px_um))
    key = lambda r, c: (np.asarray(r) // w).astype(np.int64) * 1_000_000 + (np.asarray(c) // w).astype(np.int64)
    ok = t.cell_stage2_n_px > 0
    kc = pd.Series(key(t.cell_stage2_y_px[ok], t.cell_stage2_x_px[ok]), index=t.index[ok])
    by_kind = lambda k: changed[changed.kind == k].pipe(lambda c: c.groupby(key(c.row, c.col)).size())
    score = dict(shifts=t.cell_shifted[ok].groupby(kc).sum(), overlap=by_kind(KIND["overlap"]), gap=by_kind(KIND["gap"]),
                 flagged=(t.flag_reverted | t.flag_unresolved_topology)[ok].groupby(kc).sum())
    chosen, rois = set(), []
    for name, why, n in (("shifts", "most cells shifted", 2), ("overlap", "most overlap resolved", 2),
                         ("gap", "most gap filled", 2), ("flagged", "reverted / flagged cell", 1)):
        s = score[name].sort_values(ascending=False)
        s = s[(s > 0) & ~s.index.isin(list(chosen))]
        for k in s.index[:n]:
            chosen.add(int(k))
            rois.append(dict(key=int(k), reason=why, score=float(s[k])))
    n_cells = kc.groupby(kc).size()
    good = (t.tile_class[ok] == "good").groupby(kc).mean()
    touched = set(score["overlap"].index) | set(score["gap"].index) | set(score["shifts"][score["shifts"] > 0].index)
    ctrl = [k for k in n_cells.index if n_cells[k] >= 20 and good.get(k, 0) > 0.5 and k not in touched and k not in chosen]
    if ctrl:
        k = int(np.random.default_rng(p["seed"]).choice(ctrl))
        rois.append(dict(key=k, reason="random control (good tile, unchanged)", score=0.0))
    for r in rois:
        r0, c0 = (r["key"] // 1_000_000) * w, (r["key"] % 1_000_000) * w
        r["window_px"] = [int(r0), int(min(r0 + w, shape[0])), int(c0), int(min(c0 + w, shape[1]))]
    return rois


def _norm(a):
    a = a.astype(np.float32)
    lo, hi = np.percentile(a, [1, 99.5])
    return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1)


def draw_rois(rois, target_img, nuclear_channel, work, t, changed, px_um, out_png):
    """One row per ROI: target + stage-2 outlines | target + final outlines + shift arrows | change map | Xenium DAPI
    (green) on the target nuclear channel (magenta); a small table of the shifted cells (contrast before -> after)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import zarr
    from matplotlib.colors import ListedColormap
    from skimage.segmentation import find_boundaries

    z = {k: zarr.open(str(work / f"{k}.zarr"), mode="r") for k in
         ("stage2_cell", "stage2_nucleus", "final_cell", "final_nucleus", "xenium_dapi_stage2")}
    fig, axes = plt.subplots(len(rois), 5, figsize=(22, 4.4 * len(rois)), gridspec_kw=dict(width_ratios=[1, 1, 1, 1, .9]))
    axes = np.atleast_2d(axes)
    cmap = ListedColormap([(0, 0, 0, 0), (0.2, 0.6, 1, .8), (1, 0.2, 0.2, .9), (0.1, 0.9, 0.3, .9), (1, 0.85, 0, .9)])
    for row, roi in zip(axes, rois):
        r0, r1, c0, c1 = roi["window_px"]
        img = np.asarray(target_img.data[:, r0:r1, c0:c1])
        base = np.moveaxis(img, 0, -1) if target_img.rgb else _norm(img[target_img.channel_names.index(nuclear_channel)])
        nuc_t = _norm(target_img.read(nuclear_channel, r0, r1, c0, c1))
        S, N, F, FN = (np.asarray(z[k][r0:r1, c0:c1]) for k in ("stage2_cell", "stage2_nucleus", "final_cell", "final_nucleus"))
        cm = "gray" if base.ndim == 2 else None
        for ax, (C, Nn, title) in zip(row[:2], ((S, N, "stage 2"), (F, FN, "final"))):
            ax.imshow(base, cmap=cm)
            ax.imshow(np.ma.masked_where(~find_boundaries(C, mode="inner"), np.ones_like(C)), cmap=ListedColormap(["yellow"]), alpha=.9)
            ax.imshow(np.ma.masked_where(~find_boundaries(Nn, mode="inner"), np.ones_like(Nn)), cmap=ListedColormap(["cyan"]), alpha=.9)
            ax.set_title(f"{title}: cells (yellow), nuclei (cyan)")
        q = t[t.cell_shifted & t.cell_stage2_y_px.between(r0, r1) & t.cell_stage2_x_px.between(c0, c1)]
        row[1].quiver(q.cell_stage2_x_px - c0, q.cell_stage2_y_px - r0, q.final_dx_um / px_um, q.final_dy_um / px_um,
                      angles="xy", scale_units="xy", scale=1, color="red", width=.006)
        row[1].set_xlim(-.5, c1 - c0 - .5)
        row[1].set_ylim(r1 - r0 - .5, -.5)
        kind = np.zeros(S.shape, np.uint8)
        ch = changed[changed.row.between(r0, r1 - 1) & changed.col.between(c0, c1 - 1)]
        kind[ch.row - r0, ch.col - c0] = ch.kind
        row[2].imshow(base, cmap=cm)
        row[2].imshow(kind, cmap=cmap, vmin=0, vmax=4, interpolation="nearest")
        row[2].set_title("moved (blue) overlap (red) gap (green) vacated (yellow)")
        dapi = _norm(np.asarray(z["xenium_dapi_stage2"][r0:r1, c0:c1]))
        row[3].imshow(np.dstack([nuc_t, dapi, nuc_t]))
        row[3].set_title(f"Xenium DAPI (green) vs target {nuclear_channel} (magenta)")
        for ax in row[:4]:
            ax.set_xticks([])
            ax.set_yticks([])
        row[0].set_ylabel(f"{roi['reason']}\nrows {r0}-{r1}, cols {c0}-{c1}", fontsize=9)
        row[4].axis("off")
        lines = [f"{len(q)} shifted cells; overlap px {int((ch.kind == KIND['overlap']).sum())}, "
                 f"gap px {int((ch.kind == KIND['gap']).sum())}", "", "cell_id      |t| um  contrast before -> after"]
        for _, c in q.sort_values("anchor_shift_um", ascending=False).head(8).iterrows():
            lines.append(f"{c.cell_id:<12} {c.anchor_shift_um:5.2f}   {c.anchor_contrast_before:5.2f} -> {c.anchor_contrast_after:5.2f}")
        fl = t[(t.qc_flags != "") & t.cell_stage2_y_px.between(r0, r1) & t.cell_stage2_x_px.between(c0, c1)]
        for _, c in fl.head(4).iterrows():
            lines.append(f"flag {c.cell_id}: {c.qc_flags}")
        row[4].text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=8)
    fig.suptitle(f"{len(rois)} ROIs, {rois[0]['window_px'][1] - rois[0]['window_px'][0]} px = "
                 f"{(rois[0]['window_px'][1] - rois[0]['window_px'][0]) * px_um:.0f} um; arrows: applied shift at true scale", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out_png, dpi=110)
    plt.close(fig)




def draw_overview(rois, target_img, t, px_um, out_png):
    """Thumbnail with the ROIs, the applied shifts and the per-cell area change of the touched cells."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    lev = min(target_img.pyramid, key=lambda im: abs(max(im.shape) - 2500))
    f = target_img.shape[0] / lev.shape[0]
    th = np.asarray(lev.data[:, :, :] if lev.rgb else lev.data[0, :, :])
    th = np.moveaxis(th, 0, -1) if lev.rgb else _norm(th)
    fig, ax = plt.subplots(1, 3, figsize=(20, 6), gridspec_kw=dict(width_ratios=[2, 1, 1]))
    ax[0].imshow(th, cmap=None if lev.rgb else "gray")
    for k, r in enumerate(rois):
        r0, r1, c0, c1 = r["window_px"]
        ax[0].add_patch(Rectangle((c0 / f, r0 / f), max((c1 - c0) / f, 8), max((r1 - r0) / f, 8), fill=False, color="red", lw=1.5))
        ax[0].text(c1 / f + 5, r0 / f, str(k + 1), color="red", fontsize=10)
    ax[0].set_title("ROIs (numbered as in the ROI figure)")
    s = t.anchor_shift_um[t.shift_applied]
    ax[1].hist(s, bins=60, color="0.3")
    ax[1].set_xlabel("applied per-cell shift (um)")
    ax[1].set_ylabel("cells")
    ax[1].set_title(f"{len(s):,} cells shifted (median {s.median():.2f} um)" if len(s) else "no shifts applied")
    a = t.cell_area_change[t.boundary_relaxed | t.cell_shifted].dropna()
    ax[2].hist(np.clip(a, -0.5, 0.5), bins=80, color="0.3", log=True)
    ax[2].set_xlabel("cell area change final / stage 2 - 1 (clipped at +-0.5)")
    ax[2].set_title(f"{len(a):,} cells shifted or relaxed")
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------- window QC + sample ROIs
def window_qc(res2, xenium_dir, target, target_kind, target_px_um, nuclear, out, samples_geojson, p, workers=None):
    """QC of the tissue transform (stage 2) in ``qc_windows`` random tissue windows of ``qc_win_um`` at full resolution
    (``qc.run_fine_qc``: the remaining shift between Xenium DAPI and the target's nuclear channel, NCC), overall, with
    signal only (NCC >= 0.3) and per sample (``qc.qc_by_case``), plus two figures: one nucleus overlay per sample
    (``figure.make_case_overlay_grid``) and Xenium cell outlines on the target in the worst and best samples
    (``figure.make_cell_outline_panels``). Writes ``qc/window_qc.csv``, ``qc/window_qc_by_sample.csv``,
    ``figures/qc_nuclei_by_sample.png``, ``figures/qc_cell_outlines.png``. Returns the summary."""
    from .figure import make_case_overlay_grid, make_cell_outline_panels
    from .qc import fine_summary, qc_by_case, run_fine_qc

    out = Path(out)
    geo = samples_geojson
    if geo is None:                                      # the whole slide as one "sample"
        ey, ex = res2.fixed_extent_um
        f = p["in_px_um"]
        ring = [[0, 0], [ex / f, 0], [ex / f, ey / f], [0, ey / f], [0, 0]]
        geo = out / "work" / "whole_slide.geojson"
        geo.parent.mkdir(parents=True, exist_ok=True)
        geo.write_text(json.dumps(dict(type="FeatureCollection", features=[dict(
            type="Feature", properties=dict(name="slide"), geometry=dict(type="Polygon", coordinates=[ring]))])))
    df = run_fine_qc(res2, xenium_dir, target, "DAPI", nuclear, None, target_kind, None, target_px_um,
                     n=p["qc_windows"], win_um=p["qc_win_um"], seed=p["seed"], workers=workers)
    df.to_csv(out / "qc" / "window_qc.csv", index=False)
    if not len(df):
        return dict(n=0)
    summ = fine_summary(df)
    sig = df[df.ncc >= 0.3]
    summ["with_signal"] = dict(n=int(len(sig)), median_um=float(sig.shift_um.median()) if len(sig) else None,
                               p90_um=float(sig.shift_um.quantile(.9)) if len(sig) else None,
                               frac_gt1um=float((sig.shift_um > 1).mean()) if len(sig) else None,
                               frac_gt2um=float((sig.shift_um > 2).mean()) if len(sig) else None)
    by = qc_by_case(df, geo, p["in_px_um"])
    by.to_csv(out / "qc" / "window_qc_by_sample.csv", index=False)
    summ["by_sample"] = by.round(4).to_dict("records")
    med = dict(zip(by.case, by.median_um))
    make_case_overlay_grid(res2, xenium_dir, target, geo, out / "figures" / "qc_nuclei_by_sample.png", "DAPI", nuclear,
                           None, target_kind, None, target_px_um, p["in_px_um"], p["qc_roi_um"], seed=p["seed"],
                           case_medians=med)
    ranked = [c for c in by.case if c != "unassigned" and by.set_index("case").n[c] >= 20] or \
             [c for c in by.case if c != "unassigned"]
    k = p["qc_outline_panels"] // 2
    cases = list(dict.fromkeys(ranked[:k] + ranked[-(p["qc_outline_panels"] - k):]))       # worst and best
    if cases:
        make_cell_outline_panels(res2, xenium_dir, target, geo, out / "figures" / "qc_cell_outlines.png", cases=cases,
                                 moving_kind=target_kind, moving_pixel_size_um=target_px_um, in_px_um=p["in_px_um"],
                                 size_um=p["qc_roi_um"], seed=p["seed"], moving_channel=nuclear)
    return summ


# ------------------------------------------------------------------------------------------------------ driver
def _save_stats(path, st):
    np.savez(path, **vars(st))


def _load_stats(path):
    z = np.load(path)
    st = LabelStats.__new__(LabelStats)
    for k in z.files:
        setattr(st, k, z[k])
    return st


def export_final(xenium_dir, target, stage2_dir, out_dir, anchor_dir=None, slide="slide", target_kind=None,
                 target_px_um=None, canonical_dir=None, workers=None, samples_geojson=None, archive=True, mapping=None,
                 allow_unverified=False, **params):
    """Final export of one slide (see the module docstring). ``target``: the H&E (RGB) or the CODEX qptiff, kept as it
    is; ``stage2_dir``: the stored tissue transform (Xenium um -> target um); ``anchor_dir``: a ``cell_anchor`` run on
    that transform (with ``independent.json``); if None it is run here into ``out_dir/cell_anchor`` (frozen gates).
    ``samples_geojson``: sample polygons (``in_px_um`` um per unit, Xenium frame; 0.2125 = Xenium pixels): every cell
    gets the sample of the first polygon containing its centroid, and (with two or more polygons) one
    ``samples/<slide>__<sample>.zarr.tar.gz`` is cut per polygon (its box + ``margin_um`` on the target grid; the table keeps the sample's cells).
    ``mapping``: CSV that gives the polygons their sample ids (``mapping.read_mapping``; the named polygons are written to
    ``out_dir/samples.geojson``); polygons with the same sample id are one sample. ``archive``: pack
    the whole-slide zarr as ``<slide>.zarr.tar.gz`` (the directory is removed). Every step is skipped when its output
    exists (resume). Returns the QC report."""
    import pandas as pd
    import zarr

    from .cellanchor import evaluate_independent, run_cell_anchor
    from .codexmasks import build_canonical_masks
    from .loaders import open_pyramid
    from .register import load_result

    p = dict(FINAL, **params)
    out = Path(out_dir)
    if mapping:
        from .mapping import apply_mapping

        if not samples_geojson:
            raise ValueError("mapping needs the GeoJSON with the tissue pieces")
        named, f = apply_mapping(samples_geojson, mapping, allow_unverified=allow_unverified), out / "samples.geojson"
        finished = (out / f"{slide}.zarr.tar.gz").exists() or (out / f"{slide}.zarr").exists() or (out / "samples").exists()
        if finished and not (f.exists() and json.loads(f.read_text()) == named):
            raise ValueError(f"{out} already holds an export with other sample ids; use a new output folder")
        out.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(named))
        samples_geojson = f
    work, qc_dir, fig_dir, tab_dir = out / "work", out / "qc", out / "figures", out / "tables"
    for d in (work, qc_dir, fig_dir, tab_dir):
        d.mkdir(parents=True, exist_ok=True)
    nw = resolve_workers(workers)
    T = {}
    clock = time.time()

    def lap(name):
        nonlocal clock
        T[name + "_s"] = round(time.time() - clock, 1)
        log.info("step %s done in %.0f s", name, T[name + "_s"])
        clock = time.time()

    res2 = load_result(stage2_dir)
    tlev = open_pyramid(target, target_kind, target_px_um, cache_dir=work / "pyramid_cache", workers=nw)   # cache: 1-level H&E
    timg = tlev[0]
    codex = not timg.rgb
    px_um, shape = timg.px_um, timg.shape
    nuclear = "DAPI" if codex else "hematoxylin"
    cells = pd.read_parquet(Path(xenium_dir) / "cells.parquet")
    cells["cell_id"] = cells.cell_id.astype(str)
    n = len(cells)

    # 1. canonical Xenium masks (label = row + 1 of cells.parquet) -----------------------------------------------
    cdir = Path(canonical_dir) if canonical_dir else work / "canonical"
    if not (cdir / "canonical.json").exists():
        build_canonical_masks(xenium_dir, cdir, workers=nw)
    canon = json.loads((cdir / "canonical.json").read_text())
    lap("canonical")

    # 2. stage-2 masks + Xenium DAPI on the target grid ------------------------------------------------------------
    if not (work / "stage2_stats_cell.npz").exists():
        xen = open_pyramid(xenium_dir)[0]
        sc2, sn2, inv = warp_stage2(res2, cdir, xen, shape, px_um, work, n, nw, p["tile_px"], p["step_px"])
        (work / "inverse_map.json").write_text(json.dumps(inv, indent=1, default=float))
        _save_stats(work / "stage2_stats_nucleus.npz", sn2)
        _save_stats(work / "stage2_stats_cell.npz", sc2)
    sc2, sn2 = _load_stats(work / "stage2_stats_cell.npz"), _load_stats(work / "stage2_stats_nucleus.npz")
    inv = json.loads((work / "inverse_map.json").read_text())
    lap("stage2_warp")

    # 3. per-cell proposals and the slide decision -----------------------------------------------------------------
    if anchor_dir is None:
        anchor_dir = out / "cell_anchor"
        preset = "dapi_affine" if codex else "he_dapi_affine"
        if not (anchor_dir / "cell_anchor.parquet").exists():
            run_cell_anchor(xenium_dir, target, stage2_dir, anchor_dir, moving_kind=target_kind,
                            moving_pixel_size_um=target_px_um, workers=nw, preset=preset)
        if not (anchor_dir / "independent.json").exists():
            evaluate_independent(anchor_dir, xenium_dir, target, stage2_dir, target_kind, target_px_um, workers=nw, preset=preset)
    shifts, decision = load_shifts(anchor_dir, res2, cells.cell_id.values, px_um, p["null_ratio_min"])
    log.info("slide decision: %s", decision)
    lap("shifts")

    # 4. clusters -> relaxation -> changed pixels -------------------------------------------------------------------
    r_px = min(p["r_gap_um"], p["r_allow_um"]) / px_um
    if not (work / "changed.parquet").exists():
        app = shifts.cell_anchor_accepted.values & decision["apply_shifts"] & (sc2.n_px[1:] > 0)
        lab = np.nonzero(app)[0] + 1
        shift_px = {int(k): (float(shifts.anchor_dy_px.values[k - 1]), float(shifts.anchor_dx_px.values[k - 1])) for k in lab}
        s2c = zarr.open(str(work / "stage2_cell.zarr"), mode="r")
        clusters = build_clusters(shift_px, sc2.bbox(), s2c, shape, int(np.ceil(p["r_allow_um"] / px_um)) + 2, nw)
        sizes = np.array([len(c["shifted"]) for c in clusters]) if clusters else np.zeros(1)
        win = np.array([(c["window"][1] - c["window"][0]) * (c["window"][3] - c["window"][2]) for c in clusters]) if clusters else np.zeros(1)
        cl_info = dict(n_clusters=len(clusters), shifted_per_cluster_max=int(sizes.max()), window_px_max=int(win.max()),
                       window_px_median=float(np.median(win)))
        log.info("clusters: %s", cl_info)
        imap = np.load(work / "inverse_map.npz")
        nuc_rc = np.column_stack([sn2.sr / np.maximum(sn2.n_px, 1) - .5, sn2.sc / np.maximum(sn2.n_px, 1) - .5])
        nuc_rc[sn2.n_px == 0] = np.nan
        ctx = dict(s2c=s2c, s2n=zarr.open(str(work / "stage2_nucleus.zarr"), mode="r"), bbox=sc2.bbox(),
                   step_px=int(imap["step_px"]), xmap=imap["xmap"], ymap=imap["ymap"],
                   mpx=float(zarr.open(str(cdir / "canonical_cell_labels.zarr"), mode="r").attrs["pixel_size_um"]),
                   canon_cell=zarr.open(str(cdir / "canonical_cell_labels.zarr"), mode="r"),
                   canon_nuc=zarr.open(str(cdir / "canonical_nucleus_labels.zarr"), mode="r"),
                   shift_px=shift_px, nuc_rc=nuc_rc, r_px=r_px, max_iter=p["max_iter"])
        changed, per = refine_all(clusters, ctx, nw)
        per.to_parquet(work / "per_label.parquet")
        changed.to_parquet(work / "changed.parquet")
        (work / "clusters.json").write_text(json.dumps(cl_info, indent=1))
    changed, per = pd.read_parquet(work / "changed.parquet"), pd.read_parquet(work / "per_label.parquet")
    cl_info = json.loads((work / "clusters.json").read_text())
    lap("relaxation")

    # 5. final masks -------------------------------------------------------------------------------------------------
    if not (work / "final_stats_cell.npz").exists():
        fc, fn = write_final(work, changed, shape, n, p["tile_px"], nw)
        _save_stats(work / "final_stats_nucleus.npz", fn)
        _save_stats(work / "final_stats_cell.npz", fc)
    fc, fn = _load_stats(work / "final_stats_cell.npz"), _load_stats(work / "final_stats_nucleus.npz")
    lap("final_masks")

    # 6. polygons from the masks -------------------------------------------------------------------------------------
    polygons, parts = {}, {}
    for state, sc_, sn_ in (("stage2", sc2, sn2), ("final", fc, fn)):
        for kind, st in (("cell", sc_), ("nucleus", sn_)):
            f = work / f"polygons_{kind}_{state}.parquet"
            if not f.exists():
                z = zarr.open(str(work / f"{state}_{kind}.zarr"), mode="r")
                polygons_from_labels(z, st.bbox(), st.n_px, cells.cell_id.values, state, p["tile_px"], workers=nw).to_parquet(f)
            import geopandas as gpd

            polygons[f"{kind}_{state}_polygons"] = gpd.read_parquet(f)
        parts[state] = polygons[f"cell_{state}_polygons"].set_index("label_id").n_parts
    lap("polygons")

    # 7. transcripts ---------------------------------------------------------------------------------------------------
    tx_file = work / "transcripts.parquet"
    if not (qc_dir / "transcripts_per_cell.parquet").exists():
        app = (per.drop_duplicates("label_id").set_index("label_id").shift_applied.reindex(np.arange(1, n + 1))
               .fillna(False).astype(bool).values)
        sh_um = np.column_stack([np.where(app, shifts.anchor_dx_um, 0.0), np.where(app, shifts.anchor_dy_um, 0.0)])
        s2m = np.asarray(zarr.open(str(work / "stage2_cell.zarr"), mode="r")[:])
        fm = np.asarray(zarr.open(str(work / "final_cell.zarr"), mode="r")[:])
        txc, txs = transform_transcripts(xenium_dir, res2, cells.cell_id.values, sh_um, px_um, s2m, fm, tx_file)
        del s2m, fm
        txc.to_parquet(qc_dir / "transcripts_per_cell.parquet")
        (qc_dir / "transcripts.json").write_text(json.dumps(txs, indent=1))
    txc = pd.read_parquet(qc_dir / "transcripts_per_cell.parquet")
    txs = json.loads((qc_dir / "transcripts.json").read_text())
    lap("transcripts")

    # 8. CODEX protein on the final masks (stage 2 kept as QC) -----------------------------------------------------------
    protein = None
    prot_qc = {}
    if codex:
        for state, st in (("stage2", sc2), ("final", fc)):
            f = qc_dir / f"codex_protein_{state}.parquet"
            if not f.exists():
                pr = aggregate_protein(zarr.open(str(work / f"{state}_cell.zarr"), mode="r"),
                                       zarr.open(str(work / f"{state}_nucleus.zarr"), mode="r"), timg, st.bbox(), st.n_px, n,
                                       p["tile_px"], workers=nw)
                np.savez(work / f"protein_{state}.npz", **{f"{c}__{k}": v for c, d in pr.items() for k, v in d.items()})
                fr = protein_frame(pr, timg.channel_names)
                fr.insert(0, "cell_id", cells.cell_id.values)
                fr.insert(1, "label_id", np.arange(1, n + 1, dtype=np.uint32))
                fr.to_parquet(f)
            z = np.load(work / f"protein_{state}.npz")
            pr = {c: {k: z[f"{c}__{k}"] for k in ("n_px", "mean", "sum", "median")} for c in ("nucleus", "cell", "cytoplasm")}
            prot_qc[state] = nuclear_enrichment(pr, timg.channel_names)
            if state == "final":
                protein = protein_anndata(pr, timg.channel_names, cells.cell_id.values)
        prot_qc["channels_aggregated"] = list(timg.channel_names)
        prot_qc["channels_not_aggregated"] = []
    lap("protein")

    # 9. cell table, compact table, QC -------------------------------------------------------------------------------
    samples, sample_polys = None, {}
    if samples_geojson:
        from .geo import assign_cells, sample_polygons

        by_sample = sample_polygons(json.loads(Path(samples_geojson).read_text()), p["in_px_um"])
        who, n_poly = assign_cells(cells, by_sample)
        samples = pd.DataFrame(dict(sample_id=np.where(who == None, "", who).astype(str), n_polygons=n_poly))   # noqa: E711
        if len(by_sample) > 1:            # one sample = the whole slide: no split, the slide archive is the sample
            sample_polys = by_sample
        else:
            log.info("one sample: sample_id is set, no per-sample archives")
    t = cell_table(cells, sc2, sn2, fc, fn, shifts, per, changed, txc, parts, px_um, p, samples)
    t.to_parquet(tab_dir / "cells.parquet")
    t[t.shift_applied & (t.anchor_shift_um > 0)].to_parquet(tab_dir / "shifted_cells.parquet")
    t[t.flag_large_area_change].to_parquet(qc_dir / "large_area_change_cells.parquet")
    top = t[t.boundary_relaxed | t.cell_shifted].assign(abs_change=lambda d: d.cell_area_change.abs())
    top.nlargest(max(int(np.ceil(p["top_frac"] * len(t))), 1), "abs_change").to_parquet(qc_dir / "top_area_change_cells.parquet")
    changed.to_parquet(qc_dir / "changed_pixels.parquet")
    qc = refinement_qc(t, changed, decision, px_um, p)
    groups = dict(shifted=t.cell_shifted, relaxed_not_shifted=t.boundary_relaxed & ~t.cell_shifted,
                  untouched=~t.boundary_relaxed & ~t.cell_shifted)
    txs["by_group"] = {k: dict(cells=int(m.sum()),
                               outside_stage2=float(t.n_tx_outside_stage2_mask[m].sum() / max(t.n_transcripts[m].sum(), 1)),
                               outside_final=float(t.n_tx_outside_final_mask[m].sum() / max(t.n_transcripts[m].sum(), 1)))
                       for k, m in groups.items()}
    old_qc = qc_dir / "refinement_qc.json"
    if old_qc.exists():
        prev = json.loads(old_qc.read_text())
        qc.update({k: prev[k] for k in ("target_checksum", "window_qc") if k in prev})
    qc.update(params=p, clusters=cl_info, canonical=canon, inverse_map=inv, transcripts=txs, protein=prot_qc,
              grid=dict(shape=list(shape), pixel_size_um=px_um, target=str(target)), canonical_segmentation_unchanged=True)
    (qc_dir / "refinement_qc.json").write_text(json.dumps(qc, indent=1, default=float))
    lap("tables_qc")

    # 10-11. SpatialData zarr: built in $TMPDIR, checksummed, sample archives cut from it, packed, and only the archive is
    # copied to OUT (``archive=False``: written to OUT/<slide>.zarr instead) ----------------------------------------------
    packed = out / f"{slide}.zarr.tar.gz"

    def finish(zdir):
        if zdir is not None and not (Path(zdir) / "slidereg_final_export.json").exists():
            import scanpy as sc

            X = sc.read_10x_h5(Path(xenium_dir) / "cell_feature_matrix.h5")
            X.var_names_make_unique()
            X = X[X.obs_names.isin(cells.cell_id)].copy()
            obs = t.set_index("cell_id").loc[X.obs_names]
            X.obs = obs.reset_index().set_index(obs.index.astype(str))
            X.obs["cell_id"] = X.obs.index.values
            X.layers["counts"] = X.X.copy()                      # raw Xenium counts
            meta = dict(slide=slide, xenium_dir=str(xenium_dir), target=str(target), stage2_transform=str(stage2_dir),
                        cell_anchor=str(anchor_dir), decision=decision, params=p,
                        coordinate_systems=dict(global_="target pixels (edge based; pixel (0, 0) spans [0, 1))", um="target um"),
                        labels="value = Xenium label_id = row + 1 of cells.parquet; tables carry label_id and cell_id",
                        transcripts="cell assignment = Xenium's (cell_id / label_id), never re-derived from the masks",
                        adjacent_files=dict(cells="tables/cells.parquet", shifted_cells="tables/shifted_cells.parquet",
                                            qc="qc/refinement_qc.json", changed_pixels="qc/changed_pixels.parquet",
                                            protein_stage2_qc="qc/codex_protein_stage2.parquet" if codex else None,
                                            samples="samples/" if sample_polys else None, figures="figures/"))
            write_spatialdata(zdir, target_dask(target, target_kind), timg.channel_names, work, X, protein, polygons,
                              tx_file, txs["features"], px_um, p["scale_factors"], meta)
            lap("spatialdata")
        if zdir is not None and "target_checksum" not in qc:
            import spatialdata as sd

            written = sd.read_zarr(str(zdir), selection=("images",)).images["target"]["scale0"]["image"].data
            src, dst = digest(target_dask(target, target_kind)), digest(written)
            qc["target_checksum"] = dict(source_sha256=src, zarr_sha256=dst, identical=src == dst)
            (qc_dir / "refinement_qc.json").write_text(json.dumps(qc, indent=1, default=float))
            lap("checksum")
        if sample_polys:
            qc["samples"] = export_sample_archives(zdir, out / "samples", slide, sample_polys, t, res2, px_um, p, tx_file,
                                                   txs["features"], nw)
            (qc_dir / "refinement_qc.json").write_text(json.dumps(qc, indent=1, default=float))

    missing = [k for k in sample_polys if not (out / "samples" / f"{slide}__{k}.zarr.tar.gz").exists()]
    if not archive:
        finish(out / f"{slide}.zarr")
    elif not packed.exists():
        from .archive import build_zarr_targz

        build_zarr_targz(finish, packed, workers=nw)
        import shutil

        shutil.rmtree(out / f"{slide}.zarr", ignore_errors=True)             # an in-place zarr of an older run
    elif missing:
        from .archive import open_zarr_targz

        with open_zarr_targz(packed, clean=True, workers=nw) as arc:
            finish(arc.path)
    else:
        finish(None)
    lap("archives")

    # 12. figures + report ---------------------------------------------------------------------------------------------
    rf = fig_dir / "rois.json"
    rois = json.loads(rf.read_text()) if rf.exists() else select_rois(t, changed, shape, px_um, p)
    rf.write_text(json.dumps(rois, indent=1))
    if rois:
        draw_rois(rois, timg, nuclear, work, t, changed, px_um, fig_dir / "roi_panels.png")
    draw_overview(rois, timg, t, px_um, fig_dir / "overview.png")
    lap("figures")
    if "window_qc" not in qc or not (fig_dir / "qc_nuclei_by_sample.png").exists():
        qc["window_qc"] = window_qc(res2, xenium_dir, target, target_kind, target_px_um, nuclear, out, samples_geojson, p, nw)
    lap("window_qc")
    qc["timings"] = T
    (qc_dir / "refinement_qc.json").write_text(json.dumps(qc, indent=1, default=float))
    write_report(out / "REPORT.html", slide, qc, rois, t)
    return qc


def write_report(path, slide, qc, rois, t=None):
    """REPORT.html (self-contained, figures embedded): the decision, logic flow, parameters, refinement QC numbers, the
    largest applied shifts and the figures (numbers read from ``qc`` / the cell table)."""
    import base64
    import html as html_mod
    import re

    import markdown

    d, px = qc["decision"], qc["pixels"]
    f = lambda x, k=3: "n/a" if x is None else (f"{x:.{k}f}" if isinstance(x, float) else f"{x:,}" if isinstance(x, int) else str(x))
    sa, ac = qc["shift_um_applied"] or {}, qc["area_change_cell"] or {}
    lines = [
        f"# Final export: {slide}", "",
        f"Target: `{qc['grid']['target']}` ({qc['grid']['shape'][0]:,} x {qc['grid']['shape'][1]:,} px, "
        f"{qc['grid']['pixel_size_um']:.4f} um/px). Whole slide: `{slide}.zarr.tar.gz`; per sample: `samples/`; tables in "
        "`tables/`, QC in `qc/`, figures in `figures/`. Transcripts keep Xenium's cell assignment.", "",
        "## Decision", "",
        f"- Null control (contrast-gate pass rate, real vs proposals rotated by a random angle): {f(d['null_pass_rate_real'])} vs "
        f"{f(d['null_pass_rate_null'])}, ratio **{f(d['null_ratio'], 2)}** (required >= {d['null_ratio_min']}) -> "
        f"**{'passed' if d['null_control_passed'] else 'FAILED'}**.",
        f"- Proposals computed on this stage-2 transform: {d['proposals_match_stage2']} (max recompute deviation {d['max_t_recompute_dev_um']:.2e} um).",
        f"- Per-cell shifts applied: **{d['apply_shifts']}**" + ("" if d["apply_shifts"] else " -> final = stage 2."), "",
        "## Cell-level refinement", "",
        "| quantity | value |", "|---|---|",
        f"| cells | {f(qc['n_cells'])} |",
        f"| proposals (matched nucleus) | {f(qc['proposed']['n'])} ({100 * qc['proposed']['frac']:.1f}%) |",
        f"| accepted by the frozen gates | {f(qc['accepted']['n'])} ({100 * qc['accepted']['frac']:.2f}%) |",
        f"| shift applied (after reverts) | {f(qc['applied']['n'])} ({100 * qc['applied']['frac']:.2f}%); reverted {f(qc['applied']['reverted'])} |",
        f"| shifted cells whose pixels changed | {f(qc['shifted_pixels_changed']['n'])} |",
        f"| applied shift, median / p90 / max (um) | {f(sa.get('median'))} / {f(sa.get('p90'))} / {f(sa.get('max'))} |",
        f"| nucleus-outline contrast of shifted cells, before -> after (median) | {f(qc['contrast_applied']['before_median'])} -> {f(qc['contrast_applied']['after_median'])} |",
        f"| overlap pixels resolved | {f(px['overlap_resolved'])} ({px['overlap_resolved_um2']:.1f} um2) |",
        f"| gap pixels filled | {f(px['gap_filled'])} ({px['gap_filled_um2']:.1f} um2) |",
        f"| vacated pixels left as background | {f(px['vacated_background'])} |",
        f"| final mask pixels identical to their source geometry | {100 * px['frac_final_px_identical_to_source']:.3f}% |",
        f"| source pixels kept | {100 * px['frac_source_px_kept']:.3f}% |",
        f"| cells with a relaxed boundary | {f(qc['boundary_relaxed'])} |",
        f"| cell area change (shifted or relaxed), median / p99 / max | {f(ac.get('median'))} / {f(ac.get('p99'))} / {f(ac.get('max'))} |",
        f"| cells retained stage 2 -> final | {f(qc['retained_cells']['stage2'])} -> {f(qc['retained_cells']['final'])} |",
        f"| lost cell ids / empty final nuclei | {len(qc['lost_cell_ids'])} / {len(qc['empty_nucleus_cell_ids'])} |", "",
        "Flags (cells): " + ", ".join(f"{k} {v:,}" for k, v in qc["flags"].items()), "",
        "Rejection reasons of the proposals: " + ", ".join(f"{k} {v:,}" for k, v in qc["rejection_reasons"].items()), "",
        "## Cell quality (nucleus-outline contrast)", "",
        f"Contrast of the Xenium nucleus outline on the target nuclear channel at the cell's final position. A cell fails "
        f"when its contrast is in the lowest {100 * qc['contrast_qc']['quantile']:.0f}% of all measured cells "
        f"(threshold **{qc['contrast_qc']['threshold']:.3f}**; `qc_contrast_status`, `contrast_final`, `contrast_percentile`). "
        f"Failed {qc['contrast_qc']['n_fail']:,} of {qc['contrast_qc']['n_measured']:,} measured cells; not measured "
        f"(no nucleus / at the image edge) {qc['contrast_qc']['n_not_measured']:,}; contrast < 0 in "
        f"{100 * qc['contrast_qc']['frac_contrast_below_0']:.1f}% of measured cells; median contrast stage 2 "
        f"{qc['contrast_qc']['median_stage2']:.3f} -> final {qc['contrast_qc']['median_final']:.3f}. A median / MAD fence "
        "or a two-component mixture flags nothing on these data (no separate low mode), hence the percentile rule.", "",
        "## Transcripts", "",
        f"{qc['transcripts']['n_transcripts']:,} transcripts ({qc['transcripts']['n_assigned']:,} assigned to a cell). Assigned "
        f"transcripts outside their own cell mask: stage 2 {100 * qc['transcripts']['frac_assigned_outside_stage2_mask']:.2f}%, "
        f"final {100 * qc['transcripts']['frac_assigned_outside_final_mask']:.2f}% (Xenium's assignment is kept).", "",
        "| cells | n | outside own mask, stage 2 | final |", "|---|---|---|---|"]
    lines += [f"| {k.replace('_', ' ')} | {v['cells']:,} | {100 * v['outside_stage2']:.2f}% | {100 * v['outside_final']:.2f}% |"
              for k, v in qc["transcripts"].get("by_group", {}).items()]
    lines += ["", "The rise for shifted / relaxed cells comes from overlap resolution: contested pixels a cell lost to a "
              "deeper neighbour keep their transcripts with the original cell (`n_tx_outside_final_mask` per cell).", ""]
    if qc.get("protein"):
        pq_ = qc["protein"]
        lines += ["## CODEX protein", "",
                  f"All {len(pq_['channels_aggregated'])} channels aggregated (none excluded) over nucleus, cell and cytoplasm "
                  "(final masks; stage 2 in `qc/codex_protein_stage2.parquet`).",
                  f"DAPI nuclear enrichment (median log2 nucleus / cytoplasm): stage 2 {pq_['stage2']['median']:.3f} -> final "
                  f"{pq_['final']['median']:.3f}.", ""]
    w = qc.get("window_qc") or {}
    if w.get("n"):
        ws = w["with_signal"]
        lines += ["## Window QC of the tissue transform", "",
                  f"{w['n']} random {qc['params']['qc_win_um']:.0f} um tissue windows at full resolution: the shift still needed to match the "
                  f"Xenium DAPI to the target's nuclear channel under the stage-2 transform (`qc/window_qc.csv`). "
                  "Windows with NCC < 0.3 have no shared signal (acellular tissue, edges, folds) and their shift is noise. "
                  "The windows are not held out from the nucleus-level fits, so these numbers are optimistic: use them to "
                  "find gross errors and outlier samples; the held-out per-nucleus accuracy is in the registration's "
                  "`stage2/stage2.json` (H&E) or `codex_two_stage.json` (CODEX).", "",
                  "| windows | n | median | p90 | > 1 um | > 2 um |", "|---|---|---|---|---|---|",
                  f"| all | {w['n']} | {w['median_um']:.3f} | {w['p90_um']:.3f} | {100 * w['frac_gt1um']:.1f}% | {100 * w['frac_gt2um']:.1f}% |",
                  f"| with signal (NCC >= 0.3) | {ws['n']} | {f(ws['median_um'])} | {f(ws['p90_um'])} | "
                  f"{100 * (ws['frac_gt1um'] or 0):.1f}% | {100 * (ws['frac_gt2um'] or 0):.1f}% |", "",
                  "Per sample (worst first; `qc/window_qc_by_sample.csv`):", "",
                  "| sample | windows | median | p90 | > 2 um | median NCC |", "|---|---|---|---|---|---|"]
        lines += [f"| {r['case']} | {r['n']} | {r['median_um']:.3f} | {r['p90_um']:.3f} | {100 * r['frac_gt2um']:.1f}% | "
                  f"{r['median_ncc']:.2f} |" for r in w["by_sample"]]
        root = Path(path).parent
        lines += [""] + [f"![{alt}](figures/{fn})\n" for alt, fn in (("nuclei per sample", "qc_nuclei_by_sample.png"),
                                                                    ("cell outlines", "qc_cell_outlines.png"))
                         if (root / "figures" / fn).exists()] + [
                  "*Top: one nucleus overlay per sample (Xenium DAPI green, target nuclear channel magenta, white = aligned). "
                  "Bottom: Xenium cell outlines on the target and on the Xenium DAPI in the worst and best samples.*", ""]
    if qc.get("samples"):
        lines += ["## Samples", "", f"{len(qc['samples'])} sample archives in `samples/` (index `samples/*__samples.csv`).", "",
                  "| sample | cells | shifted | low contrast | file |", "|---|---|---|---|---|"]
        lines += [f"| {r['sample_id']} | {r['n_cells']:,} | {r['n_shifted']:,} | {r['n_low_contrast']:,} "
                  f"({100 * (r['frac_low_contrast'] or 0):.1f}%) | `{r['file']}` |" for r in qc["samples"]]
        unassigned = qc["n_cells"] - sum(r["n_cells"] for r in qc["samples"])
        lines += ["", f"Cells outside every sample polygon: {unassigned:,} (kept in the whole-slide archive).", ""]
    if "target_checksum" in qc:
        lines += [f"Target level 0 checksum identical to the source: **{qc['target_checksum']['identical']}**.", ""]
    p = qc["params"]
    lines += ["## Logic flow", "",
              "1. Canonical Xenium cell / nucleus masks (label_id = row + 1 of cells.parquet).",
              "2. Stage 2: every target pixel q takes the canonical label at T^-1(q) (stored tissue transform, nearest "
              "neighbour); the Xenium DAPI is resampled at the same positions.",
              "3. Per-cell proposals t (cell anchor, frozen gates); applied only if they belong to this transform and the "
              "null control passes.",
              "4. Clusters of shifted cells and the cells they touch; in each window: shifted cells claim T^-1(q - t) of the "
              "canonical mask, single claims kept, contested pixels -> own nucleus protected > deeper in own translated mask "
              "> nearer nucleus; gaps within r of a neighbour filled (never by the cell that left, connected to the body); "
              "broken cells -> responsible shift reverted, iterate.",
              "5. Final masks = stage 2 + recorded pixel changes; polygons traced from the masks; transcripts moved with "
              "their cell; CODEX protein on the final masks; cell table, QC, SpatialData zarr, ROI figures.", "",
              "## Parameters", "", "| parameter | value | why |", "|---|---|---|",
              f"| r_gap_um / r_allow_um | {p['r_gap_um']} / {p['r_allow_um']} | gap filling and boundary repair stay within 1 um of the moved masks |",
              f"| null_ratio_min | {p['null_ratio_min']} | shifts must beat randomly rotated shifts 2x on the contrast gate |",
              f"| max_iter | {p['max_iter']} | revert-and-recheck rounds per window |",
              f"| area_flag | {p['area_flag']} | flag cells whose area changes by more than 20% |",
              f"| roi_um / seed | {p['roi_um']} / {p['seed']} | ROI size, reproducible control choice |",
              "| cell-anchor gates | frozen CELL_ANCHOR | not tuned on these data |", ""]
    if t is not None and t.shift_applied.any():
        cols = ["cell_id", "label_id", "anchor_shift_um", "anchor_dx_um", "anchor_dy_um", "anchor_confidence",
                "anchor_contrast_before", "anchor_contrast_after", "n_px_lost_overlap", "n_px_gap_gained", "cell_area_change"]
        top = t[t.shift_applied].nlargest(15, "anchor_shift_um")[cols].round(3)
        lines += ["## Largest applied shifts (first 15 rows; all in `tables/shifted_cells.parquet`)", "",
                  "| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in top.itertuples(index=False)]
        lines += [""]
    lines += ["## Per-cell refinement figures", "", "![overview](figures/overview.png)", "",
              "![ROIs](figures/roi_panels.png)" if rois else "No ROI qualified (nothing was shifted or relaxed).", "",
              "ROIs: " + "; ".join(f"{k + 1}. {r['reason']} (rows {r['window_px'][0]}-{r['window_px'][1]}, cols "
                                   f"{r['window_px'][2]}-{r['window_px'][3]})" for k, r in enumerate(rois)), "",
              "## Caveats", "",
              "- The null control and the contrast numbers use the same nucleus-outline contrast that the gate uses; the "
              "wide-template check in `cell_anchor/independent.json` is the less circular evidence.",
              "- Accepted shifts below half a pixel change no pixels (accepted, not shifted); their transcripts still move by t.",
              "- Polygons are traced from the masks (pixel edges); the masks are authoritative.",
              "- Gap rules added during implementation: a gap pixel is never refilled by the cell that vacated it (else an "
              "isolated shifted cell grows instead of moving), and gained gap pixels must be 4-connected to the cell's body "
              "(islands stay background; without this, Euclidean-radius filling produced false 'split' cells and many reverts).", ""]
    body = markdown.markdown("\n".join(lines), extensions=["tables"])
    root = Path(path).parent
    def embed(m):                         # figures as JPEG (quality 85): a fraction of the PNG size, same look
        import io

        from PIL import Image

        buf = io.BytesIO()
        Image.open(root / m.group(1)).convert("RGB").save(buf, "JPEG", quality=85, optimize=True)
        return 'src="data:image/jpeg;base64,%s"' % base64.b64encode(buf.getvalue()).decode()
    body = re.sub(r'src="(figures/[^"]+\.png)"', embed, body)
    style = ("body{font-family:system-ui,sans-serif;max-width:1200px;margin:2rem auto;padding:0 1rem;line-height:1.5}"
             "img{max-width:100%}table{border-collapse:collapse;font-size:13px}td,th{border:1px solid #ddd;padding:3px 8px}"
             "code{background:#f6f8fa;padding:0 3px}")
    Path(path).write_text(f"<!doctype html><html><head><meta charset='utf-8'><title>{html_mod.escape(slide)} final export"
                          f"</title><style>{style}</style></head><body>{body}</body></html>")
