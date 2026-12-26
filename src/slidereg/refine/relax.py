"""Applying per-cell shifts to a label mask without breaking its topology, inside one window (pure numpy, no files).

A shifted cell claims the pixels of its translated mask. Pixels with one claimant keep it. Where several claim a pixel: a
claimant's own nucleus pixel is protected, else the deepest claimant (Euclidean distance to the edge of its own translated
mask) wins, ties go to the nearest nucleus centroid. Gaps (covered before, unclaimed now) within the gap radius of a final
cell go to the nearest one (ties: nucleus distance); background is never filled. A cell that ends up empty, without its
nucleus, or in more pieces than before is repaired by undoing the responsible shift(s), iterating up to ``max_iter``; cells
still broken are flagged, never dropped.
"""
from __future__ import annotations

import numpy as np

KIND = dict(unchanged=0, moved=1, overlap=2, gap=3, vacated=4)        # codes of the per-pixel change map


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
