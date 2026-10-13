"""Cell-anchor proposals: a conservative per-cell translation on top of the registered (stage-2) transform.

Input is the output of ``register-nuclei``; the stage-2 deformation field is not touched. For every Xenium cell:

 1. the stage-2 position of its nucleus is the anchor; the nucleus' DAPI is searched in the target's nuclear channel
    (pulled through stage 2) within ``search_um`` by normalised cross-correlation (``nucleimatch``): a residual shift
    s, the best NCC (``score``), the NCC as registered (``ncc0``) and the best NCC away from the main peak (``peak2``);
 2. the shift is expressed as a translation t in the target frame (um) at the nucleus, t = T2(c - s) - T2(c), and the
    nucleus-outline contrast (inside vs ring, ``qc.nuclear_contrast``) is measured with the outline at T2(p) and at T2(p) + t;
 3. a gate decides, per cell, whether t is applied: reliable match (``min_score``, no competing peak), a clear gain
    (NCC and outline contrast), shift not above ``max_shift_um`` (larger proposals are flagged ``shift_too_large``, never
    applied), agreement with the proposals of the neighbours;
 4. a null control (``evaluate_independent``): the same gate on proposals rotated by a random angle.

The masks are not edited here: ``export-final`` applies the accepted shifts to the label masks with a topology-constrained
relaxation (overlaps and gaps resolved, broken cells reverted). One row per ``cell_id`` is written.
"""
from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np

from .parallel import resolve_workers

log = logging.getLogger("slidereg")

# Fixed BEFORE looking at the results (see docs/cell-anchor.md); only ``max_shift_um`` is meant to be user-set.
CELL_ANCHOR = dict(search_um=6.0, margin_um=3.0, max_shift_um=4.0, min_shift_um=0.4, min_score=0.6, min_ncc_gain=0.05,
                   min_peak_margin=0.03, min_contrast_gain=0.10, nb_radius_um=15.0, nb_min=3, max_nb_dev_um=3.0,
                   max_pair_rel_um=4.0, overlap_tol_cell=0.0, overlap_tol_nucleus=0.0, overlap_abs_um2=0.05, wide_margin_um=7.0, tile_um=250.0, good_tile_um=0.5,
                   bad_tile_um=1.0, min_tile_cells=40, seed=0, max_iter=8)

REASONS = ("no_nucleus", "no_match", "low_score", "ambiguous_peak", "shift_too_large", "below_min_shift", "no_ncc_gain",
           "no_contrast", "no_contrast_gain", "incoherent_neighbours", "new_overlap", "neighbour_conflict")


# ------------------------------------------------------------------------------------------------------- measurements
def propose(res2, xenium_dir, moving_path, fixed_channel, moving_channel, fixed_kind=None, moving_kind=None,
            fixed_pixel_size_um=None, moving_pixel_size_um=None, p=None, workers=None):
    """Matcher shift of every nucleus under the stage-2 transform + the H&E-frame translation t (um) it implies."""
    from .nucleimatch import match_nuclei

    p = dict(CELL_ANCHOR, **(p or {}))
    df = match_nuclei(res2, xenium_dir, xenium_dir, moving_path, fixed_channel, moving_channel, fixed_kind, moving_kind,
                      fixed_pixel_size_um, moving_pixel_size_um, workers=workers, search_um=p["search_um"],
                      margin_um=p["margin_um"])
    df = df.rename(columns={"dx_um": "sx_um", "dy_um": "sy_um", "x_um": "nuc_x_um", "y_um": "nuc_y_um"})
    return add_translation(df, res2)


def add_translation(df, res2, sx="sx_um", sy="sy_um", tx="tx_um", ty="ty_um"):
    """t = T2(c - s) - T2(c) at the nucleus centroid c (fixed-frame um) -> translation in H&E um."""
    c0 = np.column_stack(res2.to_moving_um(df.nuc_x_um.values, df.nuc_y_um.values))
    c1 = np.column_stack(res2.to_moving_um(df.nuc_x_um.values - df[sx].values, df.nuc_y_um.values - df[sy].values))
    out = df.copy()
    out[tx], out[ty] = c1[:, 0] - c0[:, 0], c1[:, 1] - c0[:, 1]
    return out


def contrast_table(res2, xenium_dir, m_img, moving_channel, cell_ids, shifts=None, workers=None):
    """Outline contrast of the nuclei ``cell_ids`` (stage-2 position, or moved by ``shifts`` = cell_id, tx_um, ty_um)."""
    from .qc import nuclear_contrast

    return nuclear_contrast(res2, xenium_dir, m_img, moving_channel, n=len(cell_ids), seed=0, workers=workers,
                            cell_ids=np.asarray(cell_ids), moving_shift_um=shifts)


# ----------------------------------------------------------------------------------------------------------- the gate
def _neighbour_median(tab, valid, radius, nb_min):
    """Per cell: median proposal t of the OTHER valid cells within ``radius`` (nucleus centroids), and their count."""
    from scipy.spatial import cKDTree

    P = tab[["nuc_x_um", "nuc_y_um"]].values
    T = tab[["tx_um", "ty_um"]].values
    ok = np.nonzero(valid)[0]
    med = np.full((len(tab), 2), np.nan)
    cnt = np.zeros(len(tab), int)
    if len(ok) == 0:
        return med, cnt
    tree = cKDTree(P[ok])
    nb = tree.query_ball_point(P, radius)
    for i, ix in enumerate(nb):
        ix = ok[np.asarray(ix, dtype=int)] if len(ix) else np.empty(0, int)
        ix = ix[ix != i]
        cnt[i] = len(ix)
        if len(ix) >= nb_min:
            med[i] = np.median(T[ix], axis=0)
    return med, cnt


def apply_gate(tab, p=None):
    """Per-cell decision. ``tab`` needs: has_nucleus, tx_um, ty_um, score, ncc0, peak2,
    contrast_before, contrast_prop. Adds ``shift_um`` (|t|), ``status`` ('accepted' / 'rejected') and ``reason``."""
    p = dict(CELL_ANCHOR, **(p or {}))
    t = tab.copy()
    t["shift_um"] = np.hypot(t.tx_um, t.ty_um)
    reason = np.full(len(t), "", dtype=object)

    def put(cond, name):
        m = (reason == "") & np.asarray(cond)
        reason[m] = name

    put(~t.has_nucleus.values, "no_nucleus")
    put(t.score.isna().values, "no_match")
    put(t.score.values < p["min_score"], "low_score")
    put((t.peak2.values > t.score.values - p["min_peak_margin"]), "ambiguous_peak")
    put(t.shift_um.values > p["max_shift_um"], "shift_too_large")
    put(t.shift_um.values < p["min_shift_um"], "below_min_shift")
    put((t.score.values - t.ncc0.values) < p["min_ncc_gain"], "no_ncc_gain")
    put(t.contrast_prop.isna().values | t.contrast_before.isna().values, "no_contrast")
    put((t.contrast_prop.values - t.contrast_before.values) < p["min_contrast_gain"], "no_contrast_gain")
    # agreement with the neighbours' proposals (cells that passed everything so far, plus the 'below_min_shift' ones,
    # which are valid zero-ish measurements, count as neighbours too)
    valid = np.isin(reason, ["", "below_min_shift", "no_ncc_gain", "no_contrast_gain"]) & ~np.isnan(t.tx_um.values)
    med, cnt = _neighbour_median(t, valid, p["nb_radius_um"], p["nb_min"])
    dev = np.hypot(t.tx_um.values - med[:, 0], t.ty_um.values - med[:, 1])
    t["nb_n"], t["nb_dev_um"] = cnt, dev
    put(np.nan_to_num(dev, nan=0.0) > p["max_nb_dev_um"], "incoherent_neighbours")
    t["reason"] = reason
    t["status"] = np.where(reason == "", "accepted", "rejected")
    return t


# --------------------------------------------------------------------------------------------------------- evaluation
def tile_classes(tab, p):
    """Tile class from the stage-2 matcher residual (|s| of cells with a reliable match): good / bad / ''. """
    T = p["tile_um"]
    ok = tab.score.values >= p["min_score"]
    q = tab[ok]
    key = lambda x, y: (x // T).astype(np.int64) * 1_000_000 + (y // T).astype(np.int64)
    mag = np.hypot(q.sx_um, q.sy_um)
    g = mag.groupby(key(q.nuc_x_um.values, q.nuc_y_um.values)).agg(["median", "size"])
    g["cls"] = np.where(g["size"] < p["min_tile_cells"], "", np.where(g["median"] < p["good_tile_um"], "good",
                        np.where(g["median"] > p["bad_tile_um"], "bad", "")))
    return g["cls"].reindex(key(tab.nuc_x_um.values, tab.nuc_y_um.values)).fillna("").values


def _stats(q):
    acc = q[q.status == "accepted"]
    r = dict(n_cells=int(len(q)), n_accepted=int(len(acc)), frac_accepted=float(len(acc) / max(len(q), 1)))
    if len(acc):
        r.update(shift_median_um=float(acc.shift_um.median()), shift_p90_um=float(acc.shift_um.quantile(.9)),
                 contrast_before_median=float(acc.contrast_before.median()), contrast_after_median=float(acc.contrast_after.median()),
                 contrast_gain_mean=float((acc.contrast_after - acc.contrast_before).mean()),
                 frac_contrast_gain_positive=float((acc.contrast_after > acc.contrast_before).mean()))
    qq = q[q.contrast_before.notna()]
    r["contrast_all_before_median"] = float(qq.contrast_before.median()) if len(qq) else None
    r["contrast_all_after_median"] = float(qq.contrast_after.median()) if len(qq) else None
    return r


def summarise(tab, p):
    out = dict(all=_stats(tab))
    for c in ("good", "bad"):
        q = tab[tab.tile_class == c]
        if len(q):
            out[c + "_tiles"] = _stats(q)
    for f in (0, 1):
        out["fold%d" % f] = _stats(tab[tab.fold == f])
    out["reasons"] = {k: int(v) for k, v in tab.reason.replace("", "accepted").value_counts().items()}
    return out


def run_cell_anchor(xenium_dir, moving_path, stage2_dir, out_dir, fixed_kind=None, moving_kind=None,
                    fixed_pixel_size_um=None, moving_pixel_size_um=None, workers=None, reuse=True, null_control=True,
                    wide_check=True, preset="he_dapi_affine", **params):
    """Per-cell proposals and gate on the output of ``register-nuclei`` (``stage2_dir`` = the ``stage2`` dir holding the stage-2
    ``transform``). The Xenium cell / nucleus masks are the canonical segmentation and are NEVER moved here; the accepted residual
    only gives each cell's target-image position (stage-2 position + (dx, dy)). Writes to ``out_dir``: ``proposals.parquet``,
    ``contrast.parquet``, ``cell_anchor.parquet`` (one row per cell) and ``cell_anchor.json`` (summary, timings)."""
    import pandas as pd
    import shapely

    from .apply import load_xenium_polygons
    from .loaders import open_pyramid
    from .presets import get_preset
    from .register import load_result

    p = dict(CELL_ANCHOR, **params)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    nw = resolve_workers(workers)
    pre = get_preset(preset)                    # channels: DAPI vs hematoxylin (H&E) or DAPI vs DAPI ('dapi_affine')
    fch, mch = pre.fixed_channel, pre.moving_channel
    T = {}
    res2 = load_result(stage2_dir)
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]

    t0 = time.time()
    cp = out / "proposals.parquet"
    if cp.exists() and reuse:
        prop = pd.read_parquet(cp)
    else:
        prop = propose(res2, xenium_dir, moving_path, fch, mch, fixed_kind, moving_kind, fixed_pixel_size_um,
                       moving_pixel_size_um, p, nw)
        prop.to_parquet(cp)
    T["match_s"] = time.time() - t0

    # cells / nuclei and the cell table ------------------------------------------------------------------------
    t0 = time.time()
    nuclei = load_xenium_polygons(xenium_dir, "nucleus")
    cinfo = pd.read_parquet(Path(xenium_dir) / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"])
    tab = cinfo.rename(columns={"x_centroid": "cell_x_xen_um", "y_centroid": "cell_y_xen_um"}).merge(
        prop[["cell_id", "nuc_x_um", "nuc_y_um", "sx_um", "sy_um", "tx_um", "ty_um", "score", "ncc0", "peak2"]],
        on="cell_id", how="left")
    tab["has_nucleus"] = tab.cell_id.isin(nuclei.cell_id.values)
    ncen = shapely.get_coordinates(shapely.centroid(nuclei.geometry.values))
    nc = pd.DataFrame(dict(cell_id=nuclei.cell_id.values, nx=ncen[:, 0], ny=ncen[:, 1])).set_index("cell_id")
    miss = tab.nuc_x_um.isna() & tab.has_nucleus
    tab.loc[miss, "nuc_x_um"] = nc.nx.reindex(tab.cell_id[miss]).values
    tab.loc[miss, "nuc_y_um"] = nc.ny.reindex(tab.cell_id[miss]).values
    tab["nuc_x_um"] = tab.nuc_x_um.fillna(tab.cell_x_xen_um)
    tab["nuc_y_um"] = tab.nuc_y_um.fillna(tab.cell_y_xen_um)
    tab = tab.reset_index(drop=True)
    rng = np.random.default_rng(p["seed"])
    tab["fold"] = rng.integers(0, 2, len(tab))                       # interleaved halves, for reporting
    T["tables_s"] = time.time() - t0

    # contrast before / at the proposal -------------------------------------------------------------------------
    t0 = time.time()
    cb = out / "contrast.parquet"
    if cb.exists() and reuse:
        ct = pd.read_parquet(cb)
    else:
        cand = tab.cell_id[tab.has_nucleus].values
        c0 = contrast_table(res2, xenium_dir, m_img, mch, cand, None, nw)[["cell_id", "contrast"]].rename(columns={"contrast": "contrast_before"})
        pr = tab[tab.has_nucleus & tab.score.notna()]
        c1 = contrast_table(res2, xenium_dir, m_img, mch, pr.cell_id.values, pr[["cell_id", "tx_um", "ty_um"]], nw)[["cell_id", "contrast"]].rename(columns={"contrast": "contrast_prop"})
        ct = c0.merge(c1, on="cell_id", how="outer")
        ct.to_parquet(cb)
    tab = tab.merge(ct, on="cell_id", how="left")
    T["contrast_s"] = time.time() - t0

    # gate ---------------------------------------------------------------------------------------------
    t0 = time.time()
    tab = apply_gate(tab, p)
    T["gate_s"] = time.time() - t0
    acc = tab.status == "accepted"
    tab["contrast_after"] = np.where(acc, tab.contrast_prop, tab.contrast_before)
    tab["dx_um"] = np.where(acc, tab.tx_um, 0.0)                    # applied translation (H&E um)
    tab["dy_um"] = np.where(acc, tab.ty_um, 0.0)
    tab["tile_class"] = tile_classes(tab, p)

    # coordinates (H&E um): stage 2 and refined -----------------------------------------------------------------
    t0 = time.time()
    cx, cy = res2.to_moving_um(tab.cell_x_xen_um.values, tab.cell_y_xen_um.values)
    nx, ny = res2.to_moving_um(tab.nuc_x_um.values, tab.nuc_y_um.values)
    tab["cell_x_stage2_um"], tab["cell_y_stage2_um"] = cx, cy
    tab["cell_x_refined_um"], tab["cell_y_refined_um"] = cx + tab.dx_um, cy + tab.dy_um
    tab["nuc_x_stage2_um"], tab["nuc_y_stage2_um"] = nx, ny
    tab["nuc_x_refined_um"], tab["nuc_y_refined_um"] = nx + tab.dx_um, ny + tab.dy_um
    hpx = m_img.px_um
    for k in ("cell", "nuc"):
        for st in ("stage2", "refined"):
            for ax in ("x", "y"):
                tab["%s_%s_%s_px" % (k, ax, st)] = tab["%s_%s_%s_um" % (k, ax, st)] / hpx
    tab = tab.rename(columns={"score": "match_score", "ncc0": "match_score_stage2", "peak2": "match_peak2",
                              "nb_dev_um": "neighbour_dev_um", "nb_n": "neighbour_n"})
    tab["match_confidence"] = tab.match_score
    tab.to_parquet(out / "cell_anchor.parquet")
    T["write_s"] = time.time() - t0

    rep = dict(params=p, n_cells=int(len(tab)), summary=summarise(tab.rename(columns={"shift_um": "shift_um"}), p),
               canonical_segmentation_unchanged=True, timings=T)
    (out / "cell_anchor.json").write_text(json.dumps(rep, indent=1, default=float))
    return tab, rep


# ------------------------------------------------------------------------------------------- independent evaluation
def evaluate_independent(out_dir, xenium_dir, moving_path, stage2_dir, moving_kind=None, moving_pixel_size_um=None,
                         fixed_kind=None, fixed_pixel_size_um=None, workers=None, p=None, preset="he_dapi_affine"):
    """Checks that do not simply re-read the gate's own statistics (writes ``independent.json``):

    * NULL CONTROL: every proposed shift is rotated by a random angle (same length) and pushed through the same
      outline-contrast gate. Whatever contrast gain this 'accepted' set shows is selection bias, not alignment.
    * WIDE TEMPLATE: the NCC of a template with a 7 um margin (more surrounding context than the 3 um margin the
      shift was found with) at the accepted shift vs as registered; the same for the rotated shifts.
    """
    import pandas as pd

    from .loaders import open_pyramid
    from .nucleimatch import match_nuclei
    from .presets import get_preset
    from .register import load_result

    p = dict(CELL_ANCHOR, **(p or {}))
    out = Path(out_dir)
    nw = resolve_workers(workers)
    pre = get_preset(preset)
    res2 = load_result(stage2_dir)
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    tab = pd.read_parquet(out / "cell_anchor.parquet")
    T, rep = {}, {}
    rng = np.random.default_rng(p["seed"] + 7)
    acc = tab[tab.status == "accepted"].copy()
    # candidates of the null: cells that passed the matcher-only gates (reason in accepted / contrast / neighbour / topology)
    cand = tab[tab.reason.isin(["", "no_contrast_gain", "incoherent_neighbours", "new_overlap", "neighbour_conflict"])].copy()
    ang = rng.uniform(0, 2 * np.pi, len(cand))
    s = np.hypot(cand.sx_um, cand.sy_um).values
    cand["sx_null"], cand["sy_null"] = s * np.cos(ang), s * np.sin(ang)
    t0 = time.time()
    cn = cand.rename(columns={"sx_null": "sx_n", "sy_null": "sy_n"})[["cell_id", "nuc_x_um", "nuc_y_um", "sx_n", "sy_n"]]
    cn = add_translation(cn, res2, "sx_n", "sy_n", "tx_um", "ty_um")
    c_null = contrast_table(res2, xenium_dir, m_img, pre.moving_channel, cn.cell_id.values, cn[["cell_id", "tx_um", "ty_um"]], nw)
    cand = cand.merge(c_null[["cell_id", "contrast"]].rename(columns={"contrast": "contrast_null"}), on="cell_id", how="left")
    T["null_contrast_s"] = time.time() - t0
    gain_real = cand.contrast_prop - cand.contrast_before
    gain_null = cand.contrast_null - cand.contrast_before
    pass_real = gain_real >= p["min_contrast_gain"]
    pass_null = gain_null >= p["min_contrast_gain"]
    rep["null_control"] = dict(
        n_candidates=int(len(cand)),
        frac_passing_contrast_gate_real=float(pass_real.mean()), frac_passing_contrast_gate_null=float(pass_null.mean()),
        mean_contrast_gain_all_candidates_real=float(gain_real.mean()), mean_contrast_gain_all_candidates_null=float(gain_null.mean()),
        mean_contrast_gain_gated_real=float(gain_real[pass_real].mean()), mean_contrast_gain_gated_null=float(gain_null[pass_null].mean()))
    # wide template
    t0 = time.time()
    from .apply import load_xenium_polygons

    nuc = load_xenium_polygons(xenium_dir, "nucleus")
    nuc = nuc[nuc.cell_id.isin(acc.cell_id.values)]
    for name, cols in (("real", ("sx_um", "sy_um")), ("null", None)):
        if cols:
            pr = acc[["cell_id", cols[0], cols[1]]].rename(columns={cols[0]: "dx_um", cols[1]: "dy_um"})
        else:
            a2 = rng.uniform(0, 2 * np.pi, len(acc))
            m = np.hypot(acc.sx_um, acc.sy_um).values
            pr = pd.DataFrame(dict(cell_id=acc.cell_id.values, dx_um=m * np.cos(a2), dy_um=m * np.sin(a2)))
        w = match_nuclei(res2, xenium_dir, xenium_dir, moving_path, pre.fixed_channel, pre.moving_channel, fixed_kind,
                         moving_kind, fixed_pixel_size_um, moving_pixel_size_um, workers=nw, search_um=p["search_um"],
                         margin_um=p["wide_margin_um"], nuclei=nuc, predicted=pr)
        g = (w.ncc_pred - w.ncc0).dropna()
        rep["wide_template_" + name] = dict(n=int(len(g)), median_ncc_gain=float(g.median()), mean_ncc_gain=float(g.mean()),
                                            frac_positive=float((g > 0).mean()))
    T["wide_s"] = time.time() - t0
    rep["timings"] = T
    (out / "independent.json").write_text(json.dumps(rep, indent=1, default=float))
    return rep
