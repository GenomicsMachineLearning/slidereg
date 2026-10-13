"""DEPRECATED (not part of the current workflow; see docs/deprecated/): use the export-final ROI figures.

Figures of the cell-anchor refinement: ROI panels (what moved, what was rejected, what was left alone) and a summary."""
from __future__ import annotations

from ._deprecated import deprecated

import json
import logging
from pathlib import Path

import numpy as np

log = logging.getLogger("slidereg")

ACC, REJ, S2 = "#d95f02", "#1b9e77", "#4c78a8"       # accepted (moved), rejected / flagged, stage-2 reference


def select_rois(tab, size_um=60.0, seed=0):
    """Windows (H&E um) chosen from the table: the two with the largest summed accepted shift, a typical accepted one, a
    well-aligned one (many cells, none moved), one with many overlap / conflict rejections and one with 'shift_too_large'
    flags. Returns a list of (name, cx, cy)."""
    import pandas as pd

    t = tab[tab.has_nucleus].copy()
    t["gi"], t["gj"] = (t.nuc_x_stage2_um // size_um).astype(int), (t.nuc_y_stage2_um // size_um).astype(int)
    g = t.groupby(["gi", "gj"])
    agg = pd.DataFrame(dict(n=g.size(), acc=g.apply(lambda q: (q.status == "accepted").sum()),
                            shiftsum=g.apply(lambda q: q.dx_um.pow(2).add(q.dy_um.pow(2)).pow(.5).sum()),
                            overlap=g.apply(lambda q: (q.reason.isin(["new_overlap", "neighbour_conflict"])).sum()),
                            toolarge=g.apply(lambda q: (q.reason == "shift_too_large").sum())))
    agg = agg[agg.n >= 40]
    rng = np.random.default_rng(seed)
    picks = []
    ctr = lambda ij: ((ij[0] + .5) * size_um, (ij[1] + .5) * size_um)
    used = set()
    for name, col, k in (("most cells moved", "acc", 2), ("largest accepted shifts (>= 5 moved)", "shiftsum", 1),
                         ("overlap / conflict rejections", "overlap", 1), ("shift_too_large flags", "toolarge", 1)):
        pool = agg[(agg.acc >= 5) & (agg.acc < agg.acc.max())] if col == "shiftsum" else agg
        n = 0
        for ij in pool.sort_values(col, ascending=False).index:
            if ij in used:
                continue
            used.add(ij); picks.append((name,) + ctr(ij)); n += 1
            if n == k:
                break
    quiet = agg[agg.acc == 0]
    if len(quiet):
        picks.append(("well aligned, nothing moved",) + ctr(quiet.index[rng.integers(len(quiet))]))
    return picks


@deprecated("the export-final ROI figures")
def make_roi_figure(out_dir, moving_path, out_png, moving_kind=None, moving_pixel_size_um=None, size_um=60.0, dpi=100):
    import geopandas as gpd
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import shapely
    from matplotlib.collections import PolyCollection

    from .loaders import open_pyramid

    out = Path(out_dir)
    tab = pd.read_parquet(out / "cell_anchor.parquet")
    G = {k: gpd.read_parquet(out / (k + ".parquet")) for k in ("cell_stage2", "cell_refined", "nucleus_stage2", "nucleus_refined")}
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    px = m_img.px_um
    rois = select_rois(tab, size_um)
    fig, axes = plt.subplots(len(rois), 3, figsize=(15, 5.0 * len(rois)), constrained_layout=True)
    axes = np.atleast_2d(axes)
    acc_ids = set(tab.cell_id[tab.status == "accepted"])
    for ax, (name, cx, cy) in zip(axes, rois):
        x0, x1, y0, y1 = cx - size_um / 2, cx + size_um / 2, cy - size_um / 2, cy + size_um / 2
        q = tab[(tab.nuc_x_stage2_um >= x0) & (tab.nuc_x_stage2_um < x1) & (tab.nuc_y_stage2_um >= y0) & (tab.nuc_y_stage2_um < y1)]
        ids = set(q.cell_id)
        a0, a1, b0, b1 = int(x0 / px), int(x1 / px), int(y0 / px), int(y1 / px)
        he = np.moveaxis(np.asarray(m_img.data[:, b0:b1, a0:a1]), 0, -1)

        def rings(key):
            g = G[key]
            sel = g[g.cell_id.isin(ids)]
            return sel.cell_id.values, [np.column_stack([shapely.get_coordinates(shapely.get_rings(p)[0])[:, 0] / px,
                                                         shapely.get_coordinates(shapely.get_rings(p)[0])[:, 1] / px])
                                        for p in sel.geometry.values]

        for a in ax:
            a.imshow(he, extent=(a0, a1, b1, b0))
            a.set_xlim(a0, a1); a.set_ylim(b1, b0); a.set_xticks([]); a.set_yticks([])
        for key, edge, lw in (("cell_stage2", "white", .4), ("nucleus_stage2", S2, .9)):
            cid, rr = rings(key)
            ax[0].add_collection(PolyCollection(rr, facecolors="none", edgecolors=edge, linewidths=lw * 1.6))
        # panel 2: refined; moved cells in orange, the rest unchanged (blue)
        for key, lw in (("cell_refined", .4), ("nucleus_refined", .9)):
            cid, rr = rings(key)
            ismoved = np.array([c in acc_ids for c in cid])
            for flag, col in ((False, S2), (True, ACC)):
                sub = [r for r, m in zip(rr, ismoved) if m == flag]
                if sub:
                    ax[1].add_collection(PolyCollection(sub, facecolors="none", edgecolors=col if key == "nucleus_refined" else
                                                        ("white" if not flag else "#ffd29a"), linewidths=lw))
        # panel 3: both on the picture + arrows; rejected-for-size / topology marked
        cid, rs = rings("nucleus_stage2")
        cid2, rr = rings("nucleus_refined")
        ax[2].add_collection(PolyCollection(rs, facecolors="none", edgecolors=S2, linewidths=.7))
        mv = q[q.status == "accepted"]
        ax[2].add_collection(PolyCollection([r for c, r in zip(cid2, rr) if c in acc_ids], facecolors="none", edgecolors=ACC, linewidths=.9))
        if len(mv):
            ax[2].quiver(mv.nuc_x_stage2_um / px, mv.nuc_y_stage2_um / px, mv.dx_um / px, mv.dy_um / px, angles="xy",
                         scale_units="xy", scale=0.2, color="k", width=.004)
        for rs_, mk in (("shift_too_large", "X"), ("new_overlap", "s"), ("neighbour_conflict", "s"), ("ambiguous_peak", "D"),
                        ("incoherent_neighbours", "^")):
            r = q[q.reason == rs_]
            if len(r):
                ax[2].scatter(r.nuc_x_stage2_um / px, r.nuc_y_stage2_um / px, marker=mk, s=28, facecolors="none", edgecolors=REJ,
                              linewidths=1.2, label=rs_)
        h, lab = ax[2].get_legend_handles_labels()
        if h:
            ax[2].legend(h, lab, fontsize=6, loc="lower left", framealpha=.8)
        nacc = int((q.status == "accepted").sum())
        cb = mv.contrast_before.median() if nacc else np.nan
        ca = mv.contrast_after.median() if nacc else np.nan
        ax[0].set_title("%s | stage 2 nuclei (blue), cells (white)" % name, fontsize=8)
        ax[1].set_title("refined: moved cells orange, unchanged blue | %d of %d cells moved" % (nacc, len(q)), fontsize=8)
        ax[2].set_title("stage 2 (blue) -> refined (orange); arrows x5 | moved cells' contrast %s" % ("%.2f -> %.2f" % (cb, ca) if nacc else "-"), fontsize=8)
    fig.suptitle("Cell-anchor refinement, %.0f um windows on the H&E (rejected cells keep their stage-2 position)" % size_um, fontsize=11)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)
    return rois


@deprecated("the export-final ROI figures")
def make_summary_figure(out_dir, out_png, dpi=110):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    out = Path(out_dir)
    tab = pd.read_parquet(out / "cell_anchor.parquet")
    rep = json.loads((out / "cell_anchor.json").read_text())
    ind = json.loads((out / "independent.json").read_text()) if (out / "independent.json").exists() else None
    fig, ax = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    # (a) reasons
    r = pd.Series(rep["summary"]["reasons"]).sort_values()
    cols = [ACC if k == "accepted" else "#8c8c8c" for k in r.index]
    ax[0, 0].barh(r.index, r.values, color=cols)
    ax[0, 0].set_xscale("log")
    for i, v in enumerate(r.values):
        ax[0, 0].text(v * 1.05, i, "%d (%.1f%%)" % (v, 100 * v / len(tab)), va="center", fontsize=7)
    ax[0, 0].set_xlim(right=r.max() * 8)
    ax[0, 0].set_title("what happened to the %d cells" % len(tab), fontsize=10)
    # (b) shift distributions
    acc = tab[tab.status == "accepted"]
    allp = tab[tab.match_score.notna() & tab.has_nucleus]
    bins = np.linspace(0, 6, 61)
    ax[0, 1].hist(np.hypot(allp.tx_um, allp.ty_um), bins=bins, color="#bbbbbb", label="proposed (all matched cells)")
    ax[0, 1].hist(acc.shift_um, bins=bins, color=ACC, label="applied (accepted)")
    ax[0, 1].axvline(rep["params"]["max_shift_um"], color="k", ls="--", lw=1)
    ax[0, 1].set_yscale("log"); ax[0, 1].legend(fontsize=8); ax[0, 1].set_xlabel("shift magnitude (um)")
    ax[0, 1].set_title("residual translation: proposed vs applied (dashed = max allowed)", fontsize=10)
    # (c) tile map of the accepted fraction
    T = 250.0
    gi, gj = (tab.nuc_x_stage2_um // T).astype(int), (tab.nuc_y_stage2_um // T).astype(int)
    m = tab.assign(gi=gi, gj=gj, a=(tab.status == "accepted")).groupby(["gj", "gi"]).a.agg(["mean", "size"])
    m = m[m["size"] >= 40]["mean"].unstack()
    im = ax[1, 0].imshow(m.values * 100, cmap="Oranges", vmin=0, origin="upper", aspect="equal",
                         extent=(m.columns.min() * T, (m.columns.max() + 1) * T, (m.index.max() + 1) * T, m.index.min() * T))
    fig.colorbar(im, ax=ax[1, 0], shrink=.8, label="% of cells moved per 250 um tile")
    ax[1, 0].set_title("where cells were moved (H&E um)", fontsize=10)
    # (d) real vs null
    if ind:
        nc = ind["null_control"]
        lab = ["gain, gated\nreal", "gain, gated\nnull (rotated)", "gain, all cand.\nreal", "gain, all cand.\nnull"]
        val = [nc["mean_contrast_gain_gated_real"], nc["mean_contrast_gain_gated_null"],
               nc["mean_contrast_gain_all_candidates_real"], nc["mean_contrast_gain_all_candidates_null"]]
        ax[1, 1].bar(lab, val, color=[ACC, "#bbbbbb", ACC, "#bbbbbb"])
        for i, v in enumerate(val):
            ax[1, 1].text(i, v, "%.2f" % v, ha="center", va="bottom" if v >= 0 else "top", fontsize=8)
        w, wn = ind["wide_template_real"], ind["wide_template_null"]
        ax[1, 1].set_title("outline-contrast gain (mean) real vs rotated-shift null\nwide-template NCC gain, accepted: real %+.3f, null %+.3f"
                           % (w["median_ncc_gain"], wn["median_ncc_gain"]), fontsize=9)
        ax[1, 1].axhline(0, color="k", lw=.6)
    fig.suptitle("Cell-anchor refinement on top of stage 2: summary", fontsize=12)
    fig.savefig(out_png, dpi=dpi)
    plt.close(fig)


# --------------------------------------------------------------------------------------------- H&E tile-lookup mode
@deprecated("the export-final ROI figures")
def make_tile_figures(out_dir, xenium_dir, stage2_dir, moving_path, out_prefix, moving_kind=None, moving_pixel_size_um=None,
                      size_um=60.0, tile_um=24.0, n_gallery=10, seed=0, dpi=100):
    """Figures of the H&E tile-lookup mode (Xenium masks are not moved): (1) ROI windows with the canonical outlines, the
    stage-2 tile boxes (blue) and the refined tile boxes (orange) of the cells whose offset was accepted; (2) a gallery of
    the tiles of accepted cells with the largest shifts: the tile at the stage-2 centre vs at the refined centre, with
    the cell's own (unchanged) outline. Writes ``<out_prefix>_rois.png`` and ``<out_prefix>_gallery.png``."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import shapely
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Rectangle

    from .apply import load_xenium_polygons, transform_polygons
    from .loaders import open_pyramid
    from .register import load_result

    out = Path(out_dir)
    tab = pd.read_parquet(out / "cell_anchor.parquet")
    res2 = load_result(stage2_dir)
    m_img = open_pyramid(moving_path, moving_kind, moving_pixel_size_um)[0]
    px = m_img.px_um
    cells = transform_polygons(load_xenium_polygons(xenium_dir, "cell"), res2, to="um", add_centroid=False)
    nuc = transform_polygons(load_xenium_polygons(xenium_dir, "nucleus"), res2, to="um", add_centroid=False)
    cells, nuc = cells.set_index("cell_id", drop=False), nuc.set_index("cell_id", drop=False)

    def crop(x0, x1, y0, y1):
        a0, a1, b0, b1 = int(x0 / px), int(x1 / px), int(y0 / px), int(y1 / px)
        return np.moveaxis(np.asarray(m_img.data[:, b0:b1, a0:a1]), 0, -1), (a0, a1, b1, b0)

    def ring(g):
        return np.column_stack([shapely.get_coordinates(shapely.get_rings(g)[0])[:, 0] / px,
                                shapely.get_coordinates(shapely.get_rings(g)[0])[:, 1] / px])

    # (1) ROIs
    tab["has_nucleus"] = tab.has_nucleus.astype(bool)
    rois = select_rois(tab.rename(columns={"nuc_x_stage2_um": "nuc_x_stage2_um"}), size_um, seed)
    fig, axes = plt.subplots(len(rois), 2, figsize=(11, 5.3 * len(rois)), constrained_layout=True)
    axes = np.atleast_2d(axes)
    for ax, (name, cx, cy) in zip(axes, rois):
        x0, x1, y0, y1 = cx - size_um / 2, cx + size_um / 2, cy - size_um / 2, cy + size_um / 2
        q = tab[(tab.cell_x_stage2_um >= x0) & (tab.cell_x_stage2_um < x1) & (tab.cell_y_stage2_um >= y0) & (tab.cell_y_stage2_um < y1)]
        he, ext = crop(x0, x1, y0, y1)
        ids = q.cell_id.values
        rc = [ring(g) for g in cells.geometry.loc[ids].values]
        rn = [ring(g) for g in nuc.geometry.loc[q.cell_id[q.has_nucleus]].values]
        for a in ax:
            a.imshow(he, extent=ext)
            a.add_collection(PolyCollection(rc, facecolors="none", edgecolors="white", linewidths=.4))
            a.add_collection(PolyCollection(rn, facecolors="none", edgecolors=S2, linewidths=.8))
            a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.set_xticks([]); a.set_yticks([])
        acc = q[q.status == "accepted"]
        h = tile_um / 2 / px
        for _, r in acc.iterrows():
            ax[0].add_patch(Rectangle((r.cell_x_stage2_px - h, r.cell_y_stage2_px - h), 2 * h, 2 * h, fill=False, edgecolor=S2, lw=.8, ls="--"))
            ax[1].add_patch(Rectangle((r.cell_x_refined_px - h, r.cell_y_refined_px - h), 2 * h, 2 * h, fill=False, edgecolor=ACC, lw=.9))
        if len(acc):
            ax[1].quiver(acc.cell_x_stage2_px, acc.cell_y_stage2_px, acc.dx_um / px, acc.dy_um / px, angles="xy", scale_units="xy",
                         scale=0.2, color="k", width=.004)
        ax[0].set_title("%s | canonical outlines (unchanged) + stage-2 tile boxes (%d accepted)" % (name, len(acc)), fontsize=8)
        ax[1].set_title("same outlines + refined tile boxes (orange), offset arrows x5", fontsize=8)
    fig.suptitle("H&E tile lookup: tile centre = stage-2 position + accepted residual (%.0f um tiles drawn); Xenium masks never move" % tile_um, fontsize=10)
    fig.savefig(str(out_prefix) + "_rois.png", dpi=dpi)
    plt.close(fig)
    # (2) gallery
    acc = tab[(tab.status == "accepted") & (tab.shift_um >= 1.5)]
    pick = acc.sample(min(n_gallery, len(acc)), random_state=seed)
    fig, axes = plt.subplots(len(pick), 2, figsize=(6.4, 3.3 * len(pick)), constrained_layout=True)
    axes = np.atleast_2d(axes)
    for ax, (_, r) in zip(axes, pick.iterrows()):
        for a, (x, y), lab in ((ax[0], (r.cell_x_stage2_um, r.cell_y_stage2_um), "stage 2"), (ax[1], (r.cell_x_refined_um, r.cell_y_refined_um), "refined")):
            he, ext = crop(x - tile_um / 2, x + tile_um / 2, y - tile_um / 2, y + tile_um / 2)
            a.imshow(he, extent=ext)
            for g, col in ((cells.geometry.loc[r.cell_id], "white"), (nuc.geometry.loc[r.cell_id] if r.has_nucleus else None, S2)):
                if g is not None:
                    a.add_collection(PolyCollection([ring(g)], facecolors="none", edgecolors=col, linewidths=1.0))
            a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.set_xticks([]); a.set_yticks([])
            a.set_title("%s tile | %s | |d|=%.1f um" % (lab, r.cell_id, r.shift_um) if lab == "stage 2" else
                        "%s tile | contrast %.2f -> %.2f" % (lab, r.contrast_before, r.contrast_after), fontsize=7)
    fig.suptitle("tile at the stage-2 centre vs the refined centre (outline = the unchanged Xenium cell / nucleus)", fontsize=8)
    fig.savefig(str(out_prefix) + "_gallery.png", dpi=dpi)
    plt.close(fig)
    return rois
