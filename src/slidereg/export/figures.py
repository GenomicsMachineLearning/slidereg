"""Figures of an export and the window QC of the transform it was made with."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ..core.channels import nuclear_channel, resolve_channel_index
from ..io.images import Image, _AddChannel
from ..qc.figures import draw_side_by_side, make_case_overlay_grid, make_cell_outline_panels
from ..qc.windows import fine_summary, qc_by_case, run_fine_qc
from ..refine.relax import KIND
from .sdata import STAINS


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
    for k, (row, roi) in enumerate(zip(axes, rois)):
        r0, r1, c0, c1 = roi["window_px"]
        img = np.asarray(target_img.data[:, r0:r1, c0:c1])
        base = np.moveaxis(img, 0, -1) if target_img.rgb else _norm(img[resolve_channel_index(nuclear_channel, target_img.channel_names)])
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
        row[2].set_title("moved (blue), overlap (red),\ngap (green), vacated (yellow)")
        dapi = _norm(np.asarray(z["xenium_dapi_stage2"][r0:r1, c0:c1]))
        row[3].imshow(np.dstack([nuc_t, dapi, nuc_t]))
        row[3].set_title(f"Xenium DAPI (green),\ntarget {nuclear_channel} (magenta)")
        for ax in row[:4]:
            ax.set_xticks([])
            ax.set_yticks([])
        row[0].set_ylabel(f"{k + 1}: {roi['reason']}\nrows {r0}-{r1}, cols {c0}-{c1}", fontsize=9)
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
                 f"{(rois[0]['window_px'][1] - rois[0]['window_px'][0]) * px_um:.0f} um; arrows: applied shift at true scale", y=0.998)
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
    ax[2].hist(np.clip(a, -0.5, 0.5), bins=80, color="0.3", log=len(a) > 0)
    ax[2].set_xlabel("cell area change final / stage 2 - 1 (clipped at +-0.5)")
    ax[2].set_title(f"{len(a):,} cells shifted or relaxed")
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)


def draw_all_images(target_img, nuclear, moved, work, t, polygons, px_um, seed, out_png):
    """Every image of the export in the same windows with the final cell outlines: the target, the Xenium DAPI, each Xenium
    stain and each further image (colour, or its nuclear channel)."""
    import zarr

    def image(path, channels, factor=1, rgb=False):
        z = zarr.open(str(path), mode="r")
        px = factor * px_um
        return Image(_AddChannel(z) if z.ndim == 2 else z, px, px, z.shape[-2:], channels, rgb)

    views = [("target" if target_img.rgb else f"target {nuclear}", target_img, None if target_img.rgb else nuclear),
             ("Xenium DAPI", image(work / "xenium_dapi_stage2.zarr", ["DAPI"]), "DAPI")]
    for name, m in moved.items():
        rgb = m.channels == ["R", "G", "B"]
        img = image(m.path, m.channels, m.factor, rgb)
        if name == STAINS:
            views += [(f"Xenium {c}", img, c) for c in m.channels]
        elif rgb:
            views.append((name, img, None))
        else:
            channel = _nuclear_or_first(m.channels)
            views.append((f"{name} {channel}", img, channel))
    pick = np.random.default_rng(seed).permutation(np.flatnonzero(t.cell_final_n_px > 0))[:200]
    centres = np.column_stack([t.cell_final_x_px, t.cell_final_y_px])[pick] * px_um
    outlines = lambda b: polygons.cx[b[0] / px_um:b[2] / px_um, b[1] / px_um:b[3] / px_um].geometry.affine_transform(
        [px_um, 0, 0, px_um, 0, 0])
    return draw_side_by_side(views, outlines, centres, out_png, "All images on the target grid with the final cell outlines")


def _nuclear_or_first(channels):
    try:
        return nuclear_channel(channels)
    except ValueError:
        return channels[0]


def window_qc(res2, pair, out, samples_geojson, p, workers=None):
    """QC of the tissue transform (stage 2) in ``qc_windows`` random tissue windows of ``qc_win_um`` at full resolution
    (``qc.windows.run_fine_qc``: the remaining shift between Xenium DAPI and the target's nuclear channel, NCC), overall, with
    signal only (NCC >= 0.3) and per sample (``qc_by_case``), plus two figures: one nucleus overlay per sample
    (``qc.figures.make_case_overlay_grid``) and Xenium cell outlines on the target in the worst and best samples
    (``make_cell_outline_panels``). Writes ``qc/window_qc.csv``, ``qc/window_qc_by_sample.csv``,
    ``figures/qc_nuclei_by_sample.png``, ``figures/qc_cell_outlines.png``. Returns the summary."""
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
    df = run_fine_qc(res2, pair, n=p["qc_windows"], win_um=p["qc_win_um"], seed=p["seed"], workers=workers)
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
    make_case_overlay_grid(res2, pair, geo, out / "figures" / "qc_nuclei_by_sample.png", p["in_px_um"], p["qc_roi_um"],
                           seed=p["seed"], case_medians=med)
    ranked = [c for c in by.case if c != "unassigned" and by.set_index("case").n[c] >= 20] or \
             [c for c in by.case if c != "unassigned"]
    k = p["qc_outline_panels"] // 2
    cases = list(dict.fromkeys(ranked[:k] + ranked[-(p["qc_outline_panels"] - k):]))       # worst and best
    if cases:
        make_cell_outline_panels(res2, pair, geo, out / "figures" / "qc_cell_outlines.png", cases=cases,
                                 in_px_um=p["in_px_um"], size_um=p["qc_roi_um"], seed=p["seed"])
    return summ
