"""The cell table of an export and the summary of the cell refinement."""
from __future__ import annotations

import numpy as np

from ..refine.relax import KIND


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
    src = per.n_px_source.astype(float).fillna(-1).values                     # a column of None when nothing was shifted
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
