"""REPORT.md and REPORT.html of an export: every number is read from the QC dict (``qc/refinement_qc.json``) or the cell table."""
from __future__ import annotations

import base64
import html
import io
import re
from pathlib import Path
from types import SimpleNamespace

from ..qc.verdict import describe

STYLE = ("body{font-family:system-ui,sans-serif;max-width:1200px;margin:2rem auto;padding:0 1rem;line-height:1.5}"
         "img{max-width:100%}table{border-collapse:collapse;font-size:13px}td,th{border:1px solid #ddd;padding:3px 8px}"
         "code{background:#f6f8fa;padding:0 3px}")


def write_report(path, slide, qc, rois, t=None):
    """Write ``path`` (self-contained HTML, figures embedded) and its Markdown source next to it."""
    import markdown

    path = Path(path)
    r = SimpleNamespace(slide=slide, qc=qc, rois=rois, t=t, root=path.parent, refined=qc["decision"].get("cell_refinement", True))
    sections = (_head, _decision, _refinement, _quality, _transcripts, _protein, _moved_images, _window_qc, _samples, _checksum,
                _logic, _parameters, _largest_shifts, _figures, _caveats)
    text = "\n".join(line for section in sections for line in section(r))
    path.with_suffix(".md").write_text(text)
    body = markdown.markdown(text, extensions=["tables"])

    def embed(m):                                          # figures as JPEG (quality 85): a fraction of the PNG size, same look
        from PIL import Image

        buf = io.BytesIO()
        Image.open(r.root / m.group(1)).convert("RGB").save(buf, "JPEG", quality=85, optimize=True)
        return 'src="data:image/jpeg;base64,%s"' % base64.b64encode(buf.getvalue()).decode()

    body = re.sub(r'src="(figures/[^"]+\.png)"', embed, body)
    path.write_text(f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(slide)} final export"
                    f"</title><style>{STYLE}</style></head><body>{body}</body></html>")


def _f(x, k=3):
    return "n/a" if x is None else (f"{x:.{k}f}" if isinstance(x, float) else f"{x:,}" if isinstance(x, int) else str(x))


def _pct(x, k=1):
    return f"{100 * x:.{k}f}%"


def _target_label(r):
    """'CODEX' for the table codex_protein, and so on."""
    return str(r.qc["grid"].get("target_name", "codex")).upper()


# ----------------------------------------------------------------------------------------------------------------- sections
def _head(r):
    g = r.qc["grid"]
    slide = next(f for f in (f"{r.slide}.zarr.tar.gz", f"{r.slide}.zarr") if (r.root / f).exists())
    lines = [f"# Final export: {r.slide}", "",
             f"Target: `{g['target']}` ({g['shape'][0]:,} x {g['shape'][1]:,} px, {g['pixel_size_um']:.4f} um/px). Whole slide: `{slide}`; "
             + ("per sample: `samples/`; " if r.qc.get("samples") else "")
             + "tables in `tables/`, QC in `qc/`, figures in `figures/`. Transcripts keep Xenium's cell assignment.", ""]
    if check := r.qc.get("registration_check"):
        lines += ["Check of the registration: " + "; ".join(f"**{k}** {describe(v)}" for k, v in check.items()) + ".", ""]
        if any(v["verdict"] != "good" for v in check.values()):
            lines += ["**An image is not registered well everywhere. Look at `qc/all_images.png` and `qc/window_map.png` of the registration "
                      "before you use these cells.**", ""]
    if warning := (r.qc.get("window_qc") or {}).get("warning"):
        lines += [f"**{warning} Look at `figures/qc_nuclei_by_sample.png` before you use these cells.**", ""]
    return lines


def _decision(r):
    d = r.qc["decision"]
    if not r.refined:
        return ["## Decision", "", "- The cell refinement was not run: every cell stays where the registration puts it, final = stage 2.", ""]
    if d.get("n_candidates") == 0:
        return ["## Decision", "", "- No cell is a candidate for a shift of its own (every matched nucleus already sits where the "
                "registration puts it, or has no clear match), final = stage 2.", ""]
    return ["## Decision", "",
            f"- Null control (contrast-gate pass rate, real vs proposals rotated by a random angle): {_f(d['null_pass_rate_real'])} vs "
            f"{_f(d['null_pass_rate_null'])}, ratio **{_f(d['null_ratio'], 2)}** (required >= {d['null_ratio_min']}) -> "
            f"**{'passed' if d['null_control_passed'] else 'FAILED'}**.",
            f"- Proposals computed on this stage-2 transform: {d['proposals_match_stage2']} (max recompute deviation {d['max_t_recompute_dev_um']:.2e} um).",
            f"- Per-cell shifts applied: **{d['apply_shifts']}**" + ("" if d["apply_shifts"] else " -> final = stage 2."), ""]


def _refinement(r):
    qc, px = r.qc, r.qc["pixels"]
    if not r.refined:
        return ["## Cells", "", f"{_f(qc['n_cells'])} cells; {_f(qc['retained_cells']['final'])} have pixels on the target image.", ""]
    sa, ac = qc["shift_um_applied"] or {}, qc["area_change_cell"] or {}
    return ["## Cell-level refinement", "",
            "| quantity | value |", "|---|---|",
            f"| cells | {_f(qc['n_cells'])} |",
            f"| proposals (matched nucleus) | {_f(qc['proposed']['n'])} ({_pct(qc['proposed']['frac'])}) |",
            f"| accepted by the frozen gates | {_f(qc['accepted']['n'])} ({_pct(qc['accepted']['frac'], 2)}) |",
            f"| shift applied (after reverts) | {_f(qc['applied']['n'])} ({_pct(qc['applied']['frac'], 2)}); reverted {_f(qc['applied']['reverted'])} |",
            f"| shifted cells whose pixels changed | {_f(qc['shifted_pixels_changed']['n'])} |",
            f"| applied shift, median / p90 / max (um) | {_f(sa.get('median'))} / {_f(sa.get('p90'))} / {_f(sa.get('max'))} |",
            f"| nucleus-outline contrast of shifted cells, before -> after (median) | {_f(qc['contrast_applied']['before_median'])} -> "
            f"{_f(qc['contrast_applied']['after_median'])} |",
            f"| overlap pixels resolved | {_f(px['overlap_resolved'])} ({px['overlap_resolved_um2']:.1f} um2) |",
            f"| gap pixels filled | {_f(px['gap_filled'])} ({px['gap_filled_um2']:.1f} um2) |",
            f"| vacated pixels left as background | {_f(px['vacated_background'])} |",
            f"| final mask pixels identical to their source geometry | {_pct(px['frac_final_px_identical_to_source'], 3)} |",
            f"| source pixels kept | {_pct(px['frac_source_px_kept'], 3)} |",
            f"| cells with a relaxed boundary | {_f(qc['boundary_relaxed'])} |",
            f"| cell area change (shifted or relaxed), median / p99 / max | {_f(ac.get('median'))} / {_f(ac.get('p99'))} / {_f(ac.get('max'))} |",
            f"| cells retained stage 2 -> final | {_f(qc['retained_cells']['stage2'])} -> {_f(qc['retained_cells']['final'])} |",
            f"| lost cell ids / empty final nuclei | {len(qc['lost_cell_ids'])} / {len(qc['empty_nucleus_cell_ids'])} |", "",
            "Flags (cells): " + ", ".join(f"{k} {v:,}" for k, v in qc["flags"].items()), "",
            "Rejection reasons of the proposals: " + ", ".join(f"{k} {v:,}" for k, v in qc["rejection_reasons"].items()), ""]


def _quality(r):
    c = r.qc["contrast_qc"]
    if not c["n_measured"]:
        return []
    return ["## Cell quality (nucleus-outline contrast)", "",
            "Contrast of the Xenium nucleus outline on the target nuclear channel at the cell's final position. A cell fails when its "
            f"contrast is in the lowest {100 * c['quantile']:.0f}% of all measured cells (threshold **{c['threshold']:.3f}**; "
            f"`qc_contrast_status`, `contrast_final`, `contrast_percentile`). Failed {c['n_fail']:,} of {c['n_measured']:,} measured cells; "
            f"not measured (no nucleus / at the image edge) {c['n_not_measured']:,}; contrast < 0 in {_pct(c['frac_contrast_below_0'])} of "
            f"measured cells; median contrast stage 2 {c['median_stage2']:.3f} -> final {c['median_final']:.3f}. A median / MAD fence or a "
            "two-component mixture flags nothing on the slides this rule was made on (no separate low mode), hence the percentile rule.", ""]


def _transcripts(r):
    tx = r.qc["transcripts"]
    lines = ["## Transcripts", "",
             f"{tx['n_transcripts']:,} transcripts ({tx['n_assigned']:,} assigned to a cell). Assigned transcripts outside their own cell "
             f"mask: stage 2 {_pct(tx['frac_assigned_outside_stage2_mask'], 2)}, final {_pct(tx['frac_assigned_outside_final_mask'], 2)} "
             "(Xenium's assignment is kept).", ""]
    if not r.refined:
        return lines
    return lines + ["| cells | n | outside own mask, stage 2 | final |", "|---|---|---|---|"] + [
        f"| {k.replace('_', ' ')} | {v['cells']:,} | {_pct(v['outside_stage2'], 2)} | {_pct(v['outside_final'], 2)} |"
        for k, v in tx.get("by_group", {}).items()] + [
        "", "The rise for shifted / relaxed cells comes from overlap resolution: contested pixels a cell lost to a deeper neighbour keep "
        "their transcripts with the original cell (`n_tx_outside_final_mask` per cell).", ""]


def _protein(r):
    p = r.qc.get("protein")
    if not p:
        return []
    table = f"{r.qc['grid'].get('target_name', 'codex')}_protein"
    return [f"## {_target_label(r)} protein", "",
            f"All {len(p['channels_aggregated'])} channels aggregated (none excluded) over nucleus, cell and cytoplasm (final masks: "
            f"table `{table}`; stage 2 in `qc/{table}_stage2.parquet`).",
            f"{p['stage2'].get('marker', 'DAPI')} nuclear enrichment (median log2 nucleus / cytoplasm): stage 2 {p['stage2']['median']:.3f} -> "
            f"final {p['final']['median']:.3f}.", ""]


def _moved_images(r):
    stains, images = r.qc.get("xenium_stains"), r.qc.get("images") or {}
    if not stains and not images:
        return []
    lines = ["## Other images on the target grid", "", "| image | channels | pixel size (um) | per-cell table, masks it is measured on |", "|---|---|---|---|"]
    if stains:
        lines += [f"| `{stains['image']}` (Xenium stains) | {', '.join(stains['channels'])} | {r.qc['grid']['pixel_size_um']:.4f} | "
                  f"`{stains['table']}`, Xenium's own masks on the original pixels |"]
    lines += [f"| `{k}` ({v['path']}) | {', '.join(v['channels'])} | {v['pixel_size_um']:.4f} | "
              + (f"`{v['table']}`, stage-2 masks" + (f"; {v['cells_outside']:,} cells lie outside this image and have no value"
                                                     if v.get("cells_outside") else "") + " |" if v["table"] else "none (colour image) |")
              for k, v in images.items()]
    if (r.root / "figures" / "all_images.png").exists():
        lines += ["", "![all images](figures/all_images.png)", "", "*The same windows in every image, with the final cell outlines.*"]
    return lines + [""]


def _window_qc(r):
    w = r.qc.get("window_qc") or {}
    if not w.get("n"):
        return []
    ws = w["with_signal"]
    lines = ["## Window QC of the tissue transform", "",
             f"{w['n']} random {r.qc['params']['qc_win_um']:.0f} um tissue windows at full resolution: the shift still needed to match the "
             "Xenium DAPI to the target's nuclear channel under the stage-2 transform (`qc/window_qc.csv`). "
             "Windows with NCC < 0.3 have no shared signal (acellular tissue, edges, folds) and their shift is noise. "
             "The windows are not held out from the nucleus-level fits, so these numbers are optimistic: use them to "
             "find gross errors and outlier samples; the held-out per-nucleus accuracy is in the registration's "
             "`stage2/stage2.json` (H&E) or `codex_two_stage.json` (CODEX).", "",
             "| windows | n | median | p90 | > 1 um | > 2 um |", "|---|---|---|---|---|---|",
             f"| all | {w['n']} | {w['median_um']:.3f} | {w['p90_um']:.3f} | {_pct(w['frac_gt1um'])} | {_pct(w['frac_gt2um'])} |",
             f"| with signal (NCC >= 0.3) | {ws['n']} | {_f(ws['median_um'])} | {_f(ws['p90_um'])} | {_pct(ws['frac_gt1um'] or 0)} | "
             f"{_pct(ws['frac_gt2um'] or 0)} |", "",
             "Per sample (worst first; `qc/window_qc_by_sample.csv`):", "",
             "| sample | windows | median | p90 | > 2 um | median NCC |", "|---|---|---|---|---|---|"]
    lines += [f"| {k['case']} | {k['n']} | {k['median_um']:.3f} | {k['p90_um']:.3f} | {_pct(k['frac_gt2um'])} | {k['median_ncc']:.2f} |"
              for k in w["by_sample"]]
    pictures = (("nuclei per sample", "qc_nuclei_by_sample.png"), ("cell outlines", "qc_cell_outlines.png"))
    return lines + [""] + [f"![{alt}](figures/{fn})\n" for alt, fn in pictures if (r.root / "figures" / fn).exists()] + [
        "*Top: one nucleus overlay per sample (Xenium DAPI green, target nuclear channel magenta, white = aligned). "
        "Bottom: Xenium cell outlines on the target and on the Xenium DAPI in the worst and best samples.*", ""]


def _samples(r):
    rows = r.qc.get("samples")
    if not rows:
        return []
    outside = r.qc["n_cells"] - sum(k["n_cells"] for k in rows)
    return ["## Samples", "", f"{sum(1 for k in rows if k['file'])} sample archives in `samples/` (index `samples/{r.slide}__samples.csv`).", "",
            "| sample | cells | shifted | low contrast | file |", "|---|---|---|---|---|"] + [
            f"| {k['sample_id']} | {k['n_cells']:,} | {k['n_shifted']:,} | {k['n_low_contrast']:,} ({_pct(k['frac_low_contrast'] or 0)}) | "
            + (f"`{k['file']}` |" if k["file"] else "none: the target shows no cell of it |") for k in rows] + [
            "", f"Cells outside every sample polygon: {outside:,} (kept in the whole-slide archive).", ""]


def _checksum(r):
    c = r.qc.get("target_checksum")
    return [f"Target level 0 checksum identical to the source: **{c['identical']}**.", ""] if c else []


def _logic(r):
    lines = ["## Logic flow", "", "1. Canonical Xenium cell / nucleus masks (label_id = row + 1 of cells.parquet).",
             "2. Stage 2: every target pixel q takes the canonical label at T^-1(q) (stored tissue transform, nearest neighbour); the "
             "Xenium DAPI is resampled at the same positions."]
    if r.refined:
        lines += ["3. Per-cell proposals t (cell anchor, frozen gates); applied only if they belong to this transform and the null "
                  "control passes.",
                  "4. Clusters of shifted cells and the cells they touch; in each window: shifted cells claim T^-1(q - t) of the "
                  "canonical mask, single claims kept, contested pixels -> own nucleus protected > deeper in own translated mask > "
                  "nearer nucleus; gaps within r of a neighbour filled (never by the cell that left, connected to the body); broken "
                  "cells -> responsible shift reverted, iterate.",
                  "5. Final masks = stage 2 + recorded pixel changes; polygons traced from the masks; transcripts moved with their cell; "
                  "protein on the final masks; cell table, QC, SpatialData zarr, ROI figures.", ""]
    else:
        lines += ["3. Final masks = stage 2; polygons traced from the masks; transcripts through the same transform; protein on the "
                  "masks; cell table, QC, SpatialData zarr, figures.", ""]
    return lines


def _parameters(r):
    if not r.refined:
        return []
    p = r.qc["params"]
    return ["## Parameters", "", "| parameter | value | why |", "|---|---|---|",
            f"| r_gap_um / r_allow_um | {p['r_gap_um']} / {p['r_allow_um']} | gap filling and boundary repair stay within this distance of the moved masks |",
            f"| null_ratio_min | {p['null_ratio_min']} | shifts must pass the contrast gate this many times as often as randomly rotated ones |",
            f"| max_iter | {p['max_iter']} | revert-and-recheck rounds per window |",
            f"| area_flag | {p['area_flag']} | flag cells whose area changes by more than this fraction |",
            f"| roi_um / seed | {p['roi_um']} / {p['seed']} | ROI size, reproducible control choice |",
            "| cell-anchor gates | frozen CELL_ANCHOR | not tuned on these data |", ""]


def _largest_shifts(r):
    t = r.t
    if t is None or not t.shift_applied.any():
        return []
    cols = ["cell_id", "label_id", "anchor_shift_um", "anchor_dx_um", "anchor_dy_um", "anchor_confidence",
            "anchor_contrast_before", "anchor_contrast_after", "n_px_lost_overlap", "n_px_gap_gained", "cell_area_change"]
    top = t[t.shift_applied].nlargest(15, "anchor_shift_um")[cols].round(3)
    return ["## Largest applied shifts (first 15 rows; all in `tables/shifted_cells.parquet`)", "",
            "| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] + [
            "| " + " | ".join(str(v) for v in row) + " |" for row in top.itertuples(index=False)] + [""]


def _figures(r):
    lines = ["## Per-cell refinement figures" if r.refined else "## Overview", "", "![overview](figures/overview.png)", ""]
    if not r.rois:
        return lines + (["No ROI qualified (nothing was shifted or relaxed).", ""] if r.refined else [])
    return lines + ["![ROIs](figures/roi_panels.png)", "",
                    "ROIs: " + "; ".join(f"{k}. {x['reason']} (rows {x['window_px'][0]}-{x['window_px'][1]}, cols "
                                         f"{x['window_px'][2]}-{x['window_px'][3]})" for k, x in enumerate(r.rois, 1)), ""]


def _caveats(r):
    lines = ["## Caveats", ""]
    if r.refined:
        lines += ["- The null control and the contrast numbers use the same nucleus-outline contrast that the gate uses; the "
                  "wide-template check in `cell_anchor/independent.json` is the less circular evidence.",
                  "- Accepted shifts below half a pixel change no pixels (accepted, not shifted); their transcripts still move by t.",
                  "- Gap rules: a gap pixel is never refilled by the cell that vacated it (else an isolated shifted cell grows instead of "
                  "moving), and gained gap pixels must be 4-connected to the cell's body (islands stay background)."]
    if r.qc.get("images"):
        lines += ["- The per-cell shifts were measured against the target. Further images are measured on the stage-2 masks, the "
                  "position their own registration gives."]
    return lines + ["- Polygons are traced from the masks (pixel edges); the masks are authoritative.", ""]
