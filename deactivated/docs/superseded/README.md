# Deprecated features

These pages describe features and workflows that were tried, measured and then superseded. The code still runs, but
calling it prints a `DeprecationWarning` (Python) or a warning (CLI) naming the replacement.

| page | what it was | use instead |
|---|---|---|
| [per-sample.md](per-sample.md) | `register-samples`: affine + MI B-spline per sample, stitched | `register-nuclei --geojson` (per-sample affine, then nucleus-level B-spline + stage 2) |
| [he-xenium.md](he-xenium.md) | the first H&E workflow (`he_dapi` preset, window-based local correction) | [tutorial.md](../tutorial.md), H&E part |
| [finer-local-correction.md](finer-local-correction.md) | `refine-local`, multi-scale window correction | `register-nuclei` stage 2 |
| [masking.md](masking.md) | quality mask for registration | default registration (no gain measured) |
| [cell-mask.md](cell-mask.md) | registering on cell-structure images | default registration (no useful gain) |
| [nucleus-matching.md](nucleus-matching.md) | `match-nuclei`, per-cell shift tables | `export-final` (per-cell shifts with null control and relaxation) |
| [find-tissue.md](find-tissue.md) | `find-tissue` / `split-tissue`, automatic sample polygons | hand-drawn polygons, `export-final --samples-geojson` |
| [sample-archives.md](sample-archives.md) | `export-samples`, one archive per sample | `export-final` (whole slide + per sample) |
| [tutorial-batch.md](tutorial-batch.md) | batch workflow with the old commands | [tutorial.md](../tutorial.md) |
| [performance.md](performance.md) | timings and accuracy of the old workflow | the QC in each export's `REPORT.html` |

Other deprecated pieces without their own page: `autotune`, `cases`, `figure`, the `he_dapi` preset (the untested
`serial_section` preset was removed; `same_slide_DAPI` is the generic DAPI-vs-DAPI recipe), the CODEX cell-anchor *field* (`register_codex_two_stage(cell_anchor=True)`), the rigid
polygon move of `run_cell_anchor(tiles_only=False)`, the legacy polygon path of the CODEX aggregation.
