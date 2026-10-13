# Deactivated code

Everything here is outside the installed package, is not imported by `slidereg`, and is not run by `pytest` or CI. It was
moved out of `src/slidereg` and `tests/` when the repo was reduced to the one workflow that produces the final exports:

```
affine -> coarse B-spline -> fine B-spline -> cell refinement   (register-nuclei -> export-final)
```

plus reading the `.zarr.tar.gz` archives (`unpack`, `open_zarr_targz`) and `qc-images`.

| folder | content |
|---|---|
| `slidereg_legacy/<module>.py` | whole modules no longer used: `autotune`, `cellmask`, `masking`, `localrefine`, `tissue` (find/split tissue), `tiffout`, `export` (ITK export), `spatialdata_out` (`export-samples`), `stage2_figure`, `cellanchor_figure`, `coherence`, `_deprecated`; `cli_full.py` is the old 33-command CLI |
| `slidereg_legacy/<module>_legacy.py` | functions moved out of modules that stay active (`apply`, `cellanchor`, `codexmasks`, `codexreg`, `figure`, `geo`, `nucleimatch`, `nucleusreg`, `qc`): warping/transform helpers, the rigid polygon move with topology checks, the polygon-based CODEX aggregation, the cell-anchor field decision, rescue patches |
| `tests/` | the tests of the above |
| `docs/` | the old tutorial, concepts, parameters, presets, Python API, quick start, QC, the full CLI reference; `docs/superseded/` holds the pages of earlier deprecated features |

To revive something, copy the file back into `src/slidereg/` (and its test into `tests/`); the earlier history is also in git
(`git log -- src/slidereg/<module>.py`). The old code expects the old package (`from .x import ...`), so imports may need
adjusting.
