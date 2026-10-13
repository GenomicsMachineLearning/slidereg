# Cell refinement: per-cell translations

After registration (affine, B-spline, fine B-spline), some cells are still a little off their nucleus in the target
image, in directions that differ between neighbours, so no smooth field can fix them. The cell anchor proposes one
translation per cell; `export-final` decides whether to use them and applies them to the masks
([final-export.md](final-export.md)).

`export-final` runs it automatically (into `OUT/cell_anchor`; DAPI against the hematoxylin of an H&E or the DAPI of a
CODEX image) when no `--anchor` is given.

## Per cell

1. The nucleus is matched within +-6 um under the registration (template matching); s = the matcher shift.
2. s is expressed as a translation in target um at the nucleus: t = T2(c - s) - T2(c).
3. The nucleus-outline contrast (inside vs a 1.5-4 um ring, on the target's nuclear channel) is measured at the
   registered position and at the proposal.
4. **Gate** (frozen, `cellanchor.CELL_ANCHOR`), first failure wins: no nucleus, no match, NCC < 0.6, competing peak
   within 0.03 of the best, |t| > 4 um, |t| < 0.4 um, NCC gain < 0.05, no contrast, contrast gain < 0.10, more than 3 um
   from the median proposal of the neighbours (15 um radius).

## Slide decision (`independent.json`)

* **Null control**: every candidate's shift is rotated by a random angle (same length) and put through the same contrast
  gate. `export-final` applies shifts only if real proposals pass at least twice as often (`--null-ratio-min 2`).
* **Wide template**: the NCC with a 7 um margin (more context than the 3 um used for the match) at the accepted shift vs
  as registered, real and rotated.

On seven slides (six H&E, one CODEX) the ratio was 2.05-2.68. The wide template confirmed 80% (H&E) and 90% (CODEX) of
the accepted shifts, while for the rotated shifts its NCC gain was negative on average.

## Outputs

`proposals.parquet` (matcher), `contrast.parquet`, `cell_anchor.parquet` (one row per cell: proposal, gate status and
reason, contrasts, tile class), `cell_anchor.json`, `independent.json`.
