"""A first version of the mapping file: proposed from a hand drawing by AI readers, or an empty template.

``map_tissues`` writes a folder: ``input/`` (numbered slide image, tiles of the drawing, PROMPT.md), ``readings/`` (one JSON
per independent AI reader), ``mapping.csv`` (the file a person corrects) and ``mapping_review.png``. Without a drawing the CSV
is an empty template.
"""
from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path

from .figures import review_figure, slide_image
from .geojson import label_point, load_pieces, piece_key, write_text
from .mapping import open_checks, read_rows, write_rows
from .readers import check_reading, combine, prepare, run_readers

log = logging.getLogger("slidereg")


def map_tissues(geojson, tiff, out, drawing=None, sample_ids=None, readers=3, run=True, model=None, workers=None):
    """Make, or redraw, the mapping file of a slide in the folder ``out``.

    ``drawing``: photo or scan of the hand drawing (png, jpg, tiff). ``readers`` independent AI readers propose the ids
    with the Claude Code CLI (``claude``); the images are sent to that service. ``run=False``: only the input images and the
    prompt are written, and readings saved by hand in ``out/readings/*.json`` are used. ``sample_ids``: text file with the
    ids expected on the slide, one per line; the readers do not see it.

    An existing ``mapping.csv`` is never overwritten: running again redraws the figure from it. Returns a summary."""
    out = Path(out)
    _, pieces = load_pieces(geojson)
    names = sorted(pieces)
    digest = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest() if p else None
    job, target = dict(geojson=digest(geojson), drawing=digest(drawing)), out / "mapping.csv"
    (out / "readings").mkdir(parents=True, exist_ok=True)
    stamp = out / "job.json"
    if stamp.exists() and json.loads(stamp.read_text()) != job:
        raise ValueError(f"{out} was made with another GeoJSON or drawing; use a new folder")
    img, f = slide_image(tiff, workers)
    if not stamp.exists():
        if drawing:
            prepare(out / "input", pieces, img, f, drawing)
        write_text(stamp, json.dumps(job))
    summary = dict(mapping=str(target), figure=str(out / "mapping_review.png"), pieces=len(names))
    if target.exists():
        log.info("%s exists and is kept; redrawing the figure from it", target)
    elif drawing:
        if run:
            run_readers(out, names, readers, model)
        files = sorted((out / "readings").glob("*.json"))
        if not files:
            log.info("follow %s with any AI that can view images and save each answer as %s/<name>.json, then run this again",
                     out / "input" / "PROMPT.md", out / "readings")
            return dict(prompt=str(out / "input" / "PROMPT.md"), readings=str(out / "readings"), pieces=len(names))
        known = {s.strip() for s in Path(sample_ids).read_text(encoding="utf-8-sig").splitlines() if s.strip()} \
            if sample_ids else None
        raw = {p: json.loads(p.read_text()) for p in files}
        rows = combine([check_reading(d, names, p) for p, d in raw.items()], pieces, known)
        write_rows(target, rows)
        summary["boxes_without_piece"] = sorted({str(b) for d in raw.values() for b in d.get("boxes_without_piece") or []})
        if known:
            summary["ids_not_found"] = sorted(known - {r["sample_id"] for r in rows})
    else:
        write_rows(target, [dict(zip(("piece", "x_px", "y_px"), (k, *label_point(pieces[k])))) for k in names],
                    ["piece", "sample_id", "x_px", "y_px"])
    rows = read_rows(target)
    if set(piece_key(r["piece"]) for r in rows) - set(names):
        raise ValueError(f"{target}: has pieces that are not in {geojson}")
    review_figure(rows, pieces, img, f, drawing, out / "mapping_review.png")
    return dict(summary, to_check=open_checks(rows), without_id=[r["piece"] for r in rows if not r["sample_id"]])
