"""The mapping file: which sample does each tissue piece belong to?

A CSV with a header and the columns ``piece`` and ``sample_id``, one row per piece; an empty sample_id leaves the piece out,
and several pieces may share an id. Optional columns: ``check`` and ``verified`` (a row marked "check" is refused until
``verified`` is filled in), ``x_px`` and ``y_px`` (a point inside the piece: detects a GeoJSON that was renumbered after the
mapping was made). Other columns are ignored.

``apply_mapping`` names the polygons by their sample id; ``tissue.propose`` makes a first version of the file.
"""
from __future__ import annotations

import csv
import io
import json
import logging
from collections import Counter
from pathlib import Path

from ..core.names import check_names
from .geojson import load_pieces, piece_key, piece_name, write_text

log = logging.getLogger("slidereg")

COLUMNS = ["piece", "sample_id", "check", "verified", "other_readings", "votes", "note", "x_px", "y_px"]


def _some(names):
    names = sorted(names)
    return ", ".join(names[:12]) + (f" and {len(names) - 12} more" if len(names) > 12 else "")


def read_rows(path):
    """Rows of the CSV as text (a comma, semicolon or tab separates the columns), nothing converted to numbers."""
    text = Path(path).read_text(encoding="utf-8-sig")
    head = text.partition("\n")[0]
    rows = list(csv.DictReader(io.StringIO(text), delimiter=max(",;\t", key=head.count)))
    rows = [{(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if not isinstance(v, list)} for r in rows]
    rows = [r for r in rows if any(r.values())]
    if not rows or not {"piece", "sample_id"} <= set(rows[0]):
        raise ValueError(f"{path}: a mapping file needs a header with the columns piece and sample_id, and one row per piece")
    return rows


def write_rows(path, rows, columns=COLUMNS):
    s = io.StringIO()
    w = csv.DictWriter(s, columns, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    write_text(Path(path), s.getvalue())


def open_checks(rows):
    """Pieces marked "check" that nobody has verified."""
    return [r["piece"] for r in rows if r.get("check", "").lower() == "check" and not r.get("verified")]


def read_mapping(mapping, geojson, allow_unverified=False):
    """{piece: sample id} of a mapping file, checked against the pieces of ``geojson``; "" = the piece is left out."""
    from shapely.geometry import Point

    rows, (_, pieces) = read_rows(mapping), load_pieces(geojson)
    keys = [piece_key(r["piece"]) for r in rows]
    if twice := sorted(k for k, n in Counter(keys).items() if n > 1):
        raise ValueError(f"{mapping}: more than one row for piece {', '.join(twice)}")
    if unknown := sorted(set(keys) - set(pieces)):
        raise ValueError(f"{mapping}: no such piece in {geojson}: {_some(unknown)}")
    if missing := sorted(set(pieces) - set(keys)):
        raise ValueError(f"{mapping}: no row for piece {_some(missing)} (leave sample_id empty to leave a piece out)")
    if any(r["piece"] != k and r["piece"].isdigit() for r, k in zip(rows, keys)):
        # a spreadsheet turned 001 into 1; it did the same to sample ids such as 008 or 13.10
        msg = (f"{mapping} was saved by a spreadsheet that removed leading zeros (piece {rows[0]['piece']}). Sample ids such "
               "as 008 or 13.10 may be damaged as well")
        if "check" in rows[0]:
            raise ValueError(msg + ". Edit the original in a text editor, or import every column as text")
        log.warning("%s: check them", msg)
    moved = [k for k, r in zip(keys, rows) if r.get("x_px") and r.get("y_px") and min(
        g.distance(Point(float(r["x_px"]), float(r["y_px"]))) for g in pieces[k]) > 2]
    if moved:
        raise ValueError(f"{mapping} was made on another version of {geojson}: the numbers of {_some(moved)} now belong "
                         "to other pieces")
    ids = {k: r["sample_id"] for k, r in zip(keys, rows)}
    check_names(sorted({v for v in ids.values() if v}), f"{mapping}: sample id")
    if not any(ids.values()):
        raise ValueError(f"{mapping}: no sample ids")
    if todo := open_checks(rows):
        msg = f"{mapping}: {len(todo)} rows marked 'check' are not verified: {', '.join(todo)}"
        if not allow_unverified:
            raise ValueError(msg + ". Correct sample_id where needed and fill in the column verified")
        log.warning(msg)
    return ids


def apply_mapping(geojson, mapping, out=None, allow_unverified=False):
    """The polygons of ``geojson`` named by sample id (the number is kept as ``piece``); pieces without an id are left out.
    Pieces of one sample stay separate polygons with the same name. Writes ``out`` when given, returns the collection."""
    ids = read_mapping(mapping, geojson, allow_unverified)
    fc, _ = load_pieces(geojson)
    features = []
    for f in fc["features"]:
        piece = piece_key(piece_name(f))
        if ids[piece]:
            p = f.get("properties") or {}
            features.append({**f, "properties": {**p, "name": ids[piece], "piece": piece,
                                                 "classification": {**(p.get("classification") or {}), "name": ids[piece]}}})
    n = Counter(v for v in ids.values() if v)
    log.info("mapping: %d pieces -> %d samples", sum(n.values()), len(n))
    if several := {v: [k for k in ids if ids[k] == v] for v in n if n[v] > 1}:
        log.info("samples with several pieces: %s", "; ".join(f"{v} = {'+'.join(k)}" for v, k in several.items()))
    if left := [k for k, v in ids.items() if not v]:
        log.warning("pieces without a sample id are left out: %s", ", ".join(left))
    fc = {**fc, "features": features}
    if out:
        write_text(Path(out), json.dumps(fc))
    return fc


def named_polygons(geojson, mapping, out, allow_unverified=False):
    """GeoJSON whose polygons are named by sample: ``geojson`` itself without a ``mapping``, else ``out``, written with it."""
    if not mapping:
        return geojson
    if not geojson:
        raise ValueError("mapping needs the GeoJSON with the tissue pieces")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    apply_mapping(geojson, mapping, out, allow_unverified)
    return Path(out)
