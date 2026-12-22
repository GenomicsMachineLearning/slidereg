"""Sample ids for the tissue pieces of a slide: a mapping file (piece number -> sample id), proposed from a hand drawing
by AI readers and corrected by a person, and its use in the registration.

``map_tissues`` writes a folder: ``input/`` (numbered slide image, tiles of the drawing, PROMPT.md), ``readings/`` (one
JSON per independent AI reader), ``mapping.csv`` (the file a person corrects) and ``mapping_review.png``. Without a
drawing the CSV is an empty template. ``apply_mapping`` names the polygons by their sample id.

The mapping file is a CSV with a header and the columns ``piece`` and ``sample_id``, one row per piece; an empty sample_id
leaves the piece out, and several pieces may share an id. Optional columns: ``check`` and ``verified`` (a row marked
"check" is refused until ``verified`` is filled in), ``x_px`` and ``y_px`` (a point inside the piece: detects a GeoJSON that
was renumbered after the mapping was made). Other columns are ignored.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import logging
import os
import re
import shutil
import subprocess
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from importlib import resources
from pathlib import Path

import numpy as np

from .parallel import resolve_workers
from .tissues import NOMINAL_PX_UM, _key, _piece_name, _Stack, _write

log = logging.getLogger("slidereg")

COLUMNS = ["piece", "sample_id", "check", "verified", "other_readings", "votes", "note", "x_px", "y_px"]
COLOUR = dict(check="#ff4fa3", look="#ffc21a", ok="#4aa8ff", verified="#3ddc97", out="#9a9a9a")
CONFIDENCE = ("high", "medium", "low")
FIGURE_UM = 14.0            # pixel of the slide image in the figures
SCHEMA = dict(
    type="object", required=["pieces", "boxes_without_piece", "comments"],
    properties=dict(
        pieces=dict(type="array", items=dict(
            type="object",
            required=["piece", "sample_id", "match_confidence", "reading_confidence", "alternatives", "note"],
            properties=dict(piece=dict(type="string"), sample_id=dict(type=["string", "null"]),
                            match_confidence=dict(enum=list(CONFIDENCE)), reading_confidence=dict(enum=list(CONFIDENCE)),
                            alternatives=dict(type="array", items=dict(type="string")), note=dict(type="string")))),
        boxes_without_piece=dict(type="array", items=dict(type="string")), comments=dict(type="string")))


def _load(geojson):
    """The FeatureCollection and {piece number: [polygons]}."""
    from shapely.geometry import shape

    fc = json.loads(Path(geojson).read_text())
    pieces = {}
    for f in fc["features"]:
        name = _piece_name(f)
        if name is None:
            raise ValueError(f"{geojson}: a feature has no name")
        pieces.setdefault(_key(name), []).append(shape(f["geometry"]))
    return fc, pieces


def _some(names):
    names = sorted(names)
    return ", ".join(names[:12]) + (f" and {len(names) - 12} more" if len(names) > 12 else "")


def _point(polygons):
    p = max(polygons, key=lambda g: g.area).representative_point()
    return round(p.x), round(p.y)


# ------------------------------------------------------------------------------------------------ mapping file
def _read_rows(path):
    """Rows of the CSV as text (a comma, semicolon or tab separates the columns), nothing converted to numbers."""
    text = Path(path).read_text(encoding="utf-8-sig")
    head = text.partition("\n")[0]
    rows = list(csv.DictReader(io.StringIO(text), delimiter=max(",;\t", key=head.count)))
    rows = [{(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if not isinstance(v, list)} for r in rows]
    rows = [r for r in rows if any(r.values())]
    if not rows or not {"piece", "sample_id"} <= set(rows[0]):
        raise ValueError(f"{path}: a mapping file needs a header with the columns piece and sample_id, and one row per piece")
    return rows


def _write_rows(path, rows, columns=COLUMNS):
    s = io.StringIO()
    w = csv.DictWriter(s, columns, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    _write(Path(path), s.getvalue())


def _open_checks(rows):
    return [r["piece"] for r in rows if r.get("check", "").lower() == "check" and not r.get("verified")]


def read_mapping(mapping, geojson, allow_unverified=False):
    """{piece: sample id} of a mapping file, checked against the pieces of ``geojson``; "" = the piece is left out."""
    from shapely.geometry import Point

    rows, (_, pieces) = _read_rows(mapping), _load(geojson)
    keys = [_key(r["piece"]) for r in rows]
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
    if bad := sorted({v for v in ids.values() if re.search(r'[/\\:*?"<>|\x00-\x1f]|^\.', v)}):
        raise ValueError(f"{mapping}: sample ids become file names, not possible: {', '.join(map(repr, bad))}")
    if not any(ids.values()):
        raise ValueError(f"{mapping}: no sample ids")
    if todo := _open_checks(rows):
        msg = f"{mapping}: {len(todo)} rows marked 'check' are not verified: {', '.join(todo)}"
        if not allow_unverified:
            raise ValueError(msg + ". Correct sample_id where needed and fill in the column verified")
        log.warning(msg)
    return ids


def apply_mapping(geojson, mapping, out=None, allow_unverified=False):
    """The polygons of ``geojson`` named by sample id (the number is kept as ``piece``); pieces without an id are left out.
    Pieces of one sample stay separate polygons with the same name. Writes ``out`` when given, returns the collection."""
    ids = read_mapping(mapping, geojson, allow_unverified)
    fc, _ = _load(geojson)
    features = []
    for f in fc["features"]:
        piece = _key(_piece_name(f))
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
        _write(Path(out), json.dumps(fc))
    return fc


# ------------------------------------------------------------------------------------------------ figures
def _slide_image(tiff, workers=None):
    """(display image 0-1, full-resolution px per image px) of the first channel."""
    st = _Stack(tiff, resolve_workers(workers))
    try:
        level, k = st.level_for(st.px_um or NOMINAL_PX_UM, FIGURE_UM)
        a = np.log1p(st.read(st.channels[0], level, k))
        f = st.factors[level] * k
    finally:
        st.tf.close()
    lo, hi = np.percentile(a[a > 0], (2, 99.8)) if (a > 0).any() else (0, 1)
    return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1), f


def _draw_pieces(ax, img, f, pieces, colour, label, small=None, size=12, thick=()):
    """The slide with the outline and the label of every piece."""
    import matplotlib.patheffects as pe

    ax.imshow(img, cmap="gray", vmin=0, vmax=1.1)
    halo = [pe.withStroke(linewidth=3, foreground="black")]
    for k, polygons in pieces.items():
        for g in polygons:
            for part in getattr(g, "geoms", [g]):
                xy = np.asarray(part.exterior.coords) / f
                ax.fill(*xy.T, color=colour[k], alpha=.2, lw=0)
                ax.plot(*xy.T, color=colour[k], lw=2.6 if k in thick else 1.4)
        x, y = np.array(_point(polygons)) / f
        ax.text(x, y, label[k], color="white", fontsize=size, weight="bold", ha="center", va="center", path_effects=halo)
        if small:
            ax.annotate(small[k], (x, y), (0, -size * .65), textcoords="offset points", color="#dddddd", fontsize=size * .62,
                        ha="center", va="top", path_effects=halo)
    ax.set_xlim(0, img.shape[1])
    ax.set_ylim(img.shape[0], 0)
    ax.axis("off")


def _slide_figure(img, f, pieces, colour):
    """Only the slide and the piece numbers, without margins: short side 1200 px, long side at most 4000 px."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    h, w = img.shape
    s = min(12 / min(h, w), 40 / max(h, w))
    fig = plt.figure(figsize=(w * s, h * s))
    _draw_pieces(fig.add_axes([0, 0, 1, 1]), img, f, pieces, colour, {k: k for k in pieces}, size=15)
    return fig


def tissue_figure(geojson, tiff, png, workers=None):
    """The slide with the numbered outlines, pieces with ``review: true`` in pink: to decide what to split or merge."""
    import matplotlib.pyplot as plt

    fc, pieces = _load(geojson)
    review = {_key(_piece_name(x)) for x in fc["features"] if (x.get("properties") or {}).get("review")}
    fig = _slide_figure(*_slide_image(tiff, workers), pieces, {k: COLOUR["check" if k in review else "ok"] for k in pieces})
    fig.savefig(png, dpi=100)
    plt.close(fig)
    log.info("wrote %s", png)


def _state(row):
    """Colour group of a row: verified by a person, left out, else the level of the AI proposal."""
    if row.get("verified"):
        return "verified" if row["sample_id"] else "out"
    if row.get("check"):
        return row["check"].lower() if row["check"].lower() in ("check", "look") else "ok"
    return "verified" if row["sample_id"] else "out"


def _review_figure(rows, pieces, img, f, drawing, png):
    """Drawing, slide with the sample ids, and the list of rows a person still has to check."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    R = {_key(r["piece"]): r for r in rows}
    state = {k: _state(r) for k, r in R.items()}
    todo = [k for k in sorted(R) if state[k] == "check"]
    H = 17.0
    ws = min(H * .93 * img.shape[1] / img.shape[0], 24.0)
    wd, wl = 6.6 if drawing else .3, 6.2
    W = wd + ws + wl
    fig = plt.figure(figsize=(W, H))
    if drawing:
        a = fig.add_axes([.1 / W, .3, (wd - .3) / W, .65])
        a.imshow(_open_image(drawing), interpolation="lanczos")
        a.set_anchor("N")
        a.axis("off")
        a.set_title("Hand drawing", fontsize=15, weight="bold")
    ax = fig.add_axes([wd / W, .02, ws / W, .93])
    ax.set_anchor("N")
    _draw_pieces(ax, img, f, {k: pieces[k] for k in R}, {k: COLOUR[s] for k, s in state.items()},
                 {k: (r["sample_id"] or "-") + ("?" if k in todo else "") for k, r in R.items()}, {k: k for k in R}, thick=todo)
    ax.set_title("Sample id (small: piece number)", fontsize=15, weight="bold")
    x = (wd + ws + .25) / W
    n = Counter(state.values())
    text = dict(check="check: readers disagree, unclear digit,\nbox in doubt, or id used twice", look="quick look: readers agree, writing\npartly unclear",
                ok="readers sure", verified="verified by a person", out="no sample id: left out")
    fig.legend(handles=[Patch(color=COLOUR[s], label=f"{n[s]}  {text[s]}") for s in text if n[s]], loc="lower left",
               bbox_to_anchor=(x, .01), fontsize=12, frameon=False, labelspacing=.8)
    fig.text(x, .945, f"Check these {len(todo)}" if todo else "Nothing left to check", fontsize=15, weight="bold", color="#c2185b")
    col = [x, x + .75 / W, x + 1.75 / W, x + 2.4 / W]
    if todo:
        step = min(.022, .74 / len(todo))
        size = min(12, step * H * 72 * .75)
        for c, s in zip(col, ("piece", "sample id", "votes", "could also be")):
            fig.text(c, .925, s, fontsize=11, weight="bold")
        for i, k in enumerate(todo):
            r, y = R[k], .905 - i * step
            twice = sum(q["sample_id"] == r["sample_id"] for q in rows) > 1 and r["sample_id"]
            other = ", ".join(r.get("other_readings", "").split()[:3]) + (" (id used twice)" if twice else "")
            for c, s, b in zip(col, (k, (r["sample_id"] or "-") + "?", r.get("votes", ""), other), (0, 1, 0, 0)):
                fig.text(c, y, s.strip(), fontsize=size, weight="bold" if b else "normal")
    fig.savefig(png, dpi=110)
    plt.close(fig)
    log.info("wrote %s", png)


# ------------------------------------------------------------------------------------------------ AI readers
def _open_image(path):
    """The drawing upright (phone photos store the rotation in EXIF)."""
    from PIL import Image, ImageOps

    return ImageOps.exif_transpose(Image.open(path)).convert("RGB")


def _tiles(n, parts, overlap):
    """(start, stop) of ``parts`` overlapping stretches of n px."""
    size = n / (parts - (parts - 1) * overlap)
    return [(round(i * size * (1 - overlap)), round(i * size * (1 - overlap) + size)) for i in range(parts)]


def _prepare(folder, pieces, img, f, drawing):
    """What a reader sees: the numbered slide and the drawing, whole and in enlarged overlapping tiles, and PROMPT.md. No
    file name, review flag or sample id of the run is in it."""
    import matplotlib.pyplot as plt
    from PIL import Image

    folder.mkdir(parents=True, exist_ok=True)
    palette = ["#4cc9f0", "#80ed99", "#c77dff", "#ffd166", "#f78fb3", "#48bfe3", "#b8de6f"]
    fig = _slide_figure(img, f, pieces, {k: palette[i % 7] for i, k in enumerate(pieces)})
    fig.canvas.draw()
    s = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
    plt.close(fig)
    fit = lambda im, n: im.resize([max(1, round(v * n / max(im.size))) for v in im.size], Image.LANCZOS)
    fit(s, 1600).save(folder / "slide_full.png")
    tall = s.height >= s.width
    n = max(2, round(1.6 * max(s.size) / min(s.size)))
    for i, (a, b) in enumerate(_tiles(max(s.size), n, .3), 1):
        s.crop((0, a, s.width, b) if tall else (a, 0, b, s.height)).save(folder / f"slide_part{i}.png")
    d = _open_image(drawing)
    fit(d, 1600).save(folder / "drawing_full.png")
    for r, (y0, y1) in enumerate(_tiles(d.height, 4, .25), 1):
        for c, (x0, x1) in enumerate(_tiles(d.width, 3, .25), 1):
            t = fit(d.crop((x0, y0, x1, y1)), 1400)
            t.save(folder / f"drawing_row{r}_col{c}.png")
            t.rotate(90, expand=True).save(folder / f"drawing_row{r}_col{c}_turned.png")
    files = (f"- slide_full.png, slide_part1..{n}.png ({'top to bottom' if tall else 'left to right'}, overlapping): the "
             "tissue slide with the numbered outlines.\n"
             "- drawing_full.png, and enlarged overlapping tiles drawing_row{1-4}_col{1-3}.png (row 1 = top, col 1 = left),\n"
             "  each also as *_turned.png (rotated 90 degrees counter-clockwise, for vertical writing): a hand drawing of the\n"
             "  same slide made when the slide was prepared. Each box is a tissue piece with its sample id.")
    names = sorted(pieces)
    text = resources.files("slidereg").joinpath("prompts/map_tissues.md").read_text(encoding="utf-8")
    for a, b in (("<<FILES>>", files), ("<<N>>", str(len(names))), ("<<FIRST>>", names[0]), ("<<LAST>>", names[-1])):
        text = text.replace(a, b)
    (folder / "PROMPT.md").write_text(text, encoding="utf-8")


def _check_reading(d, names, source):
    """{piece: answer} of one reader; a piece it did not answer becomes an entry without an id and low confidence."""
    try:
        out = {}
        for p in d["pieces"]:
            k = _key(p["piece"])
            if k in out or k not in names:
                raise ValueError(f"piece {k} is unknown or answered twice")
            if not {p["match_confidence"], p["reading_confidence"]} <= set(CONFIDENCE):
                raise ValueError(f"piece {k}: confidence must be high, medium or low")
            clean = lambda v: "" if v is None else str(v).strip()
            out[k] = dict(sample_id=clean(p["sample_id"]), match=p["match_confidence"], reading=p["reading_confidence"],
                          alternatives=[clean(a) for a in p.get("alternatives") or [] if clean(a)], note=clean(p.get("note")))
    except (KeyError, TypeError) as e:
        raise ValueError(f"{source}: not in the format of PROMPT.md ({e!r})") from None
    except ValueError as e:
        raise ValueError(f"{source}: {e}") from None
    for k in names:
        out.setdefault(k, dict(sample_id="", match="low", reading="low", alternatives=[], note="not answered"))
    return out


def _run_reader(folder, target, names, model, program):
    """One independent reading with the Claude Code CLI: a new session that can only read files in ``folder`` and gets no
    user settings, memory or earlier messages."""
    cmd = [program, "-p", "--restricted", "--safe-mode", "--strict-mcp-config", "--tools", "Read", "--allowedTools", "Read",
           "--permission-prompts", "none", "--no-session-persistence", "--output-format", "json",
           "--json-schema", json.dumps(SCHEMA)] + (["--model", model] if model else [])
    # a session started from inside another one would inherit parts of it
    env = {k: v for k, v in os.environ.items() if k != "CLAUDECODE" and not re.match(
        r"CLAUDE_CODE_(CHILD|SESSION|ENTRYPOINT|MESSAGING|STARTER)", k)}
    t0 = time.time()
    r = subprocess.run(cmd, input=(folder / "PROMPT.md").read_text(encoding="utf-8"), cwd=folder, env=env, text=True,
                       capture_output=True, timeout=1800)
    try:
        d = json.loads(r.stdout)
        d = d if isinstance(d, dict) else d[-1]
    except (ValueError, IndexError):
        d = {}
    if r.returncode or d.get("is_error") or not d.get("structured_output"):
        raise RuntimeError(f"{target.stem}: {str(d.get('result') or r.stderr or r.stdout or 'no answer')[-400:].strip()}")
    _check_reading(d["structured_output"], names, target.stem)
    _write(target, json.dumps(d["structured_output"], indent=1))
    log.info("%s: %.0f s, %s", target.stem, time.time() - t0, ", ".join(d.get("modelUsage") or ["model unknown"]))


def _run_readers(out, names, n, model, program="claude"):
    """The readings that are still missing, all at the same time."""
    exe = shutil.which(program)
    if exe is None:
        raise RuntimeError(f"'{program}' (Claude Code) is not installed. Give {out}/input to another AI and save its answers as "
                           f"{out}/readings/<name>.json, then run the same command with --no-run")
    todo = [t for t in (out / "readings" / f"reader{i}.json" for i in range(1, n + 1)) if not t.exists()]
    log.info("%d AI readers are looking at the drawing (a few minutes)", len(todo))
    failed = []
    with ThreadPoolExecutor(max(len(todo), 1)) as ex:
        for fu in [ex.submit(_run_reader, (out / "input").resolve(), t.resolve(), names, model, exe) for t in todo]:
            try:
                fu.result()
            except (RuntimeError, ValueError, subprocess.TimeoutExpired) as e:
                failed.append(str(e))
    if failed:
        raise RuntimeError("AI readers failed; run the command again to repeat only these: " + " | ".join(failed))


def _combine(readings, pieces, known=None):
    """One row per piece from the independent readings: the most frequent id and how much a person has to look at it.

    check: readers disagree or give no id, a reading confidence is low, a match is not sure, the id is used by several
    pieces, or it is not in the list of known ids. look: a reading confidence is medium. ok: the rest."""
    M, first = {}, {k: Counter(r[k]["sample_id"] for r in readings).most_common(1)[0][0] for k in pieces}
    for k in sorted(pieces):
        P, best = [r[k] for r in readings], first[k]
        votes = Counter(p["sample_id"] for p in P)
        other = Counter(a for p in P for a in [p["sample_id"], *p["alternatives"]] if a)
        notes = list(dict.fromkeys(p["note"] for p in P if p["note"]))
        level = "check" if len(votes) > 1 or not best or any(p["reading"] == "low" or p["match"] != "high" for p in P) else \
            "look" if any(p["reading"] == "medium" for p in P) else "ok"
        if known and best and best not in known:
            level, fits = "check", [a for a in other if a in known and a not in first.values()]
            notes.insert(0, f"{best} is not in the list of sample ids" + (
                f"; {fits[0]} is, is another reading and is not used yet" if len(fits) == 1 else ""))
            best = fits[0] if len(fits) == 1 else best
        x, y = _point(pieces[k])
        M[k] = dict(piece=k, sample_id=best, check=level, verified="", votes=f"{votes[best]}/{len(P)}", x_px=x, y_px=y,
                    other_readings=" ".join(a.replace(" ", "_") for a, _ in other.most_common() if a != best), notes=notes)
    n = Counter(m["sample_id"] for m in M.values() if m["sample_id"])
    for m in M.values():
        if n[m["sample_id"]] > 1:
            m["check"] = "check"
            m["notes"].insert(0, "id used by " + "+".join(k for k in M if M[k]["sample_id"] == m["sample_id"]))
        m["note"] = " | ".join(m.pop("notes"))
    return list(M.values())


# ------------------------------------------------------------------------------------------------ driver
def map_tissues(geojson, tiff, out, drawing=None, sample_ids=None, readers=3, run=True, model=None, workers=None):
    """Make, or redraw, the mapping file of a slide in the folder ``out`` (see the module docstring).

    ``drawing``: photo or scan of the hand drawing (png, jpg, tiff). ``readers`` independent AI readers propose the ids
    with the Claude Code CLI (``claude``); the images are sent to that service. ``run=False``: only the input images and the
    prompt are written, and readings saved by hand in ``out/readings/*.json`` are used. ``sample_ids``: text file with the
    ids expected on the slide, one per line; the readers do not see it.

    An existing ``mapping.csv`` is never overwritten: running again redraws the figure from it. Returns a summary."""
    out = Path(out)
    _, pieces = _load(geojson)
    names = sorted(pieces)
    digest = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest() if p else None
    job, target = dict(geojson=digest(geojson), drawing=digest(drawing)), out / "mapping.csv"
    (out / "readings").mkdir(parents=True, exist_ok=True)
    stamp = out / "job.json"
    if stamp.exists() and json.loads(stamp.read_text()) != job:
        raise ValueError(f"{out} was made with another GeoJSON or drawing; use a new folder")
    img, f = _slide_image(tiff, workers)
    if not stamp.exists():
        if drawing:
            _prepare(out / "input", pieces, img, f, drawing)
        _write(stamp, json.dumps(job))
    summary = dict(mapping=str(target), figure=str(out / "mapping_review.png"), pieces=len(names))
    if target.exists():
        log.info("%s exists and is kept; redrawing the figure from it", target)
    elif drawing:
        if run:
            _run_readers(out, names, readers, model)
        files = sorted((out / "readings").glob("*.json"))
        if not files:
            log.info("follow %s with any AI that can view images and save each answer as %s/<name>.json, then run this again",
                     out / "input" / "PROMPT.md", out / "readings")
            return dict(prompt=str(out / "input" / "PROMPT.md"), readings=str(out / "readings"), pieces=len(names))
        known = {s.strip() for s in Path(sample_ids).read_text(encoding="utf-8-sig").splitlines() if s.strip()} \
            if sample_ids else None
        raw = {p: json.loads(p.read_text()) for p in files}
        rows = _combine([_check_reading(d, names, p) for p, d in raw.items()], pieces, known)
        _write_rows(target, rows)
        summary["boxes_without_piece"] = sorted({str(b) for d in raw.values() for b in d.get("boxes_without_piece") or []})
        if known:
            summary["ids_not_found"] = sorted(known - {r["sample_id"] for r in rows})
    else:
        _write_rows(target, [dict(zip(("piece", "x_px", "y_px"), (k, *_point(pieces[k])))) for k in names],
                    ["piece", "sample_id", "x_px", "y_px"])
    rows = _read_rows(target)
    if set(_key(r["piece"]) for r in rows) - set(names):
        raise ValueError(f"{target}: has pieces that are not in {geojson}")
    _review_figure(rows, pieces, img, f, drawing, out / "mapping_review.png")
    return dict(summary, to_check=_open_checks(rows), without_id=[r["piece"] for r in rows if not r["sample_id"]])
