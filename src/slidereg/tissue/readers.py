"""Independent AI readings of a hand drawing: which sample id belongs to which numbered tissue piece?

The readers run with the Claude Code CLI, or anywhere else: ``input/PROMPT.md`` and the images next to it are all they need, and
an answer saved as JSON in ``readings/`` is used like any other.
"""
from __future__ import annotations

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

import numpy as np

from .figures import open_drawing, slide_figure
from .geojson import label_point, piece_key, write_text

log = logging.getLogger("slidereg")

CONFIDENCE = ("high", "medium", "low")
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


def _tiles(n, parts, overlap):
    """(start, stop) of ``parts`` overlapping stretches of n px."""
    size = n / (parts - (parts - 1) * overlap)
    return [(round(i * size * (1 - overlap)), round(i * size * (1 - overlap) + size)) for i in range(parts)]


def prepare(folder, pieces, img, f, drawing):
    """What a reader sees: the numbered slide and the drawing, whole and in enlarged overlapping tiles, and PROMPT.md. No
    file name, review flag or sample id of the run is in it."""
    import matplotlib.pyplot as plt
    from PIL import Image

    folder.mkdir(parents=True, exist_ok=True)
    palette = ["#4cc9f0", "#80ed99", "#c77dff", "#ffd166", "#f78fb3", "#48bfe3", "#b8de6f"]
    fig = slide_figure(img, f, pieces, {k: palette[i % 7] for i, k in enumerate(pieces)})
    fig.canvas.draw()
    s = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
    plt.close(fig)
    fit = lambda im, n: im.resize([max(1, round(v * n / max(im.size))) for v in im.size], Image.LANCZOS)
    fit(s, 1600).save(folder / "slide_full.png")
    tall = s.height >= s.width
    n = max(2, round(1.6 * max(s.size) / min(s.size)))
    for i, (a, b) in enumerate(_tiles(max(s.size), n, .3), 1):
        s.crop((0, a, s.width, b) if tall else (a, 0, b, s.height)).save(folder / f"slide_part{i}.png")
    d = open_drawing(drawing)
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
    text = resources.files("slidereg.tissue").joinpath("prompts/map_tissues.md").read_text(encoding="utf-8")
    for a, b in (("<<FILES>>", files), ("<<N>>", str(len(names))), ("<<FIRST>>", names[0]), ("<<LAST>>", names[-1])):
        text = text.replace(a, b)
    (folder / "PROMPT.md").write_text(text, encoding="utf-8")


def check_reading(d, names, source):
    """{piece: answer} of one reader; a piece it did not answer becomes an entry without an id and low confidence."""
    try:
        out = {}
        for p in d["pieces"]:
            k = piece_key(p["piece"])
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
    check_reading(d["structured_output"], names, target.stem)
    write_text(target, json.dumps(d["structured_output"], indent=1))
    log.info("%s: %.0f s, %s", target.stem, time.time() - t0, ", ".join(d.get("modelUsage") or ["model unknown"]))


def run_readers(out, names, n, model, program="claude"):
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


def combine(readings, pieces, known=None):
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
        x, y = label_point(pieces[k])
        M[k] = dict(piece=k, sample_id=best, check=level, verified="", votes=f"{votes[best]}/{len(P)}", x_px=x, y_px=y,
                    other_readings=" ".join(a.replace(" ", "_") for a, _ in other.most_common() if a != best), notes=notes)
    n = Counter(m["sample_id"] for m in M.values() if m["sample_id"])
    for m in M.values():
        if n[m["sample_id"]] > 1:
            m["check"] = "check"
            m["notes"].insert(0, "id used by " + "+".join(k for k in M if M[k]["sample_id"] == m["sample_id"]))
        m["note"] = " | ".join(m.pop("notes"))
    return list(M.values())
