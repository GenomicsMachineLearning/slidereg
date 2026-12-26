"""Pictures of a slide with its tissue pieces: numbered outlines, and the review of a mapping file."""
from __future__ import annotations

import logging
from collections import Counter

import numpy as np

from ..core.parallel import resolve_workers
from .geojson import label_point, load_pieces, piece_key, piece_name
from .stack import NOMINAL_PX_UM, Stack

log = logging.getLogger("slidereg")

COLOUR = dict(check="#ff4fa3", look="#ffc21a", ok="#4aa8ff", verified="#3ddc97", out="#9a9a9a")
FIGURE_UM = 14.0            # pixel of the slide image in the figures


def slide_image(tiff, workers=None):
    """(display image 0-1, full-resolution px per image px) of the first channel."""
    st = Stack(tiff, resolve_workers(workers))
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
        x, y = np.array(label_point(polygons)) / f
        ax.text(x, y, label[k], color="white", fontsize=size, weight="bold", ha="center", va="center", path_effects=halo)
        if small:
            ax.annotate(small[k], (x, y), (0, -size * .65), textcoords="offset points", color="#dddddd", fontsize=size * .62,
                        ha="center", va="top", path_effects=halo)
    ax.set_xlim(0, img.shape[1])
    ax.set_ylim(img.shape[0], 0)
    ax.axis("off")


def slide_figure(img, f, pieces, colour):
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

    fc, pieces = load_pieces(geojson)
    review = {piece_key(piece_name(x)) for x in fc["features"] if (x.get("properties") or {}).get("review")}
    fig = slide_figure(*slide_image(tiff, workers), pieces, {k: COLOUR["check" if k in review else "ok"] for k in pieces})
    fig.savefig(png, dpi=100)
    plt.close(fig)
    log.info("wrote %s", png)


def open_drawing(path):
    """The drawing upright (phone photos store the rotation in EXIF)."""
    from PIL import Image, ImageOps

    return ImageOps.exif_transpose(Image.open(path)).convert("RGB")


def _state(row):
    """Colour group of a row: verified by a person, left out, else the level of the AI proposal."""
    if row.get("verified"):
        return "verified" if row["sample_id"] else "out"
    if row.get("check"):
        return row["check"].lower() if row["check"].lower() in ("check", "look") else "ok"
    return "verified" if row["sample_id"] else "out"


def review_figure(rows, pieces, img, f, drawing, png):
    """Drawing, slide with the sample ids, and the list of rows a person still has to check."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    R = {piece_key(r["piece"]): r for r in rows}
    state = {k: _state(r) for k, r in R.items()}
    todo = [k for k in sorted(R) if state[k] == "check"]
    H = 17.0
    ws = min(H * .93 * img.shape[1] / img.shape[0], 24.0)
    wd, wl = 6.6 if drawing else .3, 6.2
    W = wd + ws + wl
    fig = plt.figure(figsize=(W, H))
    if drawing:
        a = fig.add_axes([.1 / W, .3, (wd - .3) / W, .65])
        a.imshow(open_drawing(drawing), interpolation="lanczos")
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
