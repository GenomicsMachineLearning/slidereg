"""Is every part of the tissue in the right place? The check behind the verdict of ``slidereg register``.

Windows of 60 um, wherever there are nuclei, are compared in two registered images. A window is *in place* when both images show
the same nuclei in it, at most ``IN_PLACE_UM`` apart. One piece of tissue that lies wrong hardly changes the numbers of a whole
slide, so every window is also judged together with its nearest neighbours: an area in which most windows are not in place is
reported with its position, and the slide is not called good.
"""
from __future__ import annotations

import numpy as np

from ..core.image import robust_normalise
from ..io.images import nearest_level
from ..io.source import QC_PX_UM
from .windows import fine_patch_qc, fine_summary

# On seven finished slides (six H&E, one CODEX) 95.9 to 98.6% of the windows are in place, and at most 2 windows of a slide lie in
# an area where most are not.
SAME_NUCLEI = 0.3           # both windows show the same nuclei: correlation (NCC) after the measured shift
IN_PLACE_UM = 2.0
WINDOW_UM = 60.0
NUCLEI = 3                  # a window is chosen where there are so many nuclei
PER_MM2, AT_LEAST = 8, 800  # number of windows
NEIGHBOURS = 8              # a window and its nearest ones: an area of about 1 mm2
AREA_WINDOWS = 6            # so many windows in such areas are worth a look


def window_centres(nuclei_um, seed=0):
    """Random nuclei, the middle of the windows: evenly spread over the area that has nuclei, not more where they are dense.
    ``nuclei_um``: (x, y) of every nucleus in the fixed image."""
    _, field, n = np.unique(np.floor(nuclei_um / WINDOW_UM).astype(np.int64), axis=0, return_inverse=True, return_counts=True)
    n = n[field.ravel()]                                                        # nuclei in the same field of WINDOW_UM
    weight = np.where(n >= NUCLEI, 1 / n, 0)                                    # their sum: the number of fields
    number = max(AT_LEAST, int(PER_MM2 * weight.sum() * WINDOW_UM**2 / 1e6))
    if not weight.any():
        return nuclei_um[:0]
    pick = np.random.default_rng(seed).choice(len(n), min(number, np.count_nonzero(weight)), replace=False, p=weight / weight.sum())
    return nuclei_um[pick]


def compare_windows(res, pair, nuclei_um, workers=None):
    """One row per window (``window_centres``) that both images show: position, shift (um) and correlation
    (``windows.fine_patch_qc``), ``same_nuclei``, ``in_place`` and ``area_in_place``, the share of its neighbourhood that is in place."""
    f_img, m_img = pair.fixed.near(QC_PX_UM), pair.moving.full()
    return judge(fine_patch_qc(res, f_img, pair.fixed.channel, m_img, pair.moving.channel, window_centres(nuclei_um), WINDOW_UM,
                               workers=workers))


def judge(d):
    """The table of windows with ``same_nuclei``, ``in_place`` and ``area_in_place`` added."""
    from scipy.spatial import cKDTree

    d = d.copy()
    d["same_nuclei"] = d.ncc_aligned >= SAME_NUCLEI
    d["in_place"] = d.same_nuclei & (d.shift_um <= IN_PLACE_UM)
    if len(d):
        xy = d[["x_um", "y_um"]].values
        _, near = cKDTree(xy).query(xy, k=min(NEIGHBOURS, len(d)))
        d["area_in_place"] = d.in_place.values[near].reshape(len(d), -1).mean(axis=1)
    else:
        d["area_in_place"] = []
    return d


def shown(source, x, y):
    """Which of the points (um) lie in the image."""
    height, width = source.full().extent_um
    return (x >= 0) & (x < width) & (y >= 0) & (y < height)


def outside_share(res, moving, nuclei_um):
    """The share of the nuclei that the moving image does not show."""
    return float(1 - shown(moving, *res.to_moving_um(*nuclei_um.T)).mean())


def verdict(d):
    """What the windows say, in one dict. ``verdict``: 'failed', the images hardly show the same nuclei, or half of the windows
    are off by half a nucleus; 'good', at least 90% of the windows are in place, with shifts far below the size of a nucleus, and
    no area is out of place; 'check', anything between: look at the pictures, first at ``look_at_um`` (x, y in the fixed image)."""
    seen, lost = d[d.same_nuclei], d[d.area_in_place < 0.5]
    s = {k: v for k, v in fine_summary(seen).items() if k != "n"} if len(seen) else dict(median_um=np.nan, p90_um=np.nan)
    if len(seen) < 0.2 * max(len(d), 1) or s["median_um"] > 3:
        word = "failed"
    elif d.in_place.mean() >= 0.9 and s["median_um"] < 0.5 and s["p90_um"] < 1.5 and len(lost) < AREA_WINDOWS:
        word = "good"
    else:
        word = "check"
    out = dict(verdict=word, windows=len(d), windows_with_shared_signal=len(seen), windows_in_place=int(d.in_place.sum()),
               windows_in_lost_areas=len(lost), **s)
    if len(lost) >= AREA_WINDOWS:
        worst = lost.sort_values(["area_in_place", "ncc_aligned"]).iloc[0]
        out["look_at_um"] = [round(float(worst.x_um)), round(float(worst.y_um))]
    return out


def describe(info):
    """The verdict in one line for the log."""
    if not info["windows"]:
        return "failed (no window could be compared)"
    text = f"{info['windows_in_place']} of {info['windows']} windows in place"
    if info["windows_with_shared_signal"]:
        text += f", median shift {info['median_um']:.2f} um, 90% below {info['p90_um']:.2f} um"
    if "look_at_um" in info:
        text += "; most windows do not fit around x {} y {} um".format(*info["look_at_um"])
    if info.get("tissue_outside", 0) > 0.05:
        text += f"; {info['tissue_outside']:.0%} of the tissue lies outside this image"
    return f"{info['verdict']} ({text})"


def draw_window_map(fixed, tables, png):
    """Where the windows of each image are in place, on the fixed image. ``tables``: {title: result of ``compare_windows``}."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    height, width = fixed.full().extent_um
    img = nearest_level(fixed.levels(), max(height, width) / 1200)
    step = max(int(max(img.shape) // 1200), 1)
    grey = robust_normalise(img.read(fixed.channel, black=0))[::step, ::step]
    w = 4.2
    fig, axes = plt.subplots(1, len(tables), figsize=(w * len(tables), w * min(height / width, 2) + .9), squeeze=False, constrained_layout=True)
    for ax, (title, d) in zip(axes[0], tables.items()):
        ax.imshow(1 - .6 * grey, cmap="gray", vmin=0, vmax=1, extent=(0, width / 1000, height / 1000, 0))
        off = d.same_nuclei & ~d.in_place
        for sel, colour, label in ((d.in_place, "#0072B2", "in place"), (off, "#E69F00", f"same nuclei, more than {IN_PLACE_UM:.0f} µm off"),
                                   (~d.same_nuclei, "#D55E00", "not the same nuclei")):
            ax.plot(d.x_um[sel] / 1000, d.y_um[sel] / 1000, "o", ms=2.6, mew=0, color=colour, label=f"{label} ({int(sel.sum())})")
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("x (mm)", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(.5, -.12), frameon=False, markerscale=2)
    axes[0, 0].set_ylabel("y (mm)", fontsize=8)
    fig.savefig(png, dpi=130)
    plt.close(fig)
