"""Any number of images of one tissue, registered in one go (``register_images``, ``slidereg register``).

You name the images and say which one is fixed; every other image gets one transform from the fixed image, accurate to single
nuclei. Nuclei are the landmarks, so internally each image is registered to the image whose nuclei are known, the *hub*:

    the fixed image if it is a Xenium run, else the (first) Xenium run, else the fixed image itself (its nuclei are segmented)

Each pair hub -> image is one ``register_nuclei`` run. When the hub is not the fixed image, fixed -> image follows by
composition (``core.compose.transform_between``): with an H&E as the fixed image and a Xenium run and a CODEX image to move,
both are matched where matching works best (DAPI against hematoxylin, DAPI against DAPI), never CODEX against H&E.

Every image is then compared with the fixed one directly, in small windows (``qc/``), which also checks the composition.
"""
from __future__ import annotations

import logging
import os
import shutil
from dataclasses import asdict
from pathlib import Path

import numpy as np

from ..core.names import check_image_names, check_names
from ..core.parallel import resolve_workers
from ..core.polygons import XENIUM_PX_UM, polygons_id, read_polygons
from ..core.record import INPUTS, emptied, plain, read_json, write_json
from ..core.result import has_result
from ..io.source import QC_PX_UM, ImageSource, Pair
from ..io.xenium import check_files, load_xenium_polygons
from ..qc.verdict import compare_windows, describe, draw_window_map, outside_share, shown, verdict, window_centres
from .folder import Registration, brings_nuclei, difference, is_finished, is_xenium_run, read_folder
from .nuclei import HE_SETTINGS, recipe, register_nuclei
from .nucleus_masks import fill_nuclei_folder, holds_nuclei_of

log = logging.getLogger("slidereg")

SOURCE = ("path", "channel", "px_um", "kind")               # what describes an image; other settings of an image go to its recipe
CONFIG = ("images", "fixed", "out", "samples", "mapping", "allow_unverified", "nuclei", "in_px_um", "cache_dir")


def read_config(path):
    """Arguments for ``register_images`` from a YAML file; relative paths count from the file's folder."""
    import yaml

    try:
        c = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    except (yaml.YAMLError, UnicodeDecodeError) as e:
        raise ValueError(f"{path} is no YAML file: {e}") from None
    if not isinstance(c, dict) or (unknown := {str(k) for k in c} - set(CONFIG)):
        raise ValueError(f"{path}: unknown settings {sorted(unknown) if isinstance(c, dict) else c!r}; known are {', '.join(CONFIG)}")
    listed = c.get("images") or {}
    if not isinstance(listed, dict) or not all(isinstance(k, str) and isinstance(v, (str, dict)) for k, v in listed.items()):
        raise ValueError(f"{path}: under images, give every image a name (text) and its path, or its settings: "
                         "he: {path: he.tif, px_um: 0.25}")
    here = lambda p: p and str(Path(path).absolute().parent / p)
    images = {k: dict(v) if isinstance(v, dict) else dict(path=v) for k, v in listed.items()}
    for v in images.values():
        for key in ("path", "affine_dir"):
            if v.get(key):
                v[key] = here(v[key])
    out = dict(c, images=images, **{k: here(c[k]) for k in ("samples", "mapping", "nuclei", "cache_dir") if c.get(k)})
    if "out" in out:
        out["out_dir"] = here(out.pop("out"))
    return out


def register_images(images, fixed, out_dir, samples=None, mapping=None, nuclei=None, in_px_um=None, workers=None, cache_dir=None,
                    allow_unverified=False) -> Registration:
    """Register all ``images`` = {name: path, ``ImageSource`` or dict} of one tissue; ``fixed`` is the name of the one that stays.

    A dict holds ``path`` and, where needed, ``px_um`` (um per pixel, when the file has none), ``channel`` (default: the nuclear
    stain), ``kind``, and settings of the recipe for this image (``modality``, ``affine_dir``, ``cross_stain.DEFAULTS``).
    ``samples``: GeoJSON with sample polygons, in full-resolution pixels of the Xenium run (without one: of the image that the
    others are matched to), ``in_px_um`` um each; every sample then gets its own affine. ``mapping``: CSV with their sample ids
    (``tissue.mapping``). ``nuclei``: nucleus outlines of the fixed image when no Xenium run brings them (``nucleus_masks``;
    default: segmented here).

    Writes the folder described in ``registration.folder`` and returns it as a ``Registration``. Run again with the same
    ``out_dir``, it goes on after an interruption, adds a new image or takes another fixed image: finished images are kept and
    need not be given again. An image that was registered from another file or with other settings is never mixed in silently:
    that is an error. Delete ``pairs/<name>`` to register an image again (or, when it is not given again, to take it out)."""
    out = Path(out_dir).absolute()
    old = read_folder(out)
    if old is None:
        _check_free(out)
    sources, given = _sources(images, fixed, old)
    done = [k for k in sources if is_finished(out / "pairs" / k)]
    hub = _choose_hub(sources, fixed, old.hub if old and done else None)
    source, xenium = sources[hub], is_xenium_run(sources[hub])
    if nuclei and brings_nuclei(source):
        raise ValueError(f"nucleus outlines (--nuclei) are for images without a Xenium run; {source.path} brings its own")
    if nuclei and not Path(nuclei).is_file():
        check_files(nuclei, "nucleus_boundaries.parquet")

    known = old and old.samples                                                 # not given again: the polygons of the last run
    in_px_um = in_px_um or (old.in_px_um if known and not samples else None) or (XENIUM_PX_UM if xenium else source.full().px0_um)
    polygons = _polygons(samples or known, mapping, allow_unverified)
    inputs = {k: _inputs(source, v, polygons_id(polygons, in_px_um), given.get(k, {}), out / "pairs" / k) for k, v in sources.items() if k != hub}
    _check_done(out, {k: inputs[k] for k in done if k != hub}, source, nuclei)

    nw = resolve_workers(workers)
    log.info("fixed: %s; every image is matched to the nuclei of %s", fixed, hub)
    (out / "qc").mkdir(parents=True, exist_ok=True)
    if polygons:
        write_json(out / "samples.geojson", polygons)
    reg = Registration(out, fixed, hub, sources, in_px_um, _still_valid(old, fixed, hub, done) if old else {})
    reg.save()                                                                  # from here on the folder says what is finished
    for name in {*(old.images if old else ())} - {k for k in sources if k != fixed}:                    # the fixed image, or taken out
        (out / "qc" / f"windows_{name}.csv").unlink(missing_ok=True)
    if not brings_nuclei(source):
        fill_nuclei_folder(out / "nuclei", source, nuclei, nw)
    for name, image in sources.items():
        if name == hub or name in done:
            continue
        log.info("registering %s (%s) to %s (%s) with the %s recipe", name, image.channel, hub, source.channel,
                 inputs[name]["settings"]["modality"])
        folder = reg.pair(name)
        if difference(folder, inputs[name]):                                    # an interrupted run with other inputs
            emptied(folder)
        folder.mkdir(parents=True, exist_ok=True)
        write_json(folder / INPUTS, inputs[name])
        register_nuclei(source.path, image.path, folder, reg.samples, fixed_kind=source.kind, moving_kind=image.kind,
                        fixed_channel=source.channel, moving_channel=image.channel, fixed_pixel_size_um=source.px_um,
                        moving_pixel_size_um=image.px_um, cache_dir=cache_dir, workers=nw, nuclei=reg.nuclei, in_px_um=in_px_um,
                        **inputs[name]["settings"])

    outlines = load_xenium_polygons(reg.nuclei, "nucleus", per_nucleus=True)
    nuclei_um = _nuclei_on_fixed(reg, outlines)
    for name in sources:
        if name != fixed and name not in reg.qc:
            res = reg.transform(fixed, name)
            res.save(emptied(out / "transforms" / name))
            reg.qc[name] = _check(reg, name, res, nuclei_um, nw)
            reg.save()
    for f in (out / "transforms").iterdir():
        if f.name not in reg.qc and has_result(f):                              # of a former fixed image, or of one taken out
            shutil.rmtree(f)
    _picture(reg, outlines, nuclei_um, out / "qc" / "all_images.png")
    _window_map(reg, out / "qc" / "window_map.png")
    if bad := [f"{k} ({v['verdict']})" for k, v in reg.qc.items() if v["verdict"] != "good"]:
        log.warning("look at all_images.png and window_map.png in %s before you go on: %s", out / "qc", ", ".join(bad))
    return reg


# --------------------------------------------------------------------------------------- what is registered, checked before the start
def _check_free(out):
    """The output folder may hold other things (a log, the settings file), but nothing where results are written and replaced."""
    taken = [f"{k}/" for k in ("nuclei", "qc", "transforms") if (out / k).is_dir() and any((out / k).iterdir())]
    if (out / "experiment.xenium").exists():
        taken = ["a Xenium run"]
    if taken:
        raise ValueError(f"{out} is in use for something else, it holds {', '.join(taken)}: give the registration a folder of its own")


def _sources(images, fixed, old):
    """({name: ImageSource with its nuclear channel}, {name: recipe settings given now}) of the images given and of those the
    folder holds already. What is not said again about an image is taken from the folder. Every file is opened, so that a wrong
    path, a missing pixel size or an unknown channel shows before the first registration starts."""
    known = {k: {a: b for a, b in asdict(v).items() if b is not None} for k, v in old.images.items()
             if k in images or k == old.hub or old.pair(k).exists()} if old else {}
    if old and (dropped := [k for k in old.images if k not in known]):
        log.warning("left out, because they are not named now and there is no pairs/<name> of them: %s", ", ".join(dropped))
    names = [*known, *(k for k in images if k not in known)]
    if len(names) < 2:
        raise ValueError("give at least two images, each with a name")
    if fixed not in names:
        raise ValueError(f"fixed={fixed!r} is none of the images {names}")
    sources, given = {}, {}
    for name in names:
        v, before = images.get(name, {}), known.get(name, {})
        v = asdict(v) if isinstance(v, ImageSource) else dict(v) if isinstance(v, dict) else dict(path=v)
        v = {k: x for k, x in v.items() if x is not None}
        if before and os.path.realpath(v.get("path", before["path"])) == os.path.realpath(before["path"]):
            v = {**before, **v}
        if not v.get("path"):
            raise ValueError(f"image {name}: no path")
        if not Path(v["path"]).exists():
            raise FileNotFoundError(f"image {name}: {v['path']} does not exist" + ("; if it was moved, give its new path" if before else ""))
        given[name] = {k: x for k, x in v.items() if k not in SOURCE}
        if unknown := sorted(set(given[name]) - {"modality", *HE_SETTINGS}):
            raise ValueError(f"image {name}: unknown settings {unknown}; known are {', '.join([*SOURCE, 'modality', *HE_SETTINGS])}")
        if folder := given[name].get("affine_dir"):
            if not has_result(folder):
                raise FileNotFoundError(f"image {name}: {folder} holds no transform")
            given[name]["affine_dir"] = str(Path(folder).absolute())
        v = dict({k: v.get(k) for k in SOURCE}, path=str(Path(v["path"]).absolute()))
        sources[name] = ImageSource(**v).with_nuclear_channel()
    check_image_names(names, next((k for k in names if is_xenium_run(sources[k])), None))
    return sources, given


def _choose_hub(sources, fixed, hub=None):
    """The image that all others are matched to (see the top of this file). ``hub``: that of the images registered already."""
    xenium = [k for k in ([hub] if hub else []) + [fixed, *sources] if is_xenium_run(sources[k])]
    return xenium[0] if xenium else hub or fixed


def _polygons(samples, mapping, allow_unverified):
    """The sample polygons as a GeoJSON (parsed) in which each has a name, given by ``mapping`` if there is one."""
    from ..tissue.mapping import apply_mapping

    if mapping and not samples:
        raise ValueError("mapping needs the GeoJSON with the tissue pieces")
    if mapping:
        samples = apply_mapping(samples, mapping, allow_unverified=allow_unverified)
    if not samples:
        return None
    polygons = read_polygons(samples)
    check_names(p["properties"]["name"] for p in polygons)
    return dict(type="FeatureCollection", features=polygons)


def _inputs(hub, image, samples, given, folder):
    """All that the registration of ``image`` to the hub depends on; settings not given now stay as they were in ``folder``."""
    before, moving = read_json(folder / INPUTS), plain(image.identity())
    if before and before["moving"] == moving and given.get("modality") in (None, before["settings"]["modality"]):
        given = {**before["settings"], **given}
    try:
        settings = recipe(Pair(hub, image), **given)
    except (TypeError, ValueError) as e:
        raise ValueError(f"{image.path}: {e}") from None
    return plain(dict(fixed=hub.identity(), moving=moving, samples=samples, settings=settings))


def _check_done(out, inputs, hub, nuclei):
    """Finished images must have been made as they would be made now."""
    if nuclei and inputs and not holds_nuclei_of(out / "nuclei", hub, nuclei):
        raise ValueError(f"{out} holds images that were matched to other nuclei than those in {nuclei}; use a new output folder")
    if wrong := {k: d for k, v in inputs.items() if (d := difference(out / "pairs" / k, v))}:
        raise ValueError(f"{out} holds " + "; ".join(f"{k}, {d}" for k, d in wrong.items()) + ". Use a new output folder, or delete "
                         + " and ".join(str(out / "pairs" / k) for k in wrong) + " to register again")


def _still_valid(old, fixed, hub, done):
    """The checks of the last run that hold for this one: the same fixed image, and nothing they rest on is made again."""
    if old.fixed != fixed or not (fixed == hub or fixed in done):
        return {}
    made = lambda k: has_result(old.folder / "transforms" / k) and (old.folder / "qc" / f"windows_{k}.csv").exists()
    return {k: v for k, v in old.qc.items() if (k == hub or k in done) and made(k)}


# ------------------------------------------------------------------------------------------------------------- quality control
def _nuclei_on_fixed(reg, outlines):
    """(x, y) of the hub's nuclei in the fixed image (um), as far as it shows them."""
    import shapely

    c = shapely.centroid(outlines.geometry.values)
    x, y = reg.transform(reg.hub, reg.fixed).to_moving_um(shapely.get_x(c), shapely.get_y(c))
    on_it = shown(reg.images[reg.fixed], x, y)
    if on_it.mean() < 0.95:
        log.info("%.0f%% of the tissue of %s lies outside %s, the fixed image", 100 * (1 - on_it.mean()), reg.hub, reg.fixed)
    return np.column_stack([x, y])[on_it]


def _check(reg, name, res, nuclei_um, workers):
    """Is ``name`` in the right place on the fixed image, everywhere on the tissue? (``qc.verdict``; the windows are written to
    ``qc/windows_<name>.csv``)"""
    pair = Pair(reg.images[reg.fixed], reg.images[name])
    d = compare_windows(res, pair, nuclei_um, workers)
    d.to_csv(reg.folder / "qc" / f"windows_{name}.csv", index=False)
    info = dict(verdict(d), tissue_outside=outside_share(res, pair.moving, nuclei_um))
    log.log(logging.INFO if info["verdict"] == "good" else logging.WARNING, "%s on %s: %s", name, reg.fixed, describe(info))
    return info


def _window_map(reg, png):
    """Where the windows of every image are in place."""
    import pandas as pd

    tables = {f"{k}: {v['verdict']}": pd.read_csv(reg.folder / "qc" / f"windows_{k}.csv") for k, v in reg.qc.items()}
    draw_window_map(reg.images[reg.fixed], tables, png)


def _picture(reg, nuclei, nuclei_um, png, n=4):
    """The same windows in every image, moved onto the fixed one, with the outlines of the hub's ``nuclei``."""
    import geopandas as gpd
    import shapely

    from ..io.grid import image_on_grid
    from ..qc.figures import draw_side_by_side

    fixed = reg.images[reg.fixed]
    full, near = fixed.full(), fixed.near(QC_PX_UM)
    px = near.px_um
    shape = tuple(int(e / px) for e in full.extent_um)
    views = [(f"{reg.fixed} (fixed)", near, None if near.rgb else fixed.channel)]
    for name, source in reg.images.items():
        if name != reg.fixed:
            img = image_on_grid(source, reg.transform(reg.fixed, name).to_moving_um, shape, px, None if source.full().rgb else [source.channel])
            views.append((name, img, None if img.rgb else img.channel_names[0]))
    to_fixed, to_hub = reg.transform(reg.hub, reg.fixed), reg.transform(reg.fixed, reg.hub)

    def outlines(box):
        x, y = to_hub.to_moving_um(np.array([box[0], box[2], box[0], box[2]]), np.array([box[1], box[1], box[3], box[3]]))
        some = nuclei.cx[x.min():x.max(), y.min():y.max()].geometry.values
        return gpd.GeoSeries(shapely.transform(some, lambda xy: np.column_stack(to_fixed.to_moving_um(xy[:, 0], xy[:, 1]))))

    look_at = [v["look_at_um"] for v in reg.qc.values() if "look_at_um" in v]                   # a place that does not fit comes first
    centres = [*look_at[:n - 1], *window_centres(nuclei_um)[:200]]
    return draw_side_by_side(views, outlines, centres, png,
                             f"Every image on {reg.fixed}, nuclei of {reg.hub} outlined", n=n)
