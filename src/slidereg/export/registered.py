"""From the output folder of ``slidereg register`` to files: the registered cells (``export_registered``) and the images alone
(``export_images``)."""
from __future__ import annotations

import json
import logging
import os
import tempfile
from pathlib import Path

import tifffile

from ..core.record import plain
from ..io.grid import image_on_grid
from ..io.ome_tiff import write_ome_tiff
from ..io.tiff import ome_description
from ..io.xenium import is_xenium
from ..qc.verdict import describe
from ..registration.folder import load_registration
from .final import export_final
from .warp import coarser, write_image

log = logging.getLogger("slidereg")


def export_registered(registration, out_dir, target=None, images=None, target_channel=None, **options):
    """``export_final`` with its inputs taken from a registration: everything on the grid of ``target`` (a name; default: the
    fixed image). ``images``: names of the further images to move onto it (default: all). The Xenium run gives cells and
    transcripts. ``options`` go to ``export_final``."""
    reg = load_registration(registration)
    target = target or reg.fixed
    images = [k for k in reg.images if k not in (reg.hub, target)] if images is None else list(images)
    if unknown := [k for k in (target, *images) if k not in reg.images]:
        raise ValueError(f"no image named {unknown}; this registration has {list(reg.images)}")
    xenium, image = reg.images[reg.hub], reg.images[target]
    if not is_xenium(xenium.path):
        raise ValueError("the registered export needs a Xenium run among the images (it gives the cells); `slidereg export-images` "
                         "writes the images alone")
    options = dict(dict(samples_geojson=reg.samples, in_px_um=reg.in_px_um), **options)
    same = target == reg.hub
    return export_final(xenium.path, image.path, None if same else reg.pair(target) / "stage2", out_dir,
                        target_kind=image.kind, target_px_um=image.px_um, target_channel=image.channel if target_channel is None else target_channel,
                        target_name=None if same else target, registration_check=_check(reg, [reg.hub, target, *images]),
                        images={k: (reg.images[k], reg.transform(reg.hub, k)) for k in images if k not in (target, reg.hub)}, **options)


def _check(reg, names):
    """What the registration found out about these images, {name: verdict and numbers}, with a warning for each that is not good."""
    check = {k: reg.qc[k] for k in dict.fromkeys(names) if k in reg.qc}
    for name, info in check.items():
        if info["verdict"] != "good":
            log.warning("the registration of %s is not good: %s; see %s", name, describe(info), reg.folder / "qc")
    return check


def export_images(registration, out_dir, images=None, onto=None, channels=None, downsample=1, workers=None):
    """Write registered images on one pixel grid as pyramidal OME-TIFFs, ``<name>_on_<onto>.ome.tif``.

    ``images``: names (default: all but ``onto``); ``onto``: the image whose grid is used (default: the fixed one);
    ``channels``: only these channels of the multichannel images; ``downsample``: a grid that many times coarser. A file that is
    there already is kept, and written again only if the registration or the source image has changed; one with other channels or
    on another grid is an error. Returns {name: file, channels, pixel size, shape, verdict of the registration}; there is a verdict
    for each image with the fixed one, not for two others."""
    import zarr

    reg = load_registration(registration)
    onto = onto or reg.fixed
    images = [k for k in reg.images if k != onto] if images is None else [images] if isinstance(images, str) else list(images)
    channels = [channels] if isinstance(channels, str) else channels
    if unknown := [k for k in (onto, *images) if k not in reg.images]:
        raise ValueError(f"no image named {unknown}; this registration has {list(reg.images)}")
    if downsample < 1 or downsample != int(downsample):
        raise ValueError(f"downsample is {downsample}, it must be a whole number, 1 or more")
    have = {k: reg.images[k].full() for k in images}
    if missing := [c for c in channels or () if not any(c in im.channel_names for im in have.values() if not im.rgb)]:
        raise ValueError(f"no channel named {missing}; there are " + "; ".join(f"{k}: {', '.join(im.channel_names)}" for k, im in have.items() if not im.rgb))
    check, out, full = _check(reg, [onto, *images]), Path(out_dir), reg.images[onto].full()
    compared = lambda name: name if onto == reg.fixed else onto if name == reg.fixed else None         # only with the fixed image
    shape, px = coarser(full.shape, int(downsample)), full.px0_um * int(downsample)

    done, todo = {}, []
    for name, im in have.items():
        pick = [i for i, c in enumerate(im.channel_names) if im.rgb or not channels or c in channels]
        if not pick:
            log.info("%s has none of these channels: no file", name)
            continue
        res, file = reg.transform(onto, name), out / f"{name}_on_{onto}.ome.tif"
        note = plain(dict(source=reg.images[name].identity(), transform=res.fingerprint(), channels=[im.channel_names[i] for i in pick],
                          pixel_size_um=px, shape=shape))
        done[name] = dict(file=str(file), channels=note["channels"], pixel_size_um=px, shape=list(shape), registration=check.get(compared(name), {}).get("verdict"))
        if not _is_written(file, note):
            todo.append((file, note, image_on_grid(reg.images[name], res.to_moving_um, shape, px, pick)))
    out.mkdir(parents=True, exist_ok=True)
    for file, note, view in todo:
        log.info("writing %s: %d x %d px, channels %s", file, shape[1], shape[0], ", ".join(view.channel_names))
        with tempfile.TemporaryDirectory(dir=out, prefix=".part_") as tmp:
            whole = zarr.open(str(write_image(view, Path(tmp) / "image.zarr", workers=workers)), mode="r")
            write_ome_tiff(Path(tmp) / file.name, whole, px, view.channel_names, view.rgb, workers=workers, description=json.dumps(note))
            os.replace(Path(tmp) / file.name, file)
    return done


def _is_written(file, note):
    """True if ``file`` is there and was made from the same; an error if it holds something else than what is asked for."""
    if not file.exists():
        return False
    with tifffile.TiffFile(file) as tf:
        text = ome_description(tf)
    old = json.loads(text) if text.startswith("{") else {}
    if old == note:
        log.info("%s is there already", file)
        return True
    if any(old.get(k) != note[k] for k in ("channels", "pixel_size_um", "shape")):
        raise ValueError(f"{file} is there already with " + (f"the channels {', '.join(old['channels'])} at {old['pixel_size_um']:g} um per pixel"
                         if old else "something that slidereg did not write") + "; use another output folder")
    log.info("%s was made with another registration or from another file: it is written again", file)
    return False
