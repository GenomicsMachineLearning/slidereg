"""What to register: an image as the user names it, and a pair of images."""
from __future__ import annotations

import logging
from dataclasses import dataclass, replace
from numbers import Real
from pathlib import Path

from ..core.channels import check_channel, nuclear_channel, resolve_channel_index
from ..core.record import content_id, read_json
from .images import load_level, nearest_level, open_pyramid

log = logging.getLogger("slidereg")

QC_PX_UM = 0.425            # pixel size at which windows and nuclei are measured: enough for a shift of a tenth of a um


@dataclass(frozen=True)
class ImageSource:
    """One image and how to read it. Only ``path`` is needed when the file states its pixel size and names its channels."""

    path: str                       # Xenium output folder, .qptiff, or any TIFF / OME-TIFF / SVS
    channel: object = None          # registration channel: name or index; RGB: 'hematoxylin' | 'gray_inv' | 'gray'
    px_um: float | None = None      # um per pixel; needed when the file has none (most H&E TIFFs)
    kind: str | None = None         # 'xenium' | 'qptiff' | 'tiff'; default: from the path

    def __post_init__(self):
        if Path(self.path).name == "experiment.xenium":                         # the file that one opens in the Xenium Explorer
            object.__setattr__(self, "path", str(Path(self.path).parent))
        if self.px_um is not None and not (isinstance(self.px_um, Real) and self.px_um > 0):
            raise ValueError(f"{self.path}: the pixel size must be a number of um above 0, got {self.px_um!r}")

    def levels(self, cache_dir=None, workers=None):
        """Every pyramid level (``Image``), finest first."""
        return open_pyramid(self.path, self.kind, self.px_um, cache_dir, workers)

    def full(self):
        """The full-resolution level."""
        return self.levels()[0]

    def near(self, target_um, cache_dir=None, workers=None):
        """The level closest to ``target_um`` um/px, its grid shift against level 0 measured (``Image.calibrate``)."""
        img = nearest_level(self.levels(cache_dir, workers), target_um)
        img.calibrate()
        return img

    def load(self, target_um, cache_dir=None, workers=None):
        """The registration channel at the level closest to ``target_um``, normalised (``Level``)."""
        return load_level(self.path, self.kind, target_um, self.channel, self.px_um, cache_dir=cache_dir, workers=workers)

    def with_nuclear_channel(self):
        """The same image with its nuclear channel chosen, by name; a channel that was given is kept and checked."""
        img = self.full()
        try:
            channel = nuclear_channel(img.channel_names, img.rgb) if self.channel is None else self.channel
            check_channel(channel, img.channel_names, img.rgb)
            if isinstance(channel, int):
                name = img.channel_names[resolve_channel_index(channel, img.channel_names)]
                channel = name if img.channel_names.count(name) == 1 else channel
        except ValueError as e:
            raise ValueError(f"{self.path}: {e}") from None
        return replace(self, channel=channel)

    def identity(self):
        """What makes this the same image in a later run, wherever its file lies by then."""
        full, f = self.full(), Path(self.path)
        channel = self.channel if full.rgb or self.channel is None else resolve_channel_index(self.channel, full.channel_names)
        return dict(content=content_id(f / "experiment.xenium" if f.is_dir() else f), kind=full.kind, channel=channel,
                    px_um=round(full.px0_um, 6), shape=list(full.shape0))


@dataclass(frozen=True)
class Pair:
    """A moving image to register onto a fixed one, and the nucleus outlines of the fixed image."""

    fixed: ImageSource
    moving: ImageSource
    nuclei: str | None = None       # folder with nucleus_boundaries.parquet, um in the fixed image; None = the fixed Xenium run

    @classmethod
    def of(cls, fixed_path, moving_path, fixed_channel=None, moving_channel=None, fixed_kind=None, moving_kind=None,
           fixed_pixel_size_um=None, moving_pixel_size_um=None, nuclei=None):
        return cls(ImageSource(str(fixed_path), fixed_channel, fixed_pixel_size_um, fixed_kind),
                   ImageSource(str(moving_path), moving_channel, moving_pixel_size_um, moving_kind),
                   str(nuclei) if nuclei else None)

    @property
    def nuclei_dir(self):
        return Path(self.nuclei or self.fixed.path)

    def with_channels(self, fixed, moving):
        """The same pair with these channels where none was chosen."""
        f, m = self.fixed, self.moving
        return replace(self, fixed=f if f.channel is not None else replace(f, channel=fixed),
                       moving=m if m.channel is not None else replace(m, channel=moving))

    def with_nuclear_channels(self):
        return replace(self, fixed=self.fixed.with_nuclear_channel(), moving=self.moving.with_nuclear_channel())

    def check_transform(self, res, folder=None):
        """Stop when the transform ``res`` was made for images of another size or pixel size. ``folder``, where it was read from,
        may name the files (``stage2.json``): a warning when they were others."""
        note = read_json(Path(folder) / "stage2.json") if isinstance(folder, (str, Path)) else None
        for side, im in dict(fixed=self.fixed.full(), moving=self.moving.full()).items():
            extent, px = getattr(res, f"{side}_extent_um"), getattr(res, f"{side}_px0_um")
            size = lambda e, p: f"{e[1] / p:.0f} x {e[0] / p:.0f} pixels of {p:.4g} um"
            if abs(px / im.px0_um - 1) > 1e-3 or any(abs(a - b) > 1e-3 * b + 2 * px for a, b in zip(extent, im.extent_um)):
                raise ValueError(f"the transform in {folder or 'use'} does not belong to {im.path}: it was made for an image of "
                                 f"{size(extent, px)}, this one has {size(im.extent_um, im.px0_um)}")
            was = (note or {}).get("inputs", {}).get(side, {}).get("content")
            if was not in (None, self.identity()[side]["content"]):
                log.warning("the transform in %s was made with another file than %s, of the same size: is it the right one?", folder, im.path)

    def identity(self):
        """``ImageSource.identity`` of both images, and which nuclei outline the fixed one."""
        outlines = self.nuclei_dir / "nucleus_boundaries.parquet"
        return dict(fixed=self.fixed.identity(), moving=self.moving.identity(), nuclei=content_id(outlines) if outlines.exists() else None)
