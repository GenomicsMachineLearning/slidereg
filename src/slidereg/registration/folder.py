"""The output folder of ``slidereg register``: what it holds, and the transform between any two of its images.

=======================  ==============================================================================================
``registration.json``    the images, which one is fixed, and the check of every image that is finished
``pairs/<name>/``        the full ``register_nuclei`` output of one image against the hub; ``inputs.json``: made from what
``transforms/<name>/``   fixed um -> um in that image
``nuclei/``              the nuclei of the hub, unless it is a Xenium run that brings them
``samples.geojson``      the sample polygons, in pixels of the hub
``qc/``                  tables and pictures of the check
=======================  ==============================================================================================
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path

from .._version import __version__
from ..core.compose import identity, transform_between
from ..core.polygons import XENIUM_PX_UM
from ..core.record import INPUTS, read_json, write_json
from ..core.result import has_result, load_result
from ..io.source import ImageSource
from ..io.xenium import has_nuclei, is_xenium

MANIFEST = "registration.json"


@dataclass
class Registration:
    """The output of ``register_images``: the images and the transform between any two of them."""

    folder: Path
    fixed: str
    hub: str                                    # the image whose nuclei all others were matched to
    images: dict                                # name -> ImageSource
    in_px_um: float = XENIUM_PX_UM              # um per unit of the sample polygons
    qc: dict = field(default_factory=dict)      # name -> remaining shift against the fixed image; here = that image is finished

    @property
    def nuclei(self):
        """The folder with the nucleus outlines of the hub."""
        hub = self.images[self.hub]
        return hub.path if brings_nuclei(hub) else str(self.folder / "nuclei")

    @property
    def samples(self):
        """The file with the sample polygons, None without."""
        f = self.folder / "samples.geojson"
        return str(f) if f.exists() else None

    def pair(self, name):
        """The folder of the registration hub -> ``name``."""
        return self.folder / "pairs" / name

    def transform(self, source, target):
        """T: um in image ``source`` -> um in image ``target`` (a ``RegistrationResult``), for any two images by name."""
        for name in (source, target):
            if name not in self.images:
                raise ValueError(f"no image named {name!r}; this registration has {list(self.images)}")
        if source == target:
            full = self.images[source].full()
            return identity(full.extent_um, full.px0_um)
        if source == self.hub:
            return load_result(self.pair(target) / "stage2")
        if source == self.fixed and target in self.qc:
            return load_result(self.folder / "transforms" / target)
        return transform_between(self.transform(self.hub, source), self.transform(self.hub, target))

    def save(self):
        write_json(self.folder / MANIFEST, dict(
            slidereg_version=__version__, fixed=self.fixed, hub=self.hub, images={k: asdict(v) for k, v in self.images.items()},
            samples=self.samples and "samples.geojson", in_px_um=self.in_px_um, transforms={k: f"transforms/{k}" for k in self.qc},
            convention="transforms/<name> maps um in the fixed image to um in <name>", qc=self.qc))


def is_xenium_run(source):
    return source.kind == "xenium" or (source.kind is None and is_xenium(source.path))


def brings_nuclei(source):
    """True for a Xenium run with its nucleus outlines."""
    return is_xenium_run(source) and has_nuclei(source.path)


def is_finished(pair_folder):
    """True if ``register_nuclei`` ran to its end in this folder."""
    return (pair_folder / "nucleus_registration.json").exists() and has_result(pair_folder / "stage2")


def read_folder(folder):
    """The ``Registration`` in a folder, finished or not; None if there is none."""
    folder = Path(folder).absolute()
    d = read_json(folder / MANIFEST)
    return d and Registration(folder, d["fixed"], d["hub"], {k: ImageSource(**v) for k, v in d["images"].items()}, d["in_px_um"], d["qc"])


def load_registration(folder) -> Registration:
    """Read the output folder of ``register_images`` (a ``Registration`` is returned as it is)."""
    if isinstance(folder, Registration):
        return folder
    reg = read_folder(folder)
    if reg is None:
        raise FileNotFoundError(f"{folder}: no {MANIFEST}; is this the output folder of `slidereg register`?")
    if open_ := [k for k in reg.images if k != reg.fixed and k not in reg.qc]:
        raise ValueError(f"{folder}: the registration is not finished, {', '.join(open_)} missing. Run `slidereg register` again with "
                         "the same settings; what is done already is kept")
    return reg


def difference(pair_folder, inputs):
    """How the pair in this folder was made otherwise than with ``inputs``, in words; None if it was not."""
    old = read_json(pair_folder / INPUTS)
    if old is None or old == inputs:                                            # no note: a result of slidereg 0.3, copied here
        return None
    for side, another in (("fixed", "matched to the nuclei of another image"), ("moving", "made from another file")):
        if old[side] != inputs[side]:
            same_file = all(old[side][k] == inputs[side][k] for k in ("content", "shape"))
            return "made with " + _changes(old[side], inputs[side]) if same_file else another
    if old["samples"] != inputs["samples"]:
        return "made with other sample polygons" if old["samples"] else "made without sample polygons"
    return "made with " + _changes(old["settings"], inputs["settings"])


def _changes(old, new):
    return ", ".join(f"{k} {old.get(k)} (now {new.get(k)})" for k in sorted({*old, *new}) if old.get(k) != new.get(k))
