"""What an export folder was made from and what its archives hold, so that a later run adds to it or stops, but never mixes.

``OUT/inputs.json`` is written before the first step. A later run in the same folder must have the same slide, target, transform
and settings; it may add sample polygons, Xenium stains and further images. What an export holds stays in it: what is not named
again is taken along. ``OUT/qc/archives.json`` says what each finished archive holds; one that lacks something is made again.
"""
from __future__ import annotations

import logging
import shutil
from pathlib import Path

import numpy as np

from ..core.record import INPUTS, plain, read_json, write_json

log = logging.getLogger("slidereg")

ADDED = ("samples", "xenium_stains", "images")          # what a later run may add
STAGE2_UM = ("cell_stage2_x_um", "cell_stage2_y_um")    # columns of the cell table: the centre of the mask as registered
SAME_PLACE_UM = 0.25                                    # masks agree with their own transform to 0.1 um (medians of 300 um blocks)
NOT_COMPARED = ("in_px_um", "tile_px")                  # changes nothing in the result, or shows in the outlines


class ExportFolder:
    """The output folder of ``export_final``.

    ``now``: what the export is made from (slide, pair, grid, transform, target_name, cell_refinement, cell_anchor, params) and
    what it is to hold (samples: {name: outline} or None; xenium_stains: names; images: {name: dict(source, transform, colour)}).
    What the folder holds already is added to it. ``sample_ids``: the sample of every cell, ``centres``: where the transform puts
    the cells (x, y in um on the target), both to compare with an export of slidereg 0.3, which left no note."""

    def __init__(self, out, now, sample_ids=None, centres=None):
        self.out, self.now = Path(out), plain(now)
        self.archives = read_json(self.out / "qc" / "archives.json") or {}
        self.qc = read_json(self.out / "qc" / "refinement_qc.json") or {}
        nothing = dict(self.now, samples=None, xenium_stains=[], images={})
        old = read_json(self.out / INPUTS)
        if old is None and not self.qc and any((self.out / "work").glob("*")):
            raise ValueError(f"{self.out} holds an unfinished export of slidereg 0.3, which does not tell what it was made from; use a new "
                             "output folder, or delete this one")
        old = old or (self._made_by_03(nothing, sample_ids, centres) if self.qc else nothing)
        if wrong := list(self._differences(old, self.now)):
            raise ValueError(f"{self.out} already holds an export {', '.join(wrong)}; use a new output folder")
        self.samples_changed = old["samples"] != self.now["samples"]
        self.now["xenium_stains"] = sorted({*old["xenium_stains"], *self.now["xenium_stains"]})
        images = self.now["images"]
        self.again = [k for k, was in old["images"].items() if k in images and was != images[k]]
        for name in [k for k in old["images"] if k not in images]:
            images[name] = old["images"][name]
            if not self.has_image(name) and not any(name in a["images"] for a in self.archives.values()):
                del images[name]
                log.warning("%s is left out: the last run did not finish it, and it is not named now", name)

    def slide_file(self, archive=True):
        return self.out / f"{self.now['slide']}.zarr{'.tar.gz' if archive else ''}"

    def sample_file(self, name):
        return self.out / "samples" / f"{self.now['slide']}__{name}.zarr.tar.gz"

    def image_file(self, name):
        """A further image on the target grid."""
        return self.out / "work" / f"image_{name}.zarr"

    def table_file(self, name):
        """The intensities of a further image per cell."""
        return self.out / "work" / f"image_protein_{name}.npz"

    def has_image(self, name):
        """True if ``work/`` has all of this image: a fluorescence image comes with its intensities per cell."""
        return self.image_file(name).exists() and (self.now["images"][name]["colour"] or self.table_file(name).exists())

    def begin(self):
        """Write down what the export is made from. An image that is made from something else now is removed first."""
        for d in ("work", "qc", "figures", "tables"):
            (self.out / d).mkdir(parents=True, exist_ok=True)
        for name in self.again:
            log.info("%s comes from another file or another transform than before: it is made again", name)
            shutil.rmtree(self.image_file(name), ignore_errors=True)
            self.table_file(name).unlink(missing_ok=True)
        write_json(self.out / "qc" / "archives.json", self.archives)
        write_json(self.out / INPUTS, self.now)

    # ---------------------------------------------------------------------------------------------------------- the archives
    def holds_all(self, file):
        """True if this archive is finished and has everything that the export is to hold."""
        return file.exists() and self.archives.get(file.name) == {k: self.now[k] for k in ADDED}

    def note(self, file):
        """Say that this archive is finished."""
        self.archives[file.name] = {k: self.now[k] for k in ADDED}
        write_json(self.out / "qc" / "archives.json", self.archives)

    def is_complete(self, archive=True):
        """True if there is nothing left to do."""
        rows = self.qc.get("samples", [])
        files = [self.slide_file(archive), *(self.sample_file(r["sample_id"]) for r in rows if r["file"])]
        missing = len(self.now["samples"] or ()) > 1 and {r["sample_id"] for r in rows} != set(self.now["samples"])
        return not missing and (self.out / "REPORT.html").exists() and all(map(self.holds_all, files))

    # ------------------------------------------------------------------------------------------------------------- the check
    def _differences(self, old, now):
        """How the export in the folder differs from the one asked for, in words."""
        was, target = old["pair"]["moving"], now["pair"]["moving"]
        (shape, px), (new_shape, new_px) = ((x["grid"]["shape"], x["grid"]["pixel_size_um"]) for x in (old, now))
        if old["slide"] != now["slide"]:
            yield f"of the slide {old['slide']!r}"
        if any(old["pair"][k] != now["pair"][k] for k in ("fixed", "nuclei")):
            yield "of another Xenium run"
        if was["content"] != target["content"] or shape != new_shape or abs(px / new_px - 1) > 1e-6:
            yield "on another target image, or with another pixel size"
        elif was["channel"] != target["channel"]:
            yield "with another nuclear channel of the target"
        if old["transform"] != now["transform"]:
            yield "made with another transform"
        if old["target_name"] != now["target_name"]:
            yield f"with the target name {old['target_name']!r}"
        if old["cell_refinement"] != now["cell_refinement"]:
            yield f"{'with' if old['cell_refinement'] else 'without'} cell refinement"
        elif old["cell_anchor"] != now["cell_anchor"]:
            yield "with other per-cell shifts (anchor_dir)"
        for k, v in old["params"].items():
            if k in now["params"] and k not in NOT_COMPARED and v != now["params"][k]:
                yield f"with {k} {v} (now {now['params'][k]})"
        finished = any(f.exists() for f in (self.slide_file(), self.slide_file(archive=False), self.out / "samples"))
        if old["samples"] and old["samples"] != now["samples"] and finished:
            yield "with other sample ids"

    def _made_by_03(self, nothing, sample_ids, centres):
        """The note that slidereg 0.3 did not write, as far as its files tell. Its exports hold the target only. Which transform it
        was made with shows in the positions of the cells."""
        import pyarrow.parquet as pq

        held, table = {k: nothing[k] for k in ADDED}, self.out / "tables" / "cells.parquet"
        if centres is not None and table.exists() and not _same_places(pq.read_table(table, columns=list(STAGE2_UM)).to_pandas(), centres,
                                                                                 self.now["grid"]):
            held["transform"] = "another"
        if table.exists() and "sample_id" in pq.read_schema(table).names:
            if sample_ids is None:
                raise ValueError(f"{self.out} holds an export of slidereg 0.3 with sample ids: give its sample polygons again")
            same = pq.read_table(table, columns=["sample_id"])["sample_id"].to_pylist() == list(sample_ids)
            held["samples"] = self.now["samples"] if same else "others"
        slides = [f for f in self.out.glob("*.zarr*") if f.name.endswith((".zarr", ".zarr.tar.gz"))]
        self.archives = {f.name: {k: held[k] for k in ADDED} for f in [*slides, *self.out.glob("samples/*.zarr.tar.gz")]}
        mine = not slides or any(f in slides for f in (self.slide_file(), self.slide_file(archive=False)))
        return dict(nothing, **held, slide=self.now["slide"] if mine else slides[0].name.partition(".zarr")[0], grid=self.qc["grid"],
                    params=self.qc["params"], cell_refinement=self.qc["decision"].get("cell_refinement", True))


def _same_places(table, centres, grid, block_um=300.0, least=20, border_um=20.0):
    """True if the masks of an export lie where a transform puts the cells. The centre of a mask is not exactly that of its cell;
    over the cells of a block these differences cancel out. Cells at the border of the target do not count: it cuts their masks."""
    import pandas as pd

    if len(table) != len(centres):
        return False
    size = np.array(grid["shape"][::-1]) * grid["pixel_size_um"]
    inside = ((centres > border_um) & (centres < size - border_um)).all(axis=1)
    d = pd.DataFrame(table[list(STAGE2_UM)].values[inside] - centres[inside], columns=["x", "y"]).groupby([*(centres[inside] // block_um).T])
    shift = d.median()[d.x.count() >= least]
    return not (np.hypot(shift.x, shift.y) > SAME_PLACE_UM).any()
