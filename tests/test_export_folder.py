"""What a second run may do with an export folder: the record alone, without an export."""
import copy
import json

import numpy as np
import pandas as pd
import pytest

from slidereg.core.record import read_json
from slidereg.export.folder import ExportFolder

NOW = dict(slide="s", pair=dict(fixed=dict(content="x", channel="DAPI"), moving=dict(content="t", channel="hematoxylin"), nuclei="n"),
           grid=dict(shape=(100, 200), pixel_size_um=0.25), transform="T", target_name="he", cell_refinement=True, cell_anchor=None,
           params=dict(r_gap_um=1.0, scale_factors=(2, 2), in_px_um=0.2125), samples=None, xenium_stains=[], images={})
CODEX = dict(source="codex file", transform="C", colour=False)


def now(**changes):
    return dict(copy.deepcopy(NOW), **changes)


def finish(folder, *samples, qc=None):
    """Put down the files of a finished export."""
    (folder.out / "samples").mkdir(exist_ok=True)
    for f in (folder.slide_file(), *map(folder.sample_file, samples)):
        f.write_text("archive")
        folder.note(f)
    for name in folder.now["images"]:
        folder.image_file(name).mkdir(exist_ok=True)
        folder.table_file(name).write_text("table")
    (folder.out / "qc" / "refinement_qc.json").write_text(json.dumps(dict(samples=[dict(sample_id=k, file=k) for k in samples], **(qc or {}))))
    (folder.out / "REPORT.html").write_text("report")


def test_the_same_again_and_more(tmp_path):
    first = ExportFolder(tmp_path, now())
    first.begin()
    assert not first.is_complete()
    finish(first)
    assert ExportFolder(tmp_path, now()).is_complete()
    more = ExportFolder(tmp_path, now(samples=dict(A="a", B="b"), xenium_stains=["18S"], images=dict(codex=CODEX)))
    assert not more.is_complete() and more.samples_changed and not more.holds_all(more.slide_file())
    more.begin()
    finish(more, "A", "B")
    # what it holds stays in it, though it is not named again
    again = ExportFolder(tmp_path, now(samples=dict(A="a", B="b"), xenium_stains=["ATP1A1"]))
    assert again.now["xenium_stains"] == ["18S", "ATP1A1"] and again.now["images"] == dict(codex=CODEX) and not again.is_complete()
    assert ExportFolder(tmp_path, now(samples=dict(A="a", B="b"))).is_complete()


@pytest.mark.parametrize("changes, words", [
    (dict(slide="r"), "of the slide 's'"), (dict(transform="U"), "made with another transform"),
    (dict(target_name="codex"), "with the target name 'he'"), (dict(cell_refinement=False), "with cell refinement; use a new output folder"),
    (dict(cell_anchor="other"), "other per-cell shifts"), (dict(grid=dict(shape=(100, 200), pixel_size_um=0.5)), "another pixel size"),
    (dict(pair=dict(NOW["pair"], moving=dict(content="t", channel="gray"))), "another nuclear channel"),
    (dict(pair=dict(NOW["pair"], moving=dict(content="u", channel="gray"))), "another target image"),
    (dict(pair=dict(NOW["pair"], fixed=dict(content="y", channel="DAPI"))), "another Xenium run"),
    (dict(params=dict(NOW["params"], r_gap_um=2.0)), r"r_gap_um 1.0 \(now 2.0\)"), (dict(samples=dict(A="b")), "with other sample ids; use a new output folder")])
def test_something_else_is_refused(tmp_path, changes, words):
    first = ExportFolder(tmp_path, now(samples=dict(A="a")))
    first.begin()
    finish(first)
    before = read_json(tmp_path / "inputs.json")
    with pytest.raises(ValueError, match="already holds an export .*" + words):
        ExportFolder(tmp_path, now(**dict(dict(samples=dict(A="a")), **changes)))
    assert read_json(tmp_path / "inputs.json") == before
    ExportFolder(tmp_path, now(samples=dict(A="a"), params=dict(NOW["params"], in_px_um=1.0)))      # same outlines in another unit


def test_an_image_from_another_file_is_made_again_and_an_unfinished_one_left_out(tmp_path, caplog):
    first = ExportFolder(tmp_path, now(images=dict(codex=CODEX, mif=CODEX)))
    first.begin()
    first.image_file("codex").mkdir()
    first.table_file("codex").write_text("table")
    second = ExportFolder(tmp_path, now(images=dict(codex=dict(CODEX, transform="D"))))
    assert "mif is left out" in caplog.text and list(second.now["images"]) == ["codex"] and second.has_image("codex")
    second.begin()
    assert not second.image_file("codex").exists() and not second.table_file("codex").exists() and not second.has_image("codex")


@pytest.mark.parametrize("ids, given, words", [
    (None, None, None), (None, ["A", "B"], None), (["A", "B"], ["A", "B"], None), (["A", "B"], None, "give its sample polygons again"),
    (["A", "B"], ["B", "A"], "with other sample ids")])
def test_an_export_of_slidereg_03(tmp_path, ids, given, words):
    """It has no record: what it holds is read from its files."""
    for d in ("qc", "tables", "samples"):
        (tmp_path / d).mkdir()
    for f in ("s.zarr.tar.gz", "samples/s__A.zarr.tar.gz", "samples/s__B.zarr.tar.gz", "REPORT.html"):
        (tmp_path / f).write_text("archive")
    pd.DataFrame(dict(cell_id=["1", "2"], **(dict(sample_id=ids) if ids else {}))).to_parquet(tmp_path / "tables/cells.parquet")
    (tmp_path / "qc/refinement_qc.json").write_text(json.dumps(dict(
        grid=dict(shape=[100, 200], pixel_size_um=0.25), decision={}, params=dict(NOW["params"], n_rois=8),
        samples=[dict(sample_id=k, file=k) for k in ids or ()])))
    wanted = now(samples=dict(zip(given, "ab")) if given else None)
    if words:
        with pytest.raises(ValueError, match=words):
            ExportFolder(tmp_path, wanted, given)
        return
    folder = ExportFolder(tmp_path, wanted, given)
    assert folder.is_complete() == (ids == given) and folder.samples_changed == (ids != given)
    more = ExportFolder(tmp_path, dict(wanted, xenium_stains=["18S"]), given)
    assert not more.is_complete()
    more.begin()                                                                # from here on it has a record
    assert not ExportFolder(tmp_path, wanted, given).is_complete()
    for other, words in ((dict(slide="r"), "of the slide 's'"), (dict(cell_refinement=False), "with cell refinement"),
                         (dict(grid=dict(shape=(9, 9), pixel_size_um=0.25)), "another target image")):
        (tmp_path / "inputs.json").unlink(missing_ok=True)
        with pytest.raises(ValueError, match=words):
            ExportFolder(tmp_path, dict(wanted, **other), given)


def test_the_transform_of_an_export_of_03_shows_in_its_cells(tmp_path):
    """Also when the target shows only a part of the tissue: its border cuts the masks of some cells and leaves out others."""
    grid, centres = dict(shape=(3600, 3600), pixel_size_um=0.25), np.random.default_rng(0).uniform(-300, 900, (4000, 2))
    masks = centres + np.random.default_rng(1).normal(0, 0.3, centres.shape)    # the centre of a mask is not exactly that of its cell
    masks[(centres < 5).any(axis=1)] += 3
    masks[(centres < -5).any(axis=1)] = np.nan
    for d in ("qc", "tables"):
        (tmp_path / d).mkdir()
    (tmp_path / "s.zarr.tar.gz").write_text("archive")
    pd.DataFrame(dict(cell_stage2_x_um=masks[:, 0], cell_stage2_y_um=masks[:, 1])).to_parquet(tmp_path / "tables/cells.parquet")
    (tmp_path / "qc/refinement_qc.json").write_text(json.dumps(dict(grid=grid, decision={}, params=NOW["params"])))
    ExportFolder(tmp_path, now(grid=grid), centres=centres)
    for other in (centres + 0.8 * (centres < 300), centres[1:]):                # other at the border only; another number of cells
        with pytest.raises(ValueError, match="made with another transform"):
            ExportFolder(tmp_path, now(grid=grid), centres=other)


def test_an_unfinished_export_of_03_is_refused(tmp_path):
    (tmp_path / "work").mkdir()
    ExportFolder(tmp_path, now())
    (tmp_path / "work/stage2_cell.zarr").mkdir()
    with pytest.raises(ValueError, match="unfinished export of slidereg 0.3"):
        ExportFolder(tmp_path, now())
