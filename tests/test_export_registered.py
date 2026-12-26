"""Exports of a registration with three images, compared with the way the synthetic slide was drawn (transforms known, no elastix)."""
import dataclasses
import importlib.util
import json

import numpy as np
import pandas as pd
import pytest
import tifffile

from slidereg import export_images, export_registered, load_registration, load_result, register_images
from slidereg.io.archive import open_zarr_targz
from slidereg.registration import multi
from slidereg.example import STAINS, write_slides

SIZE = 340.0
pytestmark = pytest.mark.skipif(not all(importlib.util.find_spec(m) for m in ("spatialdata", "rasterio", "scanpy", "anndata", "h5py")),
                                reason="needs the 'final' extra (spatialdata, rasterio, scanpy, anndata, h5py)")


@pytest.fixture(scope="module")
def slide(tmp_path_factory):
    folder = tmp_path_factory.mktemp("slide")
    s = write_slides(folder, size_um=SIZE, spacing_um=12.0, proteins=("CD8", "KI67"))
    box = lambda a, b: [[[a, 0], [b, 0], [b, SIZE], [a, SIZE], [a, 0]]]          # um, see in_px_um below
    (folder / "samples.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=[
        dict(type="Feature", properties=dict(name=n), geometry=dict(type="Polygon", coordinates=box(*b)))
        for n, b in (("left", (0, SIZE / 2)), ("right", (SIZE / 2, SIZE)))])))
    return dict(s, folder=folder)


@pytest.fixture(scope="module")
def reg(slide, tmp_path_factory):
    """Fixed H&E, a CODEX image and a Xenium run with two samples; ``register_nuclei`` replaced by the known transforms."""
    def known(fixed, moving, out, samples=None, **options):
        name = {str(slide["he"]): "he", str(slide["codex"]): "codex"}[str(moving)]
        slide["truth"][name].result(0.2125, 0.25 if name == "he" else 0.5).save(out / "stage2")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(multi, "register_nuclei", known)
        return register_images(dict(xenium=slide["xenium"], he=dict(path=slide["he"], px_um=0.25), codex=slide["codex"]), "he",
                               tmp_path_factory.mktemp("reg") / "reg", samples=slide["folder"] / "samples.geojson", in_px_um=1.0, workers=2)


def value(table, name):
    x = table[:, name].X
    return np.asarray(x.toarray() if hasattr(x, "toarray") else x).ravel()


def pixels(sdata, name):
    return sdata.images[name]["scale0"]["image"]


def check_content(sdata, slide, target, px_um):
    """What every export must hold, whatever its target: cells and tables of the drawn slide."""
    third, fourth = np.arange(len(slide["centres"])) % 3 == 0, np.arange(len(slide["centres"])) % 4 == 0
    x, y = slide["truth"][target](*slide["centres"].T) if target != "xenium" else slide["centres"].T
    obs = sdata.tables["table"].obs
    e = np.hypot(obs.cell_stage2_x_px * px_um - x, obs.cell_stage2_y_px * px_um - y)       # some drawn cells overlap each other
    assert np.median(e) < 0.1 and np.percentile(e, 65) < 0.3
    rna = value(sdata.tables["xenium_protein"], "18S")
    assert np.percentile(rna[~third], 10) > 3 * np.percentile(rna[third], 90)
    if "codex_protein" in sdata.tables:
        cd3 = value(sdata.tables["codex_protein"], "CD3")
        assert np.median(cd3[fourth]) > 10 * np.median(cd3[~fourth])
    counts = sdata.tables["xenium_protein_counts"]
    assert list(counts.var_names) == ["CD8", "KI67"] and (value(counts, "CD8") == np.arange(len(obs)) % 5 + 1).all()
    assert list(sdata.tables["table"].var_names) == ["G1", "G2", "G3"]                   # proteins are not among the genes


@pytest.mark.slow
def test_stains_and_images_can_be_added_to_a_finished_export(slide, reg, tmp_path):
    import spatialdata as sd

    out, run = tmp_path / "export", dict(slide="s", workers=2, refine_cells=False, qc_windows=60)
    qc = export_registered(reg, out, images=[], **run)
    assert qc["grid"]["target_name"] == "he" and sorted(p.name for p in (out / "samples").glob("*.tar.gz")) == ["s__left.zarr.tar.gz", "s__right.zarr.tar.gz"]
    with open_zarr_targz(out / "s.zarr.tar.gz", clean=True) as arc:
        assert set(sd.read_zarr(arc.path).images) == {"target", "xenium_dapi_stage2"}
    before = pd.read_parquet(out / "tables/cells.parquet")

    export_registered(reg, out, xenium_stains=["18S"], images=[], **run)                 # one stain now
    qc = export_registered(reg, out, xenium_stains="all", **run)                         # all of them, and the CODEX image
    assert qc["xenium_stains"]["channels"] == list(STAINS) and qc["images"]["codex"]["table"] == "codex_protein" and qc["target_checksum"]["identical"]
    pd.testing.assert_frame_equal(before, pd.read_parquet(out / "tables/cells.parquet"))
    assert (out / "figures/all_images.png").stat().st_size > 50_000 and "xenium_protein" in (out / "REPORT.md").read_text()
    he = np.moveaxis(tifffile.imread(slide["he"]), -1, 0)
    with open_zarr_targz(out / "s.zarr.tar.gz", clean=True) as arc:
        s = sd.read_zarr(arc.path)
        assert set(s.images) == {"target", "xenium_dapi_stage2", "xenium_stains", "codex"}
        assert np.array_equal(pixels(s, "target"), he)
        check_content(s, slide, "he", 0.25)
        # the moved stain image and the native table tell the same: brightness of the cells on the H&E grid
        from scipy import ndimage as ndi

        on_he = ndi.mean(np.asarray(pixels(s, "xenium_stains").sel(c="18S")), np.asarray(s.labels["cell_stage2"]["scale0"]["image"]),
                         np.arange(1, len(slide["centres"]) + 1))
        native = value(s.tables["xenium_protein"], "18S")
        assert np.corrcoef(on_he, native)[0, 1] > 0.99 and np.median(on_he / native) == pytest.approx(1, abs=0.03)
    with open_zarr_targz(out / "samples/s__right.zarr.tar.gz", clean=True) as arc:       # the samples hold the new parts, too
        s = sd.read_zarr(arc.path)
        assert set(s.images) == {"target", "xenium_dapi_stage2", "xenium_stains", "codex"} and {"xenium_protein", "codex_protein"} <= set(s.tables)
        assert s.tables["xenium_protein"].n_obs == s.tables["table"].n_obs == (before.sample_id == "right").sum() > 0

    with pytest.raises(ValueError, match="without cell refinement; use a new output folder"):
        export_registered(reg, out, **dict(run, refine_cells=True))


@pytest.mark.slow
def test_an_export_onto_the_codex_image(slide, reg, tmp_path):
    import spatialdata as sd

    out = tmp_path / "export"
    qc = export_registered(reg, out, target="codex", xenium_stains="all", slide="s", workers=2, refine_cells=False, qc_windows=60)
    assert qc["grid"]["target_name"] == "codex" and qc["target_checksum"]["identical"] and "warning" not in qc["window_qc"]
    with open_zarr_targz(out / "s.zarr.tar.gz", clean=True) as arc:
        s = sd.read_zarr(arc.path)
        assert set(s.images) == {"target", "xenium_dapi_stage2", "xenium_stains", "he"}
        assert np.array_equal(pixels(s, "target"), tifffile.imread(slide["codex"]))
        check_content(s, slide, "codex", 0.5)


@pytest.mark.slow
def test_a_finished_export_without_its_work_folder(slide, reg, tmp_path):
    """``work/`` may be deleted: nothing is done again unless something is added, and then everything needed is made again. A
    further image that shows a part of the tissue gives no value to the cells beside it."""
    import shutil

    import spatialdata as sd

    whole = tifffile.imread(slide["codex"])
    half = whole.shape[2] * 6 // 10
    tifffile.imwrite(tmp_path / "part.ome.tif", whole[..., :half], ome=True,
                     metadata=dict(axes="CYX", PhysicalSizeX=0.5, PhysicalSizeY=0.5, Channel=dict(Name=["DAPI", "CD3"])))
    part = dataclasses.replace(reg, images=dict(reg.images, codex=dataclasses.replace(reg.images["codex"], path=str(tmp_path / "part.ome.tif"))),
                               qc=dict(reg.qc, codex=dict(reg.qc["codex"], verdict="check")))
    out, run = tmp_path / "export", dict(slide="s", workers=2, refine_cells=False, qc_windows=60)
    qc = export_registered(part, out, **run)
    text = (out / "REPORT.md").read_text()
    assert "An image is not registered well everywhere" in text and "**codex** check (" in text and qc["registration_check"]["codex"]["verdict"] == "check"
    before = {f: f.stat().st_mtime_ns for f in out.rglob("*.tar.gz")}
    assert len(before) == 3
    with open_zarr_targz(out / "s.zarr.tar.gz", clean=True) as arc:
        s = sd.read_zarr(arc.path)
        x, cd3 = slide["truth"]["codex"](*slide["centres"].T)[0], value(s.tables["codex_protein"], "CD3")
        assert np.isnan(cd3[x > half * 0.5 + 6]).all() and np.isfinite(cd3[x < half * 0.5 - 6]).all()
        assert qc["images"]["codex"]["cells_outside"] == np.isnan(cd3).sum() > 20 and "cells lie outside this image" in text

    shutil.rmtree(out / "work")
    again = export_registered(part, out, **run)
    assert again == json.loads((out / "qc/refinement_qc.json").read_text()) and not (out / "work").exists()
    assert before == {f: f.stat().st_mtime_ns for f in out.rglob("*.tar.gz")}
    with pytest.raises(ValueError, match="also holds codex, .* name codex again, too"):
        export_registered(part, out, images=[], xenium_stains=["18S"], **run)
    export_registered(part, out, xenium_stains=["18S"], **run)
    with open_zarr_targz(out / "samples/s__left.zarr.tar.gz", clean=True) as arc:
        s = sd.read_zarr(arc.path)
        assert {"xenium_stains", "codex"} <= set(s.images) and len(s.points["transcripts"]) > 0
        # every image and mask is cut at the same place, at full resolution and below
        x0, y0, x1, y1 = next(r["box_px"] for r in qc["samples"] if r["sample_id"] == "left")
        he = np.moveaxis(tifffile.imread(slide["he"]), -1, 0)[:, y0:y1, x0:x1]
        assert (x0 % 32, y0 % 32) == (0, 0) and np.array_equal(pixels(s, "target"), he)
        assert pixels(s, "codex").shape[1:] == tuple(np.ceil(np.array(he.shape[1:]) / 2)) and pixels(s, "xenium_stains").shape[1:] == he.shape[1:]


@pytest.mark.slow
def test_the_xenium_run_itself_as_the_target_and_its_explorer_folder(slide, reg, tmp_path):
    """Everything on Xenium's own pixels: nothing about the cells changes, the other images come to them."""
    import spatialdata as sd

    qc = export_registered(reg, tmp_path / "x", target="xenium", slide="s", workers=2)
    assert qc["decision"]["cell_refinement"] is False and "window_qc" not in qc
    with open_zarr_targz(tmp_path / "x/s.zarr.tar.gz", clean=True) as arc:
        s = sd.read_zarr(arc.path)
        assert set(s.images) == {"target", "xenium_dapi_stage2", "he", "codex"}
        assert [str(c) for c in pixels(s, "target").c.values] == ["DAPI", *STAINS]
        check_content(s, slide, "xenium", 0.2125)
        r, c = (slide["centres"].T[::-1] / 0.2125).astype(int)
        nuclei, corner = np.median(np.asarray(pixels(s, "he"))[:, r, c], 1), np.asarray(pixels(s, "he"))[:, 5, 5]
        assert nuclei[0] < 160 and corner.min() > 230                                    # purple at the nuclei, white beside the tissue

    if importlib.util.find_spec("sopa"):
        from slidereg import export_explorer

        done = export_explorer(tmp_path / "x/s.zarr.tar.gz", tmp_path / "explorer", workers=2)
        assert done["morphology_channels"] == ["DAPI", *STAINS, "CODEX DAPI", "CD3"] and done["colour_images"] == ["he.ome.tif"]
        with tifffile.TiffFile(tmp_path / "explorer/he.ome.tif") as t:
            assert t.series[0].shape[:2] == tuple(done["image_shape_yx"])


@pytest.mark.slow
def test_a_slide_whose_cells_all_fit_gets_no_shifts(slide, reg, tmp_path):
    """No cell needs a shift of its own here: the refinement runs, moves nothing and says so."""
    qc = export_registered(reg, tmp_path / "x", slide="s", images=[], workers=2, archive=False, qc_windows=60)
    assert qc["decision"]["cell_refinement"] and not qc["decision"]["apply_shifts"] and qc["applied"]["n"] == qc["shifted_pixels_changed"]["n"] == 0
    assert "No cell is a candidate for a shift of its own" in (tmp_path / "x/REPORT.md").read_text()


def test_wrong_requests_are_refused_at_once(slide, reg, tmp_path):
    for options, words in ((dict(xenium_stains=["CD3"]), "no Xenium stain named .'CD3'.; this run has"),
                           (dict(images=["mif"]), "no image named .'mif'"), (dict(target="mif"), "no image named .'mif'")):
        with pytest.raises(ValueError, match=words):
            export_registered(reg, tmp_path / "x", **options)
    from slidereg import export_final

    pairs = reg.folder / "pairs"
    with pytest.raises(ValueError, match="'target' cannot name an image here"):
        export_final(slide["xenium"], slide["he"], pairs / "he/stage2", tmp_path / "x", target_px_um=0.25,
                     images=dict(target=(slide["codex"], pairs / "codex/stage2")))
    assert not (tmp_path / "x").exists()


def test_registered_images_as_ome_tiff(slide, reg, tmp_path):
    done = export_images(reg, tmp_path, workers=2)                                       # onto the fixed H&E, full resolution
    assert set(done) == {"xenium", "codex"} and done["codex"]["channels"] == ["DAPI", "CD3"]
    x, y = slide["truth"]["he"](*slide["centres"].T)
    with tifffile.TiffFile(tmp_path / "xenium_on_he.ome.tif") as t:
        assert t.series[0].shape == (3, *tifffile.imread(slide["he"]).shape[:2]) and "0.25" in t.ome_metadata
        dapi = t.series[0].asarray()[0]
    at_nuclei = dapi[(y / 0.25).astype(int), (x / 0.25).astype(int)]
    assert np.percentile(at_nuclei, 2) > 10 * np.median(dapi)
    stamp = (tmp_path / "codex_on_he.ome.tif").stat().st_mtime_ns
    export_images(reg, tmp_path, images=["codex"])                                       # the same again: kept
    assert (tmp_path / "codex_on_he.ome.tif").stat().st_mtime_ns == stamp and not list(tmp_path.glob(".part_*"))
    for options, words in ((dict(channels=["CD3"]), "is there already with the channels DAPI, CD3 at 0.25 um per pixel; use another output folder"),
                           (dict(downsample=4), "use another output folder"), (dict(downsample=0), "a whole number, 1 or more"),
                           (dict(channels=["DAPI", "CD4"]), "no channel named .'CD4'.; there are codex: DAPI, CD3")):
        with pytest.raises(ValueError, match=words):
            export_images(reg, tmp_path, images=["codex"], **options)
    other = export_images(reg, tmp_path / "other", onto="codex", downsample=8, workers=2)
    assert {k: v["registration"] for k, v in other.items()} == dict(he="good", xenium=None)         # each was compared with the H&E only
    small = export_images(reg, tmp_path / "small", channels=["CD3"], downsample=4, workers=2)
    assert list(small) == ["codex"] and small["codex"]["pixel_size_um"] == 1.0 and small["codex"]["shape"] == [int(SIZE), int(SIZE)]


def test_images_are_written_again_after_another_registration(slide, reg, tmp_path):
    import shutil

    other = tmp_path / "reg"
    shutil.copytree(reg.folder, other)
    run = dict(images=["codex"], downsample=4, workers=2)
    export_images(other, tmp_path / "im", **run)
    res = load_result(other / "transforms/codex")
    dataclasses.replace(res, field=dataclasses.replace(res.field, dx=res.field.dx + 30)).save(other / "transforms/codex")
    export_images(other, tmp_path / "im", **run)
    export_images(other, tmp_path / "fresh", **run)
    a, b = (tifffile.imread(tmp_path / k / "codex_on_he.ome.tif") for k in ("im", "fresh"))
    assert np.array_equal(a, b)
    (tmp_path / "mine").mkdir()
    tifffile.imwrite(tmp_path / "mine/codex_on_he.ome.tif", a)
    with pytest.raises(ValueError, match="something that slidereg did not write"):
        export_images(other, tmp_path / "mine", **run)


def test_without_a_xenium_run_only_the_images_can_be_exported(reg, tmp_path):
    other = dataclasses.replace(load_registration(reg.folder), hub="codex")
    with pytest.raises(ValueError, match="export-images. writes the images alone"):
        export_registered(other, tmp_path / "x")
