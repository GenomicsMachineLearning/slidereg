import importlib.util
import json

import numpy as np
import pytest

needs_explorer = pytest.mark.skipif(
    not all(importlib.util.find_spec(m) for m in ("spatialdata", "anndata", "sopa")),
    reason="needs the 'explorer' extra (spatialdata, anndata, sopa)")

CELL_IDS = ["aaaaaaaa-1", "aaaaaaab-1", "aaaaaaac-1"]     # valid Xenium Explorer ids (kept as they are)


def _mini_final_zarr(path, rgb=True, target=None, channels=None):
    """A tiny export-final-like SpatialData zarr: target, xenium_dapi_stage2, cell polygons, transcripts, table.

    Like a sample archive, the images sit at an offset (crop) in the target-pixel frame and the elements are in target px
    (``global``) and um (``um``, 0.25 um/px)."""
    import anndata as ad
    import geopandas as gpd
    import pandas as pd
    import spatialdata as sd
    from scipy.sparse import csr_matrix
    from shapely.geometry import box
    from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import Identity, Scale, Sequence, Translation

    px, (y0, x0), (H, W) = 0.25, (100, 200), (300, 500)
    crop = {"global": Translation([x0, y0], axes=("x", "y")),
            "um": Sequence([Translation([x0, y0], axes=("x", "y")), Scale([px, px], axes=("x", "y"))])}
    frame = {"global": Identity(), "um": Scale([px, px], axes=("x", "y"))}
    rng = np.random.default_rng(0)
    if target is not None:
        pass
    elif rgb:
        target = rng.integers(0, 255, (3, H, W), dtype=np.uint8)
        channels = ["R", "G", "B"]
    else:
        target = rng.integers(0, 4000, (2, H, W), dtype=np.uint16)
        channels = ["DAPI", "CD3"]
    dapi = rng.integers(0, 2000, (1, H, W), dtype=np.uint16)
    boxes = [box(x0 + 20 + 60 * i, y0 + 20, x0 + 60 + 60 * i, y0 + 60) for i in range(3)]
    def polygons():
        return gpd.GeoDataFrame(dict(label_id=[1, 2, 3], cell_id=CELL_IDS), geometry=boxes)

    tx = pd.DataFrame(dict(feature_name=pd.Categorical(["G1", "G2", "NegControlProbe_1", "G1"]),
                           x_final_px=[x0 + 30.0, x0 + 95, x0 + 150, 10.0], y_final_px=[y0 + 30.0, y0 + 40, y0 + 50, 10.0]))
    tx["x_stage2_px"], tx["y_stage2_px"], tx["x"], tx["y"] = tx.x_final_px - 1, tx.y_final_px, tx.x_final_px, tx.y_final_px
    obs = pd.DataFrame(dict(cell_id=CELL_IDS, label_id=[1, 2, 3], qc_contrast_status=["pass", "fail", "pass"],
                            sample_id=["S1"] * 3, region=pd.Categorical(["cell_final"] * 3)), index=CELL_IDS)
    counts = csr_matrix(np.arange(1, 7).reshape(3, 2))
    table = ad.AnnData(X=counts.astype(float), obs=obs, var=pd.DataFrame(index=["G1", "G2"]), layers=dict(counts=counts))
    sdata = sd.SpatialData(
        images=dict(target=Image2DModel.parse(target, dims=("c", "y", "x"), c_coords=channels, transformations=crop,
                                              scale_factors=[2]),
                    xenium_dapi_stage2=Image2DModel.parse(dapi, dims=("c", "y", "x"), c_coords=["DAPI"], transformations=crop,
                                                          scale_factors=[2])),
        shapes=dict(cell_final_polygons=ShapesModel.parse(polygons(), transformations=frame),
                    cell_stage2_polygons=ShapesModel.parse(polygons(), transformations=frame)),
        points=dict(transcripts=PointsModel.parse(tx, coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
                                                  transformations=frame)),
        tables=dict(table=TableModel.parse(table, region="cell_final", region_key="region", instance_key="label_id")))
    sdata.write(str(path))
    (path / "slidereg_final_export.json").write_text(json.dumps(dict(slide="mini", sample_id="S1")))
    return target, dapi


@needs_explorer
def test_he_archive_becomes_an_explorer_folder_with_the_he_on_the_morphology_grid(tmp_path):
    import tifffile

    from slidereg.export.explorer import export_explorer

    target, dapi = _mini_final_zarr(tmp_path / "mini.zarr", rgb=True)
    (tmp_path / "labels.csv").write_text("cell_id,celltype\naaaaaaaa-1,T cell\naaaaaaac-1,B cell\n")
    out = tmp_path / "explorer"
    summary = export_explorer(tmp_path / "mini.zarr", out, annotation=tmp_path / "labels.csv")
    for name in ("experiment.xenium", "morphology.ome.tif", "cells.zarr.zip", "cell_feature_matrix.zarr.zip",
                 "transcripts.zarr.zip", "analysis.zarr.zip", "he_image.ome.tif"):
        assert (out / name).exists(), name
    experiment = json.loads((out / "experiment.xenium").read_text())
    assert experiment["pixel_size"] == 0.25 and experiment["num_cells"] == 3 and experiment["run_name"] == "mini__S1"
    # the H&E is pixel-identical to the target and on the morphology grid; the morphology keeps the uint16 DAPI
    he = tifffile.TiffFile(out / "he_image.ome.tif").series[0]
    morphology = tifffile.TiffFile(out / "morphology.ome.tif").series[0]
    assert he.axes == "YXS" and np.array_equal(he.levels[0].asarray(), np.moveaxis(target, 0, -1))
    assert np.array_equal(np.squeeze(morphology.levels[0].asarray()), dapi[0])
    assert he.levels[0].shape[:2] == morphology.levels[0].shape[-2:]
    # groupings: varying cell-table columns + the annotation (missing cells: "Not annotated")
    assert summary["groupings"] == ["qc_contrast_status", "celltype"] and summary["morphology_channels"] == ["DAPI"]


@needs_explorer
def test_many_transcripts_need_much_memory(tmp_path, monkeypatch, caplog):
    from slidereg.export import explorer

    _mini_final_zarr(tmp_path / "mini.zarr")
    monkeypatch.setattr(explorer, "MANY_TRANSCRIPTS", 3)
    explorer.export_explorer(tmp_path / "mini.zarr", tmp_path / "without", transcripts=False)
    assert "--no-transcripts" not in caplog.text
    explorer.export_explorer(tmp_path / "mini.zarr", tmp_path / "with")
    assert "--no-transcripts" in caplog.text


@needs_explorer
def test_codex_archive_puts_the_codex_channels_into_the_morphology(tmp_path):
    import tifffile

    from slidereg.export.explorer import export_explorer

    target, dapi = _mini_final_zarr(tmp_path / "mini.zarr", rgb=False)
    summary = export_explorer(tmp_path / "mini.zarr", tmp_path / "explorer", cells="stage2", transcripts=False)
    assert summary["morphology_channels"] == ["DAPI", "CODEX DAPI", "CD3"] and summary["he_image"] is None
    morphology = tifffile.TiffFile(tmp_path / "explorer" / "morphology.ome.tif").series[0].levels[0].asarray()
    assert np.array_equal(morphology, np.concatenate([dapi, target]))
    assert not (tmp_path / "explorer" / "he_image.ome.tif").exists()
    assert not (tmp_path / "explorer" / "transcripts.zarr.zip").exists()


@needs_explorer
def test_an_explorer_folder_is_replaced_and_every_channel_is_kept(tmp_path):
    """First an H&E with transcripts, then a float image without: nothing of the first stays. Channels may share a name."""
    import tifffile

    from slidereg.export.explorer import export_explorer

    _mini_final_zarr(tmp_path / "he.zarr")
    out = tmp_path / "explorer"
    export_explorer(tmp_path / "he.zarr", out)
    assert (out / "he_image.ome.tif").exists() and (out / "transcripts.zarr.zip").exists()
    planes = np.random.default_rng(1).random((4, 300, 500), dtype=np.float32)
    planes[3] = -1                                                              # nothing left after background subtraction
    (tmp_path / "exported").mkdir()
    _mini_final_zarr(tmp_path / "exported/mini.zarr", target=planes, channels=["DAPI", "Blank", "Blank", "Blank"])
    summary = export_explorer(tmp_path / "exported", out, transcripts=False)             # the folder of the export is enough
    assert not (out / "he_image.ome.tif").exists() and not (out / "transcripts.zarr.zip").exists()
    assert summary["morphology_channels"] == ["DAPI", "CODEX DAPI", "Blank", "CODEX Blank", "CODEX Blank 2"]
    shown = tifffile.TiffFile(out / "morphology.ome.tif").series[0].levels[0].asarray()
    assert np.abs(shown[1:4] / 65535 - planes[:3] / planes[:3].max((1, 2), keepdims=True)).max() < 1e-4 and not shown[4].any()

    (out / "explorer_export.json").unlink()                                     # a Xenium folder from elsewhere is left alone
    with pytest.raises(ValueError, match="did not write; use a new output folder"):
        export_explorer(tmp_path / "he.zarr", out)
    (tmp_path / "a.csv").write_text("barcode,type\nx,T\n")
    with pytest.raises(ValueError, match="a.csv: expected a column cell_id"):
        export_explorer(tmp_path / "he.zarr", tmp_path / "new", annotation=tmp_path / "a.csv")
    with pytest.raises(ValueError, match="give one archive of export-final"):
        export_explorer(out, tmp_path / "new")
    assert not (tmp_path / "new").exists()


@needs_explorer
def test_mistakes_are_named_and_transcripts_may_be_missing(tmp_path, caplog):
    import spatialdata as sd

    from slidereg.export.explorer import export_explorer

    _mini_final_zarr(tmp_path / "mini.zarr")
    with pytest.raises(ValueError, match="no column sample_idd in the cell table"):
        export_explorer(tmp_path / "mini.zarr", tmp_path / "a", groupings=["sample_id", "sample_idd"])
    (tmp_path / "types.csv").write_text("cell_id,celltype\nslide2_aaaaaaaa-1,T\n")
    with pytest.raises(ValueError, match="none of its cell ids is in the archive"):
        export_explorer(tmp_path / "mini.zarr", tmp_path / "b", annotation=tmp_path / "types.csv")
    export_explorer(tmp_path / "mini.zarr", tmp_path / "b")
    before = {f.name: f.stat().st_mtime_ns for f in (tmp_path / "b").iterdir()}
    with pytest.raises(ValueError, match="none of its cell ids is in the archive"):
        export_explorer(tmp_path / "mini.zarr", tmp_path / "b", annotation=tmp_path / "types.csv")
    assert {f.name: f.stat().st_mtime_ns for f in (tmp_path / "b").iterdir()} == before        # a finished folder is not lost by a mistake
    s = sd.read_zarr(tmp_path / "mini.zarr")
    del s.points["transcripts"]
    s.write(tmp_path / "none.zarr")
    summary = export_explorer(tmp_path / "none.zarr", tmp_path / "c")
    assert "no transcripts of genes" in caplog.text and not summary["transcripts"] and (tmp_path / "c/experiment.xenium").exists()
