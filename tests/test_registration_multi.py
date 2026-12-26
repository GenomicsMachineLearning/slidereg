"""Several images of one tissue registered in one go, compared with the transforms the synthetic slide was drawn with."""
import json
import logging
import shutil

import numpy as np
import pandas as pd
import pytest
import tifffile

from slidereg import load_registration, load_result, register_images, register_nuclei
from slidereg.core.compose import transform_between
from slidereg.qc.verdict import describe, judge, verdict, window_centres
from slidereg.registration import multi
from slidereg.example import write_ome, write_slides


@pytest.fixture(scope="module")
def slide(tmp_path_factory):
    return write_slides(tmp_path_factory.mktemp("slide"), size_um=460.0)


class Calls(list):
    stop_at = None                      # a name: the run is stopped while this image is registered


@pytest.fixture
def known_pairs(slide, monkeypatch):
    """``register_nuclei`` replaced by the known transforms, so that only the bookkeeping around it runs. Returns the calls."""
    calls, truth, px = Calls(), slide["truth"], dict(xenium=0.2125, he=0.25, codex=0.5)

    def fake(fixed, moving, out, samples=None, **options):
        hub, name = ("he" if ".tif" in str(p) and "codex" not in str(p) else "codex" if "codex" in str(p) else "xenium" for p in (fixed, moving))
        calls.append((name, samples, options))
        if name == calls.stop_at:
            raise KeyboardInterrupt
        res = truth[name].result(0.2125, px[name])
        res = res if hub == "xenium" else transform_between(truth[hub].result(0.2125, px[hub]), res)
        res.save(out / "stage2")
        (out / "nucleus_registration.json").write_text("{}")

    monkeypatch.setattr(multi, "register_nuclei", fake)
    return calls


def images(slide, *names):
    all_of_them = dict(xenium=slide["xenium"], he=dict(path=slide["he"], px_um=0.25), codex=slide["codex"])
    return {k: all_of_them[k] for k in names}


def errors(slide, reg, source, target):
    """Distance from the truth at every nucleus (um)."""
    truth = dict(slide["truth"], xenium=lambda x, y: (x, y))
    a, b = (np.column_stack(truth[k](*slide["centres"].T)) for k in (source, target))
    return np.hypot(*(np.column_stack(reg.transform(source, target).to_moving_um(*a.T)) - b).T)


def test_the_fixed_image_is_free_to_choose(slide, known_pairs, tmp_path):
    reg = register_images(images(slide, "he", "codex", "xenium"), "he", tmp_path / "reg", workers=2)
    assert (reg.fixed, reg.hub) == ("he", "xenium") and [c[0] for c in known_pairs] == ["he", "codex"]      # each once, to Xenium
    for source in reg.images:
        for target in reg.images:                                               # any two of them, both ways
            assert errors(slide, reg, source, target).max() < 0.05
    assert sorted(p.name for p in (tmp_path / "reg/transforms").iterdir()) == ["codex", "xenium"]
    assert reg.qc["codex"]["median_um"] < 0.1 and reg.qc["xenium"]["windows_with_shared_signal"] > 100
    assert {q["verdict"] for q in reg.qc.values()} == {"good"}
    assert (tmp_path / "reg/qc/windows_codex.csv").exists() and (tmp_path / "reg/qc/all_images.png").stat().st_size > 50_000

    shutil.move(tmp_path / "reg", tmp_path / "moved")                           # the folder can be moved
    again = load_registration(tmp_path / "moved")
    assert again.fixed == "he" and errors(slide, again, "he", "codex").max() < 0.05
    with pytest.raises(ValueError, match="no image named 'mif'"):
        again.transform("he", "mif")


def test_an_area_that_the_scanner_left_black_is_no_tissue(slide, known_pairs, tmp_path):
    rgb, edge = tifffile.imread(slide["he"]), 160                               # 40 um along the border, a third of the image
    rgb[:edge], rgb[-edge:], rgb[:, :edge], rgb[:, -edge:] = 0, 0, 0, 0
    tifffile.imwrite(tmp_path / "he.tif", rgb, photometric="rgb", tile=(256, 256))
    reg = register_images({"he": dict(path=tmp_path / "he.tif", px_um=0.25), "xenium": slide["xenium"]}, "he", tmp_path / "reg", workers=2)
    assert reg.qc["xenium"]["verdict"] == "good" and reg.qc["xenium"]["windows_with_shared_signal"] > 100


def test_an_image_can_be_added_and_the_fixed_one_changed(slide, known_pairs, tmp_path):
    out = tmp_path / "reg"
    register_images(images(slide, "xenium", "he"), "xenium", out, workers=2)
    reg = register_images(images(slide, "codex"), "xenium", out, workers=2)                    # the new one is enough
    assert [c[0] for c in known_pairs] == ["he", "codex"] and list(reg.images) == ["xenium", "he", "codex"]
    assert set(reg.qc) == {"he", "codex"}
    reg = register_images({}, "codex", out, workers=2)
    assert len(known_pairs) == 2 and reg.fixed == "codex" and set(reg.qc) == {"xenium", "he"}  # nothing registered again
    assert sorted(p.name for p in (out / "transforms").iterdir()) == ["he", "xenium"]
    assert sorted(p.stem for p in (out / "qc").glob("windows_*.csv")) == ["windows_he", "windows_xenium"]
    assert errors(slide, reg, "codex", "he").max() < 0.05

    shutil.rmtree(out / "pairs/he")                                             # to take an image out: delete it, do not name it
    assert list(register_images({}, "codex", out, workers=2).images) == ["xenium", "codex"] and len(known_pairs) == 2


def test_a_folder_never_mixes_two_registrations(slide, known_pairs, tmp_path, monkeypatch):
    """Another file, other settings, polygons or nuclei for an image that is registered already: an error that says so."""
    out, other = tmp_path / "reg", tmp_path / "he.tif"
    he = dict(path=slide["he"], px_um=0.25)
    other.write_bytes(slide["he"].read_bytes() + b" ")
    known_pairs.stop_at = "codex"
    with pytest.raises(KeyboardInterrupt):                                      # stopped after the H&E was registered from a wrong file
        register_images(dict(images(slide, "xenium", "he", "codex"), he=dict(he, path=other)), "xenium", out, workers=2)
    known_pairs.stop_at = None
    with pytest.raises(ValueError, match="he, made from another file. Use a new output folder, or delete .*pairs/he to register"):
        register_images(images(slide, "xenium", "he", "codex"), "xenium", out, workers=2)
    shutil.rmtree(out / "pairs/he")
    register_images(images(slide, "xenium", "he", "codex"), "xenium", out, workers=2)
    assert [c[0] for c in known_pairs] == ["he", "codex", "he", "codex"]
    (tmp_path / "s.geojson").write_text(json.dumps(squares(1)))
    for change, words in (
            (dict(images=dict(he=dict(he, path=other))), "he, made from another file"),
            (dict(images=dict(he=dict(he, px_um=0.5))), "he, made with px_um 0.25 .now 0.5"),
            (dict(images=dict(he=dict(he, ncc_floor=0.4))), "he, made with ncc_floor 0.5 .now 0.4"),
            (dict(samples=tmp_path / "s.geojson"), "he, made without sample polygons; codex, made without")):
        with pytest.raises(ValueError, match=words):
            register_images(**dict(dict(images={}, fixed="xenium", out_dir=out), **change))
    with pytest.raises(ValueError, match="ncc_floor: no setting of the codex recipe"):
        register_images(dict(codex=dict(path=slide["codex"], ncc_floor=0.4)), "xenium", out)

    (tmp_path / "link").symlink_to(slide["he"].parent)                          # the same images, said in another way
    monkeypatch.chdir(tmp_path)
    same = dict(xenium=dict(path="link/xenium", kind="xenium"), he=dict(path=f"../{tmp_path.name}/link/he.tif", kind="tiff"),
                codex=dict(path=slide["codex"], channel=0, px_um=0.5))
    assert load_registration(out).images["codex"].channel == "DAPI" and len(register_images(same, "xenium", out, workers=2).qc) == 2
    assert len(known_pairs) == 4


def test_a_stopped_run_is_not_taken_for_a_finished_one(slide, known_pairs, tmp_path, monkeypatch):
    out, check = tmp_path / "reg", multi._check
    register_images(images(slide, "xenium", "he", "codex"), "xenium", out, workers=2)

    def stop_at_codex(reg, name, *args):
        if name == "codex":
            raise KeyboardInterrupt
        return check(reg, name, *args)

    monkeypatch.setattr(multi, "_check", stop_at_codex)
    with pytest.raises(KeyboardInterrupt):                                      # the change to another fixed image is stopped half way
        register_images({}, "he", out, workers=2)
    with pytest.raises(ValueError, match="not finished, codex missing"):
        load_registration(out)
    monkeypatch.setattr(multi, "_check", check)
    reg = register_images({}, "he", out, workers=2)
    assert {k: v["verdict"] for k, v in reg.qc.items()} == dict(xenium="good", codex="good") and len(known_pairs) == 2
    assert errors(slide, load_registration(out), "he", "codex").max() < 0.05

    shutil.rmtree(out / "pairs/he")                                             # the fixed image registered again: every
    checked = []                                                                # transform that rests on it is made again, too
    monkeypatch.setattr(multi, "_check", lambda reg, name, *a: checked.append(name) or check(reg, name, *a))
    register_images(images(slide, "he"), "he", out, workers=2)
    assert len(known_pairs) == 3 and checked == ["xenium", "codex"]


def test_without_a_xenium_run_the_first_fixed_image_stays_the_hub(slide, known_pairs, tmp_path, monkeypatch):
    nuclei = tmp_path / "nuclei"
    nuclei.mkdir()
    b = pd.read_parquet(slide["xenium"] / "nucleus_boundaries.parquet")         # in the frame of the CODEX image
    b["vertex_x"], b["vertex_y"] = slide["truth"]["codex"](b.vertex_x.values, b.vertex_y.values)
    b.to_parquet(nuclei / "nucleus_boundaries.parquet")
    monkeypatch.chdir(tmp_path)
    register_images(images(slide, "codex", "he"), "codex", "reg", nuclei="nuclei", workers=2)           # relative paths
    reg = register_images({}, "he", "reg", workers=2)
    assert (reg.hub, reg.fixed, reg.nuclei) == ("codex", "he", str(tmp_path / "reg/nuclei")) and len(known_pairs) == 1
    assert errors(slide, reg, "he", "codex").max() < 0.05
    b.iloc[:-50].to_parquet(nuclei / "nucleus_boundaries.parquet")
    with pytest.raises(ValueError, match="other nuclei"):
        register_images({}, "he", "reg", nuclei="nuclei")
    with pytest.raises(ValueError, match="he, matched to the nuclei of another image"):
        register_images(images(slide, "xenium"), "he", "reg")


def test_a_xenium_run_without_nucleus_outlines(slide, known_pairs, tmp_path):
    """They can be given, as for any other image."""
    run = tmp_path / "xenium"
    shutil.copytree(slide["xenium"], run, ignore=shutil.ignore_patterns("nucleus_boundaries.parquet"))
    reg = register_images(dict(xenium=run, codex=slide["codex"]), "xenium", tmp_path / "reg", nuclei=slide["xenium"], workers=2)
    assert reg.nuclei == str(tmp_path / "reg/nuclei") and reg.qc["codex"]["verdict"] == "good"


def squares(n):
    """GeoJSON with ``n`` neighbouring polygons named 001, 002 ..."""
    box = lambda a: [[[a, 0], [a + 1000, 0], [a + 1000, 2000], [a, 2000], [a, 0]]]
    return dict(type="FeatureCollection", features=[dict(type="Feature", properties=dict(name=f"{k + 1:03d}"), geometry=dict(
        type="Polygon", coordinates=box(1000 * k))) for k in range(n)])


def test_samples_and_settings_reach_the_registration(slide, known_pairs, tmp_path):
    (tmp_path / "s.geojson").write_text(json.dumps(squares(2)))
    (tmp_path / "m.csv").write_text("piece,sample_id\n001,A\n002,B\n")
    reg = register_images(dict(images(slide, "xenium"), he=dict(path=slide["he"], px_um=0.25, ncc_floor=0.4)), "xenium", tmp_path / "reg",
                          samples=tmp_path / "s.geojson", mapping=tmp_path / "m.csv", workers=2)
    _, samples, options = known_pairs[0]
    assert options["ncc_floor"] == 0.4 and options["in_px_um"] == 0.2125 and options["fixed_channel"] == "DAPI"
    names = [f["properties"]["name"] for f in json.loads(open(samples).read())["features"]]
    assert str(samples) == reg.samples == str(tmp_path / "reg/samples.geojson") and names == ["A", "B"]
    assert load_registration(tmp_path / "reg").samples == reg.samples

    (tmp_path / "m.csv").write_text("piece,sample_id\n001,A\n002,C\n")         # other ids for the same polygons: nothing to register
    register_images({}, "xenium", tmp_path / "reg", samples=tmp_path / "s.geojson", mapping=tmp_path / "m.csv", workers=2)
    assert [f["properties"]["name"] for f in json.loads(open(samples).read())["features"]] == ["A", "C"] and len(known_pairs) == 1


def test_a_wrong_registration_is_called_failed(slide, tmp_path, monkeypatch, caplog):
    """The H&E is placed 40 um too far to the right; the CODEX image is right."""
    def fake(fixed, moving, out, samples=None, **options):
        name = {str(slide["he"]): "he", str(slide["codex"]): "codex"}[str(moving)]
        r = slide["truth"][name].result(0.2125, 0.25 if name == "he" else 0.5)
        if name == "he":
            r.field.dx = r.field.dx + 40.0
        r.save(out / "stage2")

    monkeypatch.setattr(multi, "register_nuclei", fake)
    reg = register_images(images(slide, "xenium", "he", "codex"), "xenium", tmp_path / "reg", workers=2)
    assert (reg.qc["he"]["verdict"], reg.qc["codex"]["verdict"]) == ("failed", "good")
    assert "before you go on: he (failed)" in caplog.text


def test_a_part_that_lies_wrong_is_not_called_good(slide, tmp_path, monkeypatch, caplog):
    """The right edge of the tissue is 60 um off in the CODEX image, as when a piece of tissue moved on its own."""
    def fake(fixed, moving, out, samples=None, **options):
        r = slide["truth"]["codex"].result(0.2125, 0.5)
        x = r.field.origin_um[0] + np.arange(r.field.dx.shape[1]) * r.field.spacing_um
        r.field.dx = r.field.dx - 60.0 * (x > 335)
        r.save(out / "stage2")

    monkeypatch.setattr(multi, "register_nuclei", fake)
    qc = register_images(images(slide, "xenium", "codex"), "xenium", tmp_path / "reg", workers=2).qc["codex"]
    assert qc["verdict"] == "check" and qc["median_um"] < 0.1 and qc["look_at_um"][0] > 310
    assert f"most windows do not fit around x {qc['look_at_um'][0]}" in caplog.text
    assert (tmp_path / "reg/qc/window_map.png").stat().st_size > 20_000


def test_the_windows_are_spread_over_the_area_with_nuclei():
    """A dense half (one nucleus per 25 um2), a loose half (one per 400 um2) and two nuclei far away from all others."""
    rng = np.random.default_rng(0)
    dense, loose = rng.uniform((0, 0), (1000, 1000), (40_000, 2)), rng.uniform((1000, 0), (2000, 1000), (2500, 2))
    x, y = window_centres(np.vstack([dense, loose, [[5000, 5000], [5010, 5010]]])).T
    assert len(x) == 800 and x.max() < 2000 and abs(np.mean(x < 1000) - 0.5) < 0.05
    assert len(window_centres(rng.uniform(0, 20_000, (2_000_000, 2)))) == pytest.approx(8 * 400, rel=0.02)     # 400 mm2
    assert len(window_centres(np.array([[5000.0, 5000.0]]))) == len(window_centres(np.empty((0, 2)))) == 0


def windows(share_same=1.0, shift=0.05, tail=0.0, lost=0):
    """400 made-up windows on a 20 x 20 grid: ``share_same`` show the same nuclei, ``tail`` of these are 6 um off, and the first
    ``lost`` columns do not fit at all."""
    x, y = (a.ravel() * 100.0 for a in np.meshgrid(np.arange(20), np.arange(20)))
    order = np.random.default_rng(0).permutation(400)
    d = pd.DataFrame(dict(x_um=x, y_um=y, shift_um=np.where(order < tail * 400, 6.0, shift), ncc=0.9, ncc_aligned=0.9))
    d.loc[(order >= share_same * 400) | (x < lost * 100), "ncc_aligned"] = 0.1
    return judge(d)


@pytest.mark.parametrize("table, expected", [
    (dict(), "good"), (dict(shift=0.8), "check"), (dict(share_same=0.4), "check"), (dict(tail=0.12), "check"), (dict(lost=1), "check"),
    (dict(shift=5.0), "failed"), (dict(share_same=0.1), "failed")])
def test_verdict(table, expected):
    assert verdict(windows(**table))["verdict"] == expected


def test_no_window_at_all_is_a_failure():
    nothing = verdict(windows().head(0))
    assert nothing["verdict"] == "failed" and "no window" in describe(nothing)


def test_mistakes_are_found_before_anything_runs(slide, known_pairs, tmp_path):
    good, out = images(slide, "xenium", "he"), tmp_path / "reg"
    for wrong, fixed, error, words in (
            (dict(xenium=slide["xenium"]), "xenium", ValueError, "at least two images"),
            (good, "codex", ValueError, "none of the images"),
            (dict(good, **{"my scan": slide["codex"]}), "xenium", ValueError, "use letters, digits"),
            (dict(good, HE=slide["codex"]), "xenium", ValueError, "'he' and 'HE'; the names must differ in more"),
            (dict(good, target=slide["codex"]), "xenium", ValueError, "'target' cannot name an image"),
            (dict(run=slide["xenium"], xenium=slide["codex"]), "run", ValueError, "'xenium' cannot name an image"),
            (dict(good, codex=dict(path=slide["codex"], affine_dir=tmp_path)), "xenium", FileNotFoundError, "image codex: .* holds no transform"),
            (dict(good, codex=dict(path=slide["codex"], px_um="0,5")), "xenium", ValueError, "a number of um above 0, got '0,5'"),
            (dict(good, codex=dict(path=slide["codex"], px_um=0)), "xenium", ValueError, "a number of um above 0, got 0"),
            (dict(good, codex=tmp_path / "missing.qptiff"), "xenium", FileNotFoundError, "does not exist"),
            (dict(good, codex=dict(path=slide["codex"], pixel=0.5)), "xenium", ValueError, "unknown settings .'pixel'"),
            (dict(good, codex=dict(path=slide["codex"], channel="DAPI-01")), "xenium", ValueError, "codex.ome.tif: channel 'DAPI-01' not found"),
            (dict(good, he=slide["he"]), "xenium", ValueError, "pixel size not found")):
        with pytest.raises(error, match=words):
            register_images(wrong, fixed, out)
    with pytest.raises(ValueError, match="without a Xenium run"):
        register_images(good, "he", out, nuclei=tmp_path)
    with pytest.raises(FileNotFoundError, match="no nucleus_boundaries.parquet"):
        register_images(images(slide, "codex", "he"), "he", out, nuclei=tmp_path)
    (tmp_path / "text.geojson").write_text("no polygons")
    (tmp_path / "slash.geojson").write_text(json.dumps(squares(1)).replace("001", "a/b"))
    for file, error, words in (("missing", FileNotFoundError, "missing.geojson"), ("text", ValueError, "text.geojson is no GeoJSON"),
                               ("slash", ValueError, "sample name 'a/b'")):
        with pytest.raises(error, match=words):
            register_images(good, "he", out, samples=tmp_path / f"{file}.geojson")
    for folder in ("nuclei", "transforms", "qc"):                               # a folder of the user, not one of slidereg
        mine = tmp_path / f"project_{folder}" / folder / "mine.csv"
        mine.parent.mkdir(parents=True)
        mine.write_text("keep")
        with pytest.raises(ValueError, match=f"is in use for something else, it holds {folder}/: give the registration a folder of its own"):
            register_images(good, "he", mine.parent.parent)
        assert mine.read_text() == "keep"
    with pytest.raises(ValueError, match="it holds a Xenium run"):
        register_images(good, "he", slide["xenium"])
    assert not known_pairs and not (out / "registration.json").exists()


def test_files_of_the_user_in_a_registration_stay(slide, known_pairs, tmp_path):
    out = tmp_path / "reg"
    register_images(images(slide, "xenium", "he", "codex"), "xenium", out, workers=2)
    mine = [out / "transforms/.DS_Store", out / "transforms/notes/a.txt", out / "qc/windows_mine.csv"]
    for f in mine:
        f.parent.mkdir(exist_ok=True)
        f.write_text("keep")
    register_images({}, "he", out, workers=2)
    assert all(f.read_text() == "keep" for f in mine)
    assert not (out / "transforms/he").exists() and not (out / "qc/windows_he.csv").exists() and (out / "qc/windows_xenium.csv").exists()


def test_config_file(slide, known_pairs, tmp_path):
    from slidereg.cli import main

    (tmp_path / "slide.yaml").write_text(f"""
images:
  xenium: {slide["xenium"]}
  he: {{path: {slide["he"]}, px_um: 0.25}}
fixed: xenium
out: result                     # next to this file
""")
    main(["register", "--config", str(tmp_path / "slide.yaml"), "--image", f"codex={slide['codex']}", "--fixed", "he", "--workers", "2"])
    reg = load_registration(tmp_path / "result")
    assert reg.fixed == "he" and list(reg.images) == ["xenium", "he", "codex"]
    for text, words in (("imges: {}", "unknown settings .'imges'"), ("images: [a.tif, b.tif]", "wrong.yaml: under images, give every image a name"),
                        ("images: {1: a.tif}", "wrong.yaml: under images"), ("images: {\ta", "wrong.yaml is no YAML file")):
        (tmp_path / "wrong.yaml").write_text(text)
        with pytest.raises(ValueError, match=words):
            main(["register", "--config", str(tmp_path / "wrong.yaml")])
    with pytest.raises(ValueError, match="--px-um codex=half: this takes a number"):
        main(["register", "--image", f"codex={slide['codex']}", "--px-um", "codex=half"])
    with pytest.raises(ValueError, match="--fixed and --out missing"):
        main(["register", "--image", "a=b"])


@pytest.mark.slow
def test_three_images_from_the_command_line(slide, tmp_path):
    """The real thing: both recipes, then H&E -> CODEX by way of the Xenium run."""
    from slidereg.cli import main

    main(["register", "--image", f"xenium={slide['xenium']}", f"he={slide['he']}", f"codex={slide['codex']}", "--px-um", "he=0.25",
          "--fixed", "he", "--out", str(tmp_path / "reg"), "--workers", "2"])
    reg = load_registration(tmp_path / "reg")
    for target in ("xenium", "codex"):
        e = errors(slide, reg, "he", target)
        assert np.median(e) < 0.1 and np.percentile(e, 99) < 0.5


@pytest.mark.slow
@pytest.mark.parametrize("name", ["codex", "he"])
def test_a_used_folder_gives_no_result_of_another_image(slide, tmp_path, caplog, name):
    """register-nuclei twice into one folder: the finished steps serve the same image again, never another one."""
    caplog.set_level(logging.INFO)
    px, out = dict(he=0.25, codex=0.5)[name], tmp_path / "out"
    image = tifffile.imread(slide[name])
    mirrored = tmp_path / "mirrored.tif"
    if name == "he":
        tifffile.imwrite(mirrored, image[:, ::-1], photometric="rgb")
    else:
        write_ome(mirrored, image[:, :, ::-1].copy(), ["DAPI", "CD3"], px)
    x, y = slide["truth"][name](*slide["centres"].T)
    width = image.shape[2 if name == "codex" else 1] * px

    def error(moving, x):
        caplog.clear()
        register_nuclei(slide["xenium"], moving, out, moving_pixel_size_um=px, workers=2)
        u, v = load_result(out / "stage2").to_moving_um(*slide["centres"].T)
        return np.hypot(u - x, v - y).max()

    assert error(slide[name], x) < 0.6 and " again" not in caplog.text
    assert error(slide[name], x) < 0.6 and "using the affine step" in caplog.text and "using the finished stage" in caplog.text
    assert error(mirrored, width - x) < 0.6 and " again" not in caplog.text


@pytest.mark.slow
def test_tissue_that_is_not_in_the_middle_of_its_image(slide, tmp_path, caplog):
    """All of the tissue with 200 um of empty glass on two sides: the image centres are far apart."""
    margin = 400
    whole = tifffile.imread(slide["codex"])
    image = np.random.default_rng(0).normal(300, 20, (2, whole.shape[1] + margin, whole.shape[2] + margin)).astype(np.uint16)
    image[:, margin:, margin:] = whole
    write_ome(tmp_path / "wide.ome.tif", image, ["DAPI", "CD3"], 0.5)
    reg = register_images(dict(xenium=slide["xenium"], codex=tmp_path / "wide.ome.tif"), "xenium", tmp_path / "reg", workers=2)
    x, y = slide["truth"]["codex"](*slide["centres"].T)
    u, v = reg.transform("xenium", "codex").to_moving_um(*slide["centres"].T)
    assert np.hypot(u - x - margin / 2, v - y - margin / 2).max() < 0.5 and reg.qc["codex"]["verdict"] == "good"
    assert "starting again from the position of the tissue" in caplog.text


@pytest.mark.slow
def test_without_a_xenium_run_the_nuclei_are_segmented(slide, tmp_path):
    reg = register_images(images(slide, "codex", "he"), "codex", tmp_path / "reg", workers=2)
    assert reg.hub == "codex" and (tmp_path / "reg/nuclei/nucleus_boundaries.parquet").exists()
    e = errors(slide, reg, "codex", "he")
    assert np.median(e) < 0.1 and np.percentile(e, 99) < 0.5


@pytest.mark.slow
def test_an_image_of_only_a_part_of_the_tissue(slide, tmp_path):
    """The right half of the CODEX image: every nucleus that it shows gets its place."""
    whole = tifffile.imread(slide["codex"])
    left = int(whole.shape[2] * 0.45)
    write_ome(tmp_path / "part.ome.tif", whole[:, :, left:].copy(), ["DAPI", "CD3"], 0.5)
    reg = register_images(dict(xenium=slide["xenium"], part=tmp_path / "part.ome.tif"), "xenium", tmp_path / "reg", workers=2)
    x, y = slide["truth"]["codex"](*slide["centres"].T)
    u, v = reg.transform("xenium", "part").to_moving_um(*slide["centres"].T)
    shown = x > left * 0.5 + 5
    assert np.hypot(u - (x - left * 0.5), v - y)[shown].max() < 0.5
    assert reg.qc["part"]["verdict"] == "good" and 0.2 < reg.qc["part"]["tissue_outside"] < 0.6


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["codex", "he"])
def test_an_image_that_shows_nothing_of_the_tissue_is_a_failure(slide, tmp_path, kind):
    """Noise instead of tissue: a clear verdict, not a crash and not a registration."""
    rng = np.random.default_rng(0)
    if kind == "codex":
        image = tmp_path / "empty.ome.tif"
        write_ome(image, rng.normal(300, 20, (1, 920, 920)).astype(np.uint16), ["DAPI"], 0.5)
    else:
        image = dict(path=tmp_path / "empty.tif", px_um=0.5)
        tifffile.imwrite(image["path"], rng.normal(242, 3, (920, 920, 3)).clip(0, 255).astype(np.uint8), photometric="rgb")
    reg = register_images(dict(xenium=slide["xenium"], empty=image), "xenium", tmp_path / "reg", workers=2)
    assert reg.qc["empty"]["verdict"] == "failed"
