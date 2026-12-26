"""Mapping file: template, AI readers (a stand-in for the claude program), combination, checks and use on the polygons."""
import csv
import json
import os
import sys

import numpy as np
import pytest

pytest.importorskip("rasterio")

import tifffile                                                                   # noqa: E402
from shapely.geometry import box, mapping as geo                                  # noqa: E402

from slidereg import apply_mapping, map_tissues                                   # noqa: E402
from slidereg.core.polygons import sample_polygons, single_polygons                         # noqa: E402
from slidereg.tissue.mapping import read_mapping                                  # noqa: E402
from slidereg.tissue.readers import combine                                       # noqa: E402

BOXES = {"001": (100, 100, 900, 500), "002": (1000, 100, 1500, 700), "003": (100, 800, 700, 1500)}


@pytest.fixture
def slide(tmp_path):
    from PIL import Image

    a = np.full((1600, 1600), 20, np.uint16)
    feats = []
    for k, (x0, y0, x1, y1) in BOXES.items():
        a[y0:y1, x0:x1] = 600
        feats.append({"type": "Feature", "id": k, "geometry": geo(box(x0, y0, x1, y1)), "properties": {
            "objectType": "annotation", "name": k, "classification": {"name": k}, "review": False}})
    tifffile.imwrite(tmp_path / "m.tif", a, resolution=(1e4, 1e4), resolutionunit="CENTIMETER")
    (tmp_path / "t.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    Image.new("RGB", (300, 400), "white").save(tmp_path / "drawing.png")
    return tmp_path


def _rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _save(path, rows, delimiter=","):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter=delimiter)
        w.writeheader()
        w.writerows(rows)
    return path


def _answer(ids, **over):
    """A reader's JSON: ids by piece; over = {piece: fields that differ from a sure answer}."""
    return dict(boxes_without_piece=[], comments="", pieces=[dict(dict(
        piece=k, sample_id=v, match_confidence="high", reading_confidence="high", alternatives=[], note=""), **over.get(k, {}))
        for k, v in ids.items()])


FAKE = '''#!%s
import json, os, sys
from pathlib import Path
here = Path(__file__).parent
assert "PROMPT.md" in os.listdir(".") and "--restricted" in sys.argv and "--safe-mode" in sys.argv
assert sys.argv[sys.argv.index("--tools") + 1] == "Read" and "CLAUDECODE" not in os.environ
assert "001 to 003" in sys.stdin.read() and not any("." not in f for f in os.listdir("."))
for i in range(9):                                    # the i-th call takes the i-th answer
    try:
        os.close(os.open(here / f"call{i}", os.O_CREAT | os.O_EXCL)); break
    except FileExistsError:
        pass
a = json.loads((here / "answers.json").read_text())[i]
print(json.dumps(dict(is_error=a is None, result="busy", structured_output=a)))
'''


@pytest.fixture
def claude(tmp_path, monkeypatch):
    d = tmp_path / "bin"
    d.mkdir()
    (d / "claude").write_text(FAKE % sys.executable)
    (d / "claude").chmod(0o755)
    monkeypatch.setenv("PATH", f"{d}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("CLAUDECODE", "1")
    return lambda answers: (d / "answers.json").write_text(json.dumps(answers))


def test_template_without_a_drawing(slide):
    s = map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map")
    rows = _rows(s["mapping"])
    assert [r["piece"] for r in rows] == list(BOXES) and s["without_id"] == list(BOXES) and s["to_check"] == []
    assert (slide / "map" / "mapping_review.png").exists() and not (slide / "map" / "input").exists()
    with pytest.raises(ValueError, match="no sample ids"):
        read_mapping(s["mapping"], slide / "t.geojson")
    for r, v in zip(rows, ("008", "13.10", "")):
        r["sample_id"] = v
    _save(s["mapping"], rows)
    fc = apply_mapping(slide / "t.geojson", s["mapping"], slide / "named.geojson")
    assert json.loads((slide / "named.geojson").read_text()) == fc
    assert [(f["properties"]["name"], f["properties"]["classification"]["name"], f["properties"]["piece"])
            for f in fc["features"]] == [("008", "008", "001"), ("13.10", "13.10", "002")]


def test_readers_propose_and_a_person_verifies(slide, claude):
    ids = {"001": "A1", "002": "B7", "003": "C3"}
    claude([_answer(ids), _answer(ids, **{"002": dict(sample_id="B1", alternatives=["B7"])}),
            _answer(ids, **{"003": dict(reading_confidence="medium")})])
    kw = dict(drawing=slide / "drawing.png", workers=2)
    s = map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)
    rows = _rows(s["mapping"])
    assert [(r["sample_id"], r["check"], r["votes"]) for r in rows] == [("A1", "ok", "3/3"), ("B7", "check", "2/3"),
                                                                        ("C3", "look", "3/3")]
    assert rows[1]["other_readings"] == "B1" and s["to_check"] == ["002"]
    with pytest.raises(ValueError, match="not verified: 002"):
        read_mapping(s["mapping"], slide / "t.geojson")
    assert read_mapping(s["mapping"], slide / "t.geojson", allow_unverified=True)["002"] == "B7"
    rows[1].update(sample_id="B1", verified="y")
    _save(s["mapping"], rows)
    before = (slide / "map" / "mapping.csv").read_bytes()
    assert map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)["to_check"] == []
    assert (slide / "map" / "mapping.csv").read_bytes() == before              # a corrected file is never overwritten
    assert read_mapping(s["mapping"], slide / "t.geojson") == {"001": "A1", "002": "B1", "003": "C3"}
    (slide / "drawing.png").write_bytes((slide / "m.tif").read_bytes())
    with pytest.raises(ValueError, match="another GeoJSON or drawing"):
        map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)


def test_only_a_failed_reader_is_repeated(slide, claude):
    ids = {"001": "A1", "002": "B7", "003": "C3"}
    claude([_answer(ids), None, _answer(ids)])
    args, kw = (slide / "t.geojson", slide / "m.tif", slide / "map"), dict(drawing=slide / "drawing.png", readers=2)
    with pytest.raises(RuntimeError, match="busy"):
        map_tissues(*args, **kw)
    assert len(list((slide / "map" / "readings").iterdir())) == 1 and not (slide / "map" / "mapping.csv").exists()
    assert map_tissues(*args, **kw)["to_check"] == [] and (slide / "bin" / "call2").exists()
    assert not (slide / "bin" / "call3").exists()


def test_answers_of_another_ai(slide):
    kw = dict(drawing=slide / "drawing.png", run=False)
    s = map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)
    assert "mapping" not in s and "001 to 003" in (slide / "map" / "input" / "PROMPT.md").read_text()
    f = slide / "map" / "readings" / "x.json"
    f.write_text(json.dumps(_answer({"001": "A1", "009": "B7"})))
    with pytest.raises(ValueError, match="009"):
        map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)
    f.write_text(json.dumps(_answer({"1": "A1", "002": None})))                # 003 not answered, 002 without a box
    s = map_tissues(slide / "t.geojson", slide / "m.tif", slide / "map", **kw)
    assert s["to_check"] == s["without_id"] == ["002", "003"]


def test_levels_and_the_list_of_known_ids():
    piece = {k: [box(*b)] for k, b in BOXES.items()}
    sure = lambda i, alt=(), read="high", match="high": dict(sample_id=i, match=match, reading=read, alternatives=list(alt), note="")
    get = lambda *r, known=None: [(m["sample_id"], m["check"]) for m in combine([dict(zip(piece, x)) for x in r], piece, known)]
    assert get([sure("1"), sure("2", read="low"), sure("3", match="medium")]) == [("1", "ok"), ("2", "check"), ("3", "check")]
    assert get([sure("1"), sure("1"), sure("3")]) == [("1", "check"), ("1", "check"), ("3", "ok")]      # id used twice
    # all readers agree on 379, which is not on the list; its only other reading that is, is proposed, to be checked
    assert get([sure("379", ["378", "329"]), sure("2"), sure("9")], known={"378", "2", "3"}) == [
        ("378", "check"), ("2", "ok"), ("9", "check")]
    # 329 is on the list as well, but another piece has it
    assert get([sure("379", ["378", "329"]), sure("329"), sure("3")], known={"378", "329", "3"})[0] == ("378", "check")
    assert get([sure("379", ["378", "329"]), sure("2"), sure("3")], known={"378", "329", "2", "3"})[0] == ("379", "check")


def test_mapping_files_that_are_refused(slide, caplog):
    g, m = slide / "t.geojson", slide / "m.csv"
    good = [dict(piece=k, sample_id=f"S{i}", x_px=(b[0] + b[2]) // 2, y_px=(b[1] + b[3]) // 2) for i, (k, b) in
            enumerate(BOXES.items())]
    assert read_mapping(_save(m, good, ";"), g)["003"] == "S2"
    m.write_text("\ufeffpiece\tsample_id\n1\tx\n2\ty\n3\t\n", encoding="utf-8")                       # Excel, by hand
    assert read_mapping(m, g) == {"001": "x", "002": "y", "003": ""} and "leading zeros" in caplog.text
    with pytest.raises(ValueError, match="leading zeros"):
        read_mapping(_save(m, [dict(r, piece=r["piece"].lstrip("0"), check="ok") for r in good]), g)
    with pytest.raises(ValueError, match="no row for piece 003"):
        read_mapping(_save(m, good[:2]), g)
    with pytest.raises(ValueError, match="no such piece"):
        read_mapping(_save(m, [*good, dict(good[0], piece="004")]), g)
    with pytest.raises(ValueError, match="more than one row"):
        read_mapping(_save(m, [*good, good[0]]), g)
    with pytest.raises(ValueError, match="files are named after it"):
        read_mapping(_save(m, [dict(good[0], sample_id="a/b"), *good[1:]]), g)
    with pytest.raises(ValueError, match="another version"):                      # pieces were numbered again since
        read_mapping(_save(m, [dict(r, piece=k) for r, k in zip(good, ("002", "001", "003"))]), g)
    m.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError, match="columns piece and sample_id"):
        read_mapping(m, g)


def test_one_sample_with_several_pieces(slide):
    m = _save(slide / "m.csv", [dict(piece="001", sample_id="S"), dict(piece="002", sample_id="T"), dict(piece="003", sample_id="S")])
    fc = apply_mapping(slide / "t.geojson", m)
    s = sample_polygons(fc, 1.0)
    assert list(s) == ["S", "T"] and s["S"].area == sum(box(*BOXES[k]).area for k in ("001", "003"))
    assert sorted(single_polygons(fc, 1.0)) == ["S_part1", "S_part2", "T"]


def test_cli(slide, capsys):
    from slidereg.cli import main

    main(["map-tissues", str(slide / "t.geojson"), "--tiff", str(slide / "m.tif"), "--out", str(slide / "map"), "--workers", "2"])
    assert json.loads(capsys.readouterr().out)["pieces"] == 3
    main(["edit-tissues", str(slide / "t.geojson"), "--merge", "001,002", "--tiff", str(slide / "m.tif"),
          "--figure", str(slide / "e.png"), "--workers", "2"])
    assert (slide / "e.png").exists() and (slide / "t_edited.geojson").exists()


def test_registration_and_qc_get_the_named_polygons(slide, monkeypatch):
    from helpers import export_fixture

    from slidereg.cli import main
    from slidereg.qc import figures
    from slidereg.registration import samples

    class Stop(Exception):
        pass

    def stop(*a, **k):
        raise Stop(a)

    m = _save(slide / "m.csv", [dict(piece=k, sample_id=f"S{k}", check="check" if k == "002" else "ok", verified="") for k in BOXES])
    (slide / "run").mkdir()
    x, he, _ = export_fixture(slide / "run")
    (x / "cell_boundaries.parquet").rename(x / "nucleus_boundaries.parquet")
    images = ["--fixed", str(x), "--moving", str(he), "--moving-px-um", "0.25"]
    mapped = ["--geojson", str(slide / "t.geojson"), "--mapping", str(m), "--in-px-um", "1"]
    reg = ["register-nuclei", *images, *mapped, "--modality", "he", "--workers", "2", "--out"]
    monkeypatch.setattr(samples, "register_pair_samples", stop)
    with pytest.raises(ValueError, match="not verified: 002"):
        main([*reg, str(slide / "reg")])
    with pytest.raises(Stop) as e:
        main([*reg, str(slide / "reg"), "--allow-unverified"])
    assert list(sample_polygons(e.value.args[0][1])) == list(sample_polygons(slide / "reg" / "samples.geojson")) == ["S001", "S002", "S003"]
    monkeypatch.setattr(figures, "run_fine_qc", stop)
    qc = [*mapped, "--transform", str(slide / "run/reg"), "--allow-unverified", "--out-dir", str(slide / "qc")]
    with pytest.raises(Stop):
        main(["qc-images", *images, *qc])
    with pytest.raises(ValueError, match="does not belong to .*he.tif: it was made for an image of 750 x 1100 pixels of 0.25 um, this one has"):
        main(["qc-images", *images[:-1], "0.5", *qc])
    assert (slide / "qc" / "samples.geojson").read_text() == (slide / "reg" / "samples.geojson").read_text()
