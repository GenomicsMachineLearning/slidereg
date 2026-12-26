"""The command line: every command has help, options reach the functions, mistakes end in one readable line."""
import json
import re
import subprocess
import sys

import pytest

from slidereg import cli

COMMANDS = ["register", "register-nuclei", "segment-nuclei", "qc-images", "export-final", "export-images", "export-explorer",
            "segment-tissues", "edit-tissues", "map-tissues", "example-data", "unpack", "presets"]


def run(*args):
    return subprocess.run([sys.executable, "-m", "slidereg", *args], capture_output=True, text=True, timeout=120)


def test_the_overview_lists_every_command(capsys):
    with pytest.raises(SystemExit) as stop:
        cli.main(["-h"])
    text = capsys.readouterr().out
    assert stop.value.code == 0 and all(re.search(rf"^  {c}  ", text, re.M) for c in COMMANDS)
    listed = cli.build_parser()._subparsers._group_actions[0].choices
    assert sorted(listed) == sorted(COMMANDS)


@pytest.mark.parametrize("command", COMMANDS)
def test_every_command_and_option_is_described(command, capsys):
    with pytest.raises(SystemExit) as stop:
        cli.main([command, "-h"])
    assert stop.value.code == 0 and len(capsys.readouterr().out) > 150
    parser = cli.build_parser()._subparsers._group_actions[0].choices[command]
    assert parser.description and not parser.description.rstrip().endswith(".")
    assert not [a.dest for a in parser._actions if not a.help]


def test_mistakes_end_in_one_line():
    r = run("export-final", "--out", "x")
    assert r.returncode == 1 and r.stderr.strip().splitlines()[-1] == "slidereg export-final: error: give --registration, or --xenium, --target, --stage2"
    r = run("register", "--image", "xenium=/nowhere", "he=/nowhere/he.tif", "--fixed", "xenium", "--out", "x")
    assert r.returncode == 1 and "Traceback" not in r.stderr and "/nowhere does not exist" in r.stderr
    assert "Traceback" in run("-v", "export-images", "/nowhere", "--out", "x").stderr
    r = run("register", "--workers", "-2")
    assert r.returncode == 1 and r.stderr.strip() == "slidereg register: error: workers must be >= 1"


def test_export_final_options(monkeypatch):
    """--registration and the separate files lead to the same export; stains, images and refinement are passed on."""
    from slidereg.export import final, registered

    seen = []
    answer = {k: None for k in ("decision", "accepted", "applied", "pixels", "flags")}
    monkeypatch.setattr(registered, "export_registered", lambda *a, **k: seen.append((a, k)) or answer)
    monkeypatch.setattr(final, "export_final", lambda *a, **k: seen.append((a, k)) or answer)
    cli.main(["export-final", "--registration", "reg", "--target", "codex", "--images", "he", "--xenium-stains", "--out", "o", "--no-cell-refinement"])
    (reg, out), k = seen.pop()
    assert (reg, out, k["target"], k["images"], k["xenium_stains"], k["refine_cells"]) == ("reg", "o", "codex", ["he"], "all", False) and "in_px_um" not in k
    cli.main(["export-final", "--registration", "reg", "--images", "--xenium-stains", "18S", "--out", "o", "--in-px-um", "1"])
    k = seen.pop()[1]
    assert k["images"] == [] and k["xenium_stains"] == ["18S"] and k["refine_cells"] and k["in_px_um"] == 1.0
    cli.main(["export-final", "--xenium", "x", "--target", "h.tif", "--target-px-um", "0.25", "--stage2", "s", "--out", "o", "--samples-geojson", "g"])
    a, k = seen.pop()
    assert a == ("x", "h.tif", "s", "o") and k["target_px_um"] == 0.25 and k["samples_geojson"] == "g" and k["xenium_stains"] is None
    for wrong, words in ((["--registration", "r", "--stage2", "s"], "--stage2 does not go with --registration"),
                         (["--xenium", "x", "--target", "t", "--stage2", "s", "--images", "he"], "--images needs --registration")):
        with pytest.raises(ValueError, match=words):
            cli.main(["export-final", *wrong, "--out", "o"])


def test_version_and_missing_packages(capsys, monkeypatch):
    from slidereg import __version__, export_explorer, export_final, segment_tissues
    from slidereg.core import extras

    with pytest.raises(SystemExit):
        cli.main(["--version"])
    assert capsys.readouterr().out.strip() == f"slidereg {__version__}"
    monkeypatch.setattr(extras, "find_spec", lambda name: None)
    for call, words in ((lambda: export_final("x", "t", "s", "o"), "spatialdata, .*'final' extra"),
                        (lambda: export_explorer("a", "o"), "sopa.*'explorer' extra"), (lambda: segment_tissues("t"), "rasterio.*'final' extra")):
        with pytest.raises(ImportError, match=words):
            call()


def test_named_values():
    from slidereg.cli.common import named_values

    assert named_values(["he=/a/b=c.tif", "x=1"], "--image") == {"he": "/a/b=c.tif", "x": "1"}
    for wrong, words in ((["he"], "takes NAME=VALUE"), (["he="], "takes NAME=VALUE"), (["he=1", "he=2"], "given twice")):
        with pytest.raises(ValueError, match=words):
            named_values(wrong, "--image")


def test_presets_and_unpack(capsys):
    r = subprocess.run([sys.executable, "-m", "slidereg.cli", "presets"], capture_output=True, text=True, timeout=120)      # as in 0.3
    assert "dapi_affine" in r.stdout
    cli.main(["presets"])
    assert "dapi_affine" in capsys.readouterr().out
    cli.main(["presets", "he_dapi_affine"])
    assert "stage 1" in capsys.readouterr().out
    with pytest.raises(ValueError, match="or --clear"):
        cli.main(["unpack"])


def test_the_example_slide_fits_the_commands(tmp_path, capsys):
    from slidereg import ImageSource
    from slidereg.core.polygons import sample_polygons
    from slidereg.registration.multi import _sources, read_config

    out = tmp_path / "example"
    cli.main(["example-data", str(out), "--size-um", "300"])
    assert f"register --config {out / 'images.yaml'}" in capsys.readouterr().out
    config = read_config(out / "images.yaml")
    images, _ = _sources(config["images"], config["fixed"], None)
    assert config["out_dir"] == str(out / "registered") and {k: v.channel for k, v in images.items()} == dict(xenium="DAPI", he="hematoxylin", codex="DAPI")
    assert images["he"] == ImageSource(str(out / "he.tif"), "hematoxylin", 0.25, None)
    halves = sample_polygons(json.loads((out / "samples.geojson").read_text()))
    assert list(halves) == ["left", "right"] and abs(halves["right"].bounds[2] - 300) < 1
    with pytest.raises(ValueError, match="holds the example already"):
        cli.main(["example-data", str(out)])


def test_register_nuclei_shows_the_fine_step_of_an_he(monkeypatch, capsys):
    from slidereg.registration import nuclei

    before, after = dict(median_um=0.31, p90_um=0.92), dict(median_um=0.28, p90_um=0.84)
    fine = dict(params=dict(spacing_um=20.0), n_nuclei=5, frac_reliable=1.0, deformation=None, verdict=dict(passed=False, checks={}), timings={},
                heldout=dict(all=dict(stage1=before, stage2=after)))
    monkeypatch.setattr(nuclei, "register_nuclei", lambda *a, **k: (None, None, dict(chosen={}, qc={}, timings={}, stage2=fine)))
    cli.main(["register-nuclei", "--fixed", "run", "--moving", "he.tif", "--out", "reg"])
    assert json.loads(capsys.readouterr().out)["stage2"] == dict(spacing_um=20.0, all=dict(before=before, after=after), verdict=dict(passed=False, checks={}))
