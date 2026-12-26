"""example-data, unpack, presets."""
from __future__ import annotations

from .common import add_command


def add_commands(sub):
    ex = add_command(sub, "example-data", _example_data, "write a small made-up slide (a Xenium run, an H&E and a CODEX image of one tissue, "
                     "each turned and warped differently) to try the other commands on", workers=False)
    ex.add_argument("out", help="new folder")
    ex.add_argument("--size-um", type=float, default=700.0, help="width and height of the slide (default 700: about 900 cells)")

    up = add_command(sub, "unpack", _unpack, "extract a .zarr.tar.gz into $TMPDIR (or reuse it) and print the path")
    up.add_argument("archive", nargs="?", help="the .zarr.tar.gz")
    up.add_argument("--tmpdir", help="extract here instead (default: $TMPDIR)")
    up.add_argument("--clear", action="store_true", help="remove all extracted copies instead")

    pr = add_command(sub, "presets", _presets, "list the recipes of the affine step, or show one", workers=False)
    pr.add_argument("name", nargs="?", help="show the settings of this recipe")


def _example_data(a):
    from ..example import write_example

    out = write_example(a.out, a.size_um)
    print(f"wrote {out}: xenium/, he.tif, codex.ome.tif, samples.geojson, images.yaml\nnext: slidereg register --config {out / 'images.yaml'}")


def _unpack(a):
    from ..io.archive import clear_zarr_cache, open_zarr_targz

    if a.clear and a.archive:
        raise ValueError("--clear removes all unpacked archives, not a single one: leave the name of the archive out")
    if a.clear:
        clear_zarr_cache(a.tmpdir)
    elif not a.archive:
        raise ValueError("give the .zarr.tar.gz to extract, or --clear")
    else:
        print(open_zarr_targz(a.archive, a.tmpdir, workers=a.workers).path)


def _presets(a):
    from ..registration.presets import get_preset, list_presets

    if not a.name:
        for n, p in list_presets().items():
            print(f"{n:16}{p.description}")
        return
    p = get_preset(a.name)
    print(f"{p.name}\n  {p.description}")
    print(f"  target_um={p.target_um}  orientation={p.orientation}  fixed_channel={p.fixed_channel}  moving_channel={p.moving_channel}")
    for i, s in enumerate(p.stages):
        print(f"  stage {i}: {s.to_dict()}")
    if p.notes:
        print(f"  notes: {p.notes}")
