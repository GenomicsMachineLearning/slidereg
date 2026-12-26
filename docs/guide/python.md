# Use the results in Python

Everything the commands do is a Python function too, and the results are ordinary files. The examples on this page run in the folder
`example` of the [quick start](../getting-started/quickstart.md), one after the other.

## Open a registration

```python
from slidereg import load_registration

reg = load_registration("registered")
print(reg.fixed, list(reg.images))                          # he ['xenium', 'he', 'codex']
for name, qc in reg.qc.items():
    print(name, qc["verdict"], round(qc["median_um"], 3), "um")
```

`reg.transform(a, b)` is the transform from any image to any other, whichever one was fixed. Positions are in micrometres from the top left
corner, `x` to the right and `y` down.

```python
t = reg.transform("he", "codex")
x, y = t.to_moving_um([100.0, 250.0], [200.0, 300.0])       # um in the H&E -> um in the CODEX image
col, row = t.to_moving_px([100.0, 250.0], [200.0, 300.0])   # the same as pixels of the CODEX image
```

## Move your own points and polygons

An annotation drawn on the H&E in QuPath is a GeoJSON in H&E pixels. This moves it onto the Xenium run, for example to use it as sample
polygons:

```python
import json
import numpy as np
from shapely import transform
from shapely.geometry import mapping, shape

# an annotation as QuPath would write it
annotation = {"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"name": "region 1"}, "geometry":
              {"type": "Polygon", "coordinates": [[[400, 400], [1600, 400], [1600, 1500], [400, 1500], [400, 400]]]}}]}

he_px, xenium_px = 0.25, 0.2125                             # um per pixel
t = reg.transform("he", "xenium")

def to_xenium(xy):
    x, y = t.to_moving_um(xy[:, 0] * he_px, xy[:, 1] * he_px)
    return np.column_stack([x, y]) / xenium_px

for f in annotation["features"]:
    region = shape(f["geometry"]).segmentize(100)           # more points, so that straight edges can bend
    f["geometry"] = mapping(transform(region, to_xenium))
json.dump(annotation, open("region_on_xenium.geojson", "w"))
```

## Open an export

```python
import spatialdata as sd
import slidereg

archive = slidereg.open_zarr_targz("export/example.zarr.tar.gz")        # unpacked once into $TMPDIR
sdata = sd.read_zarr(archive.path)
print(sdata)
```

| what you want | where it is |
|---|---|
| counts and cell table | `sdata.tables["table"]` (`layers["counts"]`, `obs`) |
| protein per cell | `sdata.tables["codex_protein"]`, `sdata.tables["xenium_protein"]` |
| outlines | `sdata.shapes["cell_final_polygons"]`, a GeoDataFrame |
| masks | `sdata.labels["cell_final"]`; the value is `label_id` |
| images | `sdata.images["target"]`, a pyramid: `["scale0"].image` is full resolution |
| transcripts | `sdata.points["transcripts"]`, a dask table with `cell_id` and `feature_name` |

`archive.clean()` removes the unpacked copy. The cell table alone is quicker to read from `export/tables/cells.parquet`.

## Genes and proteins of the same cells

All tables have one row per cell and the same `cell_id`.

```python
import pandas as pd

cells = sdata.tables["table"]
codex = sdata.tables["codex_protein"].to_df().add_prefix("CODEX ")      # mean in the whole cell
stains = sdata.tables["xenium_protein"].to_df().add_prefix("Xenium ")
both = pd.concat([codex, stains], axis=1).loc[cells.obs.cell_id]
print(both.corr("spearman").round(2))
```

Other statistics are layers, named `<compartment>_<statistic>`:

```python
nuclear_mean = sdata.tables["codex_protein"].to_df(layer="nucleus_mean")
cytoplasm_median = sdata.tables["codex_protein"].to_df(layer="cytoplasm_median")
```

## Leave out cells that do not fit

```python
good = cells[cells.obs.qc_contrast_status != "fail"].copy()
print(cells.n_obs, "->", good.n_obs)
```

Then go on as usual, for example with Scanpy: `sc.pp.normalize_total(good)`, `sc.pp.log1p(good)` and so on. The raw counts stay in
`good.layers["counts"]`.

## Draw cells on the image

For the target, positions in the image array are target pixels. A further image can have larger pixels than the target; `spatialdata.transform` or its coordinate system `global` puts it in
place.

```python
import matplotlib.pyplot as plt

image = sdata.images["target"]["scale0"].image              # (c, y, x)
outlines = sdata.shapes["cell_final_polygons"]
x0, y0, size = 800, 800, 400                                # pixels of the target

fig, ax = plt.subplots(figsize=(4, 4))
ax.imshow(image[:, y0:y0 + size, x0:x0 + size].transpose("y", "x", "c").values, extent=(x0, x0 + size, y0 + size, y0))
outlines.cx[x0:x0 + size, y0:y0 + size].boundary.plot(ax=ax, color="black", linewidth=0.6)
ax.set_xlim(x0, x0 + size)
ax.set_ylim(y0 + size, y0)
ax.set_axis_off()
fig.savefig("cells_on_target.png", dpi=200, bbox_inches="tight")
```

![cells on an H&E](../figures/example_cells.jpg)

*The made-up example slide.*

## Read a window of a large image

```python
from slidereg import open_pyramid

image = open_pyramid("codex.ome.tif")[0]                    # [0] is full resolution, the rest are smaller versions
print(image.channel_names, image.shape, image.px_um)
window = image.read("DAPI", 200, 400, 300, 600)             # rows 200-400, columns 300-600
```

Only the tiles of that window are read, also from a file of 100 GB.

## Run the steps from Python

```python
from slidereg import export_images, export_registered, register_images

reg = register_images({"xenium": "xenium", "he": dict(path="he.tif", px_um=0.25), "codex": "codex.ome.tif"}, fixed="he",
                      out_dir="registered")
export_registered(reg, "export", slide="example", xenium_stains="all", samples_geojson="samples.geojson")
export_images(reg, "images")
```

Repeated calls continue where the last one stopped, so in this folder nothing is computed again. Every function:
[Python reference](../reference/python-api.md).
