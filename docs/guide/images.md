# Export only the images

`slidereg export-images` writes every registered image on the pixels of the fixed one, as pyramidal OME-TIFFs. They lie on top of each
other in QuPath, napari, ImageJ or any viewer that reads OME-TIFF. No Xenium run is needed for this.

```bash
slidereg export-images reg --out images
```

| file | |
|---|---|
| `images/xenium_on_he.ome.tif` | all channels of the Xenium run on the grid of the H&E |
| `images/codex_on_he.ome.tif` | all CODEX channels on the grid of the H&E |

The fixed image itself is not written, because your file already is what the others fit on.

## Options

```bash
slidereg export-images reg --out three_markers --images codex --channels DAPI-01 CD3 CD8   # one image, three channels
slidereg export-images reg --out on_codex --onto codex                                     # on the grid of another image
slidereg export-images reg --out half --downsample 2                                       # half the resolution, a quarter of the size
```

- `--images`: which images (default: all but the fixed one).
- `--onto`: any image of the registration can be the grid. `registration` in the printed summary is the verdict of `register`, which compares each image with the fixed one; for two others it is `null`.
- `--channels`: only these channels of the images with several.
- `--downsample`: the grid of the fixed image, so many times coarser.

The command can be repeated: a file that is there already is kept, and written again only when the registration or the source image has changed. Another choice
of channels or another grid needs a folder of its own, because the file names are the same; slidereg says so.

## Good to know

- Intensities are interpolated (bilinear) and keep their number type; nothing is rescaled.
- Where the moved image has no pixel the value is 0, for a colour image white.
- An image that is much finer than the grid is averaged down to it, from its pyramid where it has one. No pixel is skipped.
- The files are written tile by tile. 23 channels of a whole slide on the pixels of a Xenium run (54,130 x 108,763) took 18 GB of memory and 72 minutes with 10 threads.

### In QuPath

Add your own fixed image and the moved ones to one project. Their pixel grids are the same, so an annotation drawn in one image can
be copied to the same place in another without any transform.

### In napari

```python
import napari

viewer = napari.Viewer()
viewer.open("images/xenium_on_he.ome.tif")
viewer.open("images/codex_on_he.ome.tif")
```

### In Python

```python
from slidereg import export_images, open_pyramid

export_images("reg", "images_cd3", images=["codex"], channels=["DAPI", "CD3"])
image = open_pyramid("images_cd3/codex_on_he.ome.tif")[0]
image.read("CD3", 1000, 1500, 2000, 2500)           # rows 1000-1500, columns 2000-2500
```
