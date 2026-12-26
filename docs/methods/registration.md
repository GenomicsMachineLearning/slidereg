# How the registration works

Every image is matched to the *hub*, the image whose nuclei are known, normally the Xenium run
([concepts](../getting-started/concepts.md#the-hub)). For one image this takes three steps, each finer than the one before:

```text
affine, 8 orientations   ->   coarse B-spline   ->   fine B-spline
the whole slide               bends of 0.1 mm        bends of 20-30 um
```

The affine is fitted with [elastix](https://elastix.dev). The B-splines are fitted to **nuclei**: slidereg looks for every nucleus of the hub in the
other image and measures how far off it is.

## Why nuclei and not the images themselves

The usual way is to deform one image until a measure of similarity (mutual information) is at its best. Between DAPI and H&E this measure is not
reliable at the scale of a nucleus: when it was allowed to bend more finely, the results became worse. A nucleus, on the other hand, can be found
directly. Its DAPI patch is moved over the nuclear channel of the other image, and the best place gives a shift in x and y. Several hundred thousand
such measurements per slide carry a B-spline as fine as the nuclei are dense.

It also gives an honest test: nuclei that were kept out of the fit show how good it is where nothing was fitted.

## The steps

| step | H&E against DAPI | DAPI against DAPI |
|---|---|---|
| **1. Affine** | The outlines of the tissue are matched in all 8 orientations, and the result is compared with the density of nuclei, so that a symmetric piece of tissue does not end up upside down. Then a similarity transform and an affine with elastix, and a shift measured at full resolution. With sample polygons: one affine per sample, kept where it fits the nuclei better than the common one. | An affine with elastix in all 8 orientations, on the nuclear stain itself, and a shift measured at full resolution. With sample polygons: one affine per sample, as for an H&E. |
| **2. Coarse B-spline** | One nucleus per 20 µm square is taken with its surroundings (40 µm) and matched to the hematoxylin. Uncertain matches are dropped. Spacing (30-180 µm) and stiffness of the B-spline are chosen by cross-validation in blocks of 120 µm. | Every nucleus is matched within 8 µm. Only certain matches count. Spacing 100 µm. |
| **3. Fine B-spline** | Every nucleus is matched again, within 14 µm. Spacing 20 µm. | Every nucleus is matched again. Spacing 30 µm. |
| **Check** | Step 2: blocks that no fit ever saw. Step 3: 90,000 nuclei in three groups, each left out in turn. | Three groups, each left out in turn, after steps 2 and 3 |

Which column is used follows from the images: two images with the same kind of nuclear stain use the right one, otherwise the left one.

The first alignment decides whether the nuclei can be found at all. For an H&E it always starts from the position of the tissue. For the same kind of stain elastix starts from the middle of the
images, and the result is checked at once: the density of nuclei in both images must agree on the tissue (correlation 0.7; on the slides tested right ones reached 0.70-0.99). If it does not, elastix starts again from the position of the tissue, and the better of the two is kept. This is what lets an image register whose tissue is not in its middle, or
that shows only a part of the tissue.

## Why the first B-spline is not enough

It is smooth on purpose. Folds, edges and thin layers of tissue bend within 10-20 µm. There, the shifts of neighbouring nuclei are long and
parallel, while elsewhere they are short and random. The fine B-spline follows exactly those places:

![worst places before and after the fine B-spline](../figures/he_stage2_rois.jpg)

*Two of the worst places of an H&E slide before and after the fine B-spline, and a good one that stays as it is.*

It is held back in four ways, so that it does not follow noise:

- a nucleus counts only with a similarity of at least 0.5;
- outliers lose weight in two rounds;
- the correction has a maximum length;
- where no reliable nucleus is near, it fades to zero. Nothing is extrapolated into tears or empty areas.

After the fit slidereg checks that nothing folds over (the smallest Jacobian determinant is reported) and that places which were good before did not
change.

## More than two images

Every image is matched to the hub on its own, so an image that fails does not harm the others. A transform between two other images, say from the H&E
to the CODEX image, is put together from both: from the H&E back to the Xenium run, and from there to the CODEX image. Going back adds an
error of 0.005 µm (median of the cells of a complete slide; 99.9% below 0.12 µm). The image you fix can therefore be changed at any time without matching anything
again.

Without a Xenium run the fixed image is the hub, and its nuclei are [segmented](../guide/without-xenium.md).

## The verdict

At the end, random windows of 60 µm, evenly spread over the area that has nuclei (8 per mm², at least 800), are compared at 0.425 µm per pixel between the
fixed image and each moved one, by phase correlation. This check does not use the nucleus matcher. It gives the shift that is left, and how many windows show the same content at
all; the [verdict](../guide/register.md#is-it-good) follows from these numbers.

## Settings

The settings of the fine steps were chosen on one H&E slide and one CODEX slide and then frozen. How they did on slides that had not been looked at
before: [validation](validation.md). Settings that can be changed: [settings file](../reference/config.md#settings-of-the-he-recipe).

## What it cannot do

- It needs the **same section**. In neighbouring sections the nuclei are different ones.
- Tissue that is missing in one image, or torn away, has nothing to match. The transform there is the smooth continuation from its surroundings.
- Cells that moved on their own between two stainings are not described by any smooth transform. This is what the
  [cell refinement](cell-refinement.md) of the export is for.
