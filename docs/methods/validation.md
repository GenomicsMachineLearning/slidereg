# How accurate is it?

Four kinds of evidence, from the strictest to the most realistic: a slide with a known answer, nuclei that no fit has seen, the comparison of
independent registrations, and the check that every run makes.

## 1. Slides with a known answer

`slidereg example-data` draws one tissue as a Xenium run, an H&E and a CODEX image, each turned, scaled and warped by a known transform. Difference
between the registration and the truth at the cell centres, on such a slide:

| fixed | transform | median error |
|---|---|---|
| Xenium run | to the H&E | 0.023 µm |
| | to the CODEX image | 0.020 µm |
| H&E | to the Xenium run | 0.023 µm |
| | to the CODEX image (put together from two) | 0.011 µm |
| CODEX, no Xenium run | to the H&E | 0.017 µm |

The largest error of any cell was 0.20 µm. This shows that the geometry is right (directions, units, orientations, half pixels). It says little about real tissue,
because the drawn nuclei are clean and all of them are present in every image. The test suite repeats this check.

## 2. Real slides, nuclei that were left out

Groups of nuclei are left out of the fit, and every one that lies within 8 µm of a left-out nucleus as well. Then the left-out nuclei are looked up in the
other image. The distance contains the error of the registration **and** the error of finding a single nucleus, so it is an upper limit.

H&E, six whole slides. The settings were chosen on the first one, the others were not looked at before. Before -> after the fine B-spline:

| slide | median (µm) | 90% below (µm) | above 2 µm |
|---|---|---|---|
| development | 0.430 -> 0.379 | 1.71 -> 1.18 | 8.9% -> 6.1% |
| blind 1 | 0.310 -> 0.285 | 0.87 -> 0.82 | 4.5% -> 4.0% |
| blind 2 | 0.305 -> 0.268 | 0.87 -> 0.79 | 4.1% -> 3.5% |
| blind 3 | 0.332 -> 0.320 | 0.91 -> 0.88 | 4.4% -> 4.1% |
| blind 4 | 0.309 -> 0.277 | 0.83 -> 0.77 | 3.7% -> 3.2% |
| blind 5 | 0.367 -> 0.284 | 2.01 -> 1.33 | 10.0% -> 8.2% |

The gain is where it is needed. In the worst places (tiles of 250 µm that were more than 1 µm off):

| slide | median in bad places (µm) | median in good places (µm) | outline contrast | smallest Jacobian |
|---|---|---|---|---|
| development | 1.86 -> 0.62 | 0.370 -> 0.340 | 1.173 -> 1.214 | 0.69 |
| blind 1 | 1.59 -> 0.91 | 0.286 -> 0.263 | 1.365 -> 1.375 | 0.75 |
| blind 2 | 1.92 -> 1.14 | 0.282 -> 0.249 | 1.007 -> 1.017 | 0.74 |
| blind 3 | 1.62 -> 1.01 | 0.308 -> 0.297 | 1.301 -> 1.304 | 0.69 |
| blind 4 | 1.75 -> 0.82 | 0.296 -> 0.265 | 1.121 -> 1.132 | 0.71 |
| blind 5 | 1.85 -> 0.50 | 0.331 -> 0.260 | 1.244 -> 1.280 | 0.70 |

The outline contrast is not used in any fit; that it rises as well shows that the gain is real. A Jacobian of 1 means that areas are kept; 0 would be a fold.

These registrations were made with versions 0.1 and 0.2. The slide "blind 2" was registered again with version 0.4 and all its nuclei, also those at the border of the image:
0.310 -> 0.276 µm (90% below 0.92 -> 0.84 µm), outline contrast 1.025 -> 1.037.

> The criteria that were written down before asked for 10% less in the upper tail and for good places that stay unchanged. Only the development slide met all of them:
> four blind slides had too little tail left to lose, and on the fifth, whose tail did shrink, the good places improved by more than the 0.05 µm that were allowed as
> "unchanged". Every slide became better and none folded, so the step is on by default.

CODEX, one whole slide. The settings for CODEX were chosen on this slide, and no other one has been measured, so these numbers are not a blind test:

| | after the affine | after the coarse B-spline | after the fine B-spline |
|---|---|---|---|
| median | 0.421 µm | 0.205 µm | 0.164 µm |
| 90% below | 0.90 µm | 0.64 µm | 0.57 µm |
| above 2 µm | 2.7% | 2.6% | 2.1% |
| outline contrast | 1.159 | 1.202 | 1.213 |

## 3. Two registrations of the same tissue

Parts of 2 x 2 mm were cut from two real slides and registered again on their own, with the Xenium run and without it. Distance from the transform of the whole slide:

| | nuclei | median | 90% below | 99% below |
|---|---|---|---|---|
| H&E and Xenium run | 29,994 | 0.049 µm | 0.281 µm | 1.972 µm |
| CODEX and Xenium run | 69,047 | 0.029 µm | 0.052 µm | 0.092 µm |
| H&E and DAPI image alone * | 25,395 | 0.073 µm | 0.222 µm | 0.464 µm |
| CODEX and DAPI image alone | 69,047 | 0.031 µm | 0.058 µm | 0.103 µm |

\* without the first 300 µm at the left border. It is also the left border of the slide, where the transform of the whole slide is not a good reference (next paragraph). With them
it is 0.085, 0.293 and 2.07 µm for 29,994 nuclei.

The cells more than 1 µm apart in the first row are at the left border of the slide. There the new registration is the better one. The transform of the whole slide was made with
version 0.1, which, like all versions up to 0.3, did not match nuclei within 0.7 mm of the upper and left border. Measured with windows of 60 µm, it leaves a shift of 1.17 µm there (median; 90%
below 4.26 µm), the new one 0.09 µm (0.23 µm); elsewhere both leave 0.04 µm ([changes](../development/changelog.md)).

A complete H&E slide with 20 samples was registered twice with version 0.4, once with its Xenium run and once from the H&E and the DAPI image alone, with nuclei found in the H&E:

| | cells | median | 90% below | 99% below |
|---|---|---|---|---|
| complete H&E slide | 875,911 | 0.063 µm | 0.149 µm | 0.698 µm |

0.6% of the cells are more than 1 µm apart. Seven in ten of them lie where nuclei are rare, with fewer than ten cells within 25 µm; only 8% of all cells lie there.

The H&E and the CODEX image of the 2 x 2 mm parts were also cut to about a third and a half, and registered to the Xenium run of the part again. Distance from the transform of the uncut image:

| what was left of the image | nuclei in it | median | 90% below | 99% below |
|---|---|---|---|---|
| H&E, lower third | 13,245 | 0.012 µm | 0.034 µm | 0.122 µm |
| H&E, left half | 13,497 | 0.013 µm | 0.038 µm | 0.129 µm |
| CODEX, upper third | 16,616 | 0.007 µm | 0.017 µm | 0.033 µm |
| CODEX, right half | 40,185 | 0.001 µm | 0.002 µm | 0.019 µm |

## 4. What every run reports

Windows of 60 µm all over the tissue, compared by phase correlation, not with the nucleus matcher that the fine B-spline is fitted to. This is what two complete slides gave:

| | windows | in place | median | 90% below |
|---|---|---|---|---|
| H&E fixed, 20 samples | 923 | 97.6% | 0.06 µm | 0.20 µm |
| CODEX on Xenium | 1,494 | 98.6% | 0.05 µm | 0.22 µm |

These numbers are smaller than those of section 2 because a window holds many nuclei, whose single errors cancel out. They describe the tissue, not a single cell.

## Xenium stains

The [stains](../guide/xenium-stains.md) of two real slide parts were measured per cell twice, on the original pixels and in the moved image:

| | cells | correlation | ratio of the means |
|---|---|---|---|
| on CODEX | 69,047 | 0.9996-0.9998 | 0.997-0.999 |
| on H&E | 29,994 | 0.9999 | 0.998-0.999 |

An independent look at biology: CD45 of the CODEX image and the channel ATP1A1/CD45/E-Cadherin of the Xenium run, two different antibodies on two
instruments, rank the same cells alike (Spearman 0.81 in lymphoid tissue).

## What has not been tested

- Whole slides with three real images. Runs with Xenium, H&E and CODEX were tested on made-up slides; on real tissue only pairs.
- The protein panel of a real gene and protein run.
- Stains other than H&E and fluorescence, such as an IHC with hematoxylin. They should follow the H&E recipe.
- Many kinds of tissue. So far it has been used on skin, lymphoid tissue and a solid tumour.
