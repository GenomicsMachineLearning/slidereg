# slidereg

**Bring images of the same tissue section together, down to the single cell.** Xenium, CODEX / PhenoCycler, H&E and other nuclear stained images, two or as
many as you have, and the Xenium cells, transcripts and protein stains with them.

![one place of an example slide in all registered images](figures/example_registered.jpg)

*A made-up example slide: the same two places in the Xenium run, the H&E and the CODEX image, after one call of `slidereg register`.*

New here? [Install it](getting-started/installation.md), then follow the [quick start](getting-started/quickstart.md) with the example slide. It takes a few minutes and
needs no data.

## I want to ...

| | |
|---|---|
| register two, three or more images | [Register images](guide/register.md) |
| know which files I can use | [Inputs](guide/inputs.md) |
| get cells, genes, transcripts and protein on one image | [Export registered cells](guide/export.md) |
| bring the Xenium protein stains along | [Xenium stains](guide/xenium-stains.md) |
| have the registered images as OME-TIFF | [Registered images](guide/images.md) |
| look at the result in Xenium Explorer | [Xenium Explorer](guide/explorer.md) |
| work with slides that hold many samples | [Samples](guide/samples.md), [tissue pieces](guide/tissue-pieces.md) |
| register without a Xenium run | [Without a Xenium run](guide/without-xenium.md) |
| know whether I can trust a result | [Check the result](guide/qc.md) |
| use the results in Python | [Python](guide/python.md) |
| run it on a cluster | [Cluster](guide/cluster.md) |
| fix a problem | [Problems and solutions](guide/troubleshooting.md) |
| update from version 0.3 | [From 0.3 to 0.4](development/migration.md) |

## All pages

**Getting started**

- [Installation](getting-started/installation.md)
- [Quick start](getting-started/quickstart.md)
- [Concepts](getting-started/concepts.md)

**Guides**

- [Register images](guide/register.md)
- [Inputs](guide/inputs.md)
- [Export registered cells](guide/export.md)
- [Xenium stains](guide/xenium-stains.md)
- [Registered images as OME-TIFF](guide/images.md)
- [Check the result](guide/qc.md)
- [Xenium Explorer](guide/explorer.md)
- [Several samples on one slide](guide/samples.md)
- [Tissue pieces: outline and name them](guide/tissue-pieces.md)
- [Example: a slide with 79 tissues](guide/example-79-tissues.md)
- [Without a Xenium run](guide/without-xenium.md)
- [One pair, step by step](guide/register-pair.md)
- [Python](guide/python.md)
- [Running on a cluster](guide/cluster.md)
- [Problems and solutions](guide/troubleshooting.md)

**Reference**

- [Command line](reference/cli.md)
- [Python functions](reference/python-api.md)
- [Settings file](reference/config.md)
- [Output files](reference/output-files.md)
- [Cell table](reference/cell-table.md)
- [Conventions](reference/conventions.md)

**Methods**

- [How the registration works](methods/registration.md)
- [Moving single cells](methods/cell-refinement.md)
- [How accurate is it?](methods/validation.md)

**Development**

- [Architecture](development/architecture.md)
- [Contributing](development/contributing.md)
- [From version 0.3 to 0.4](development/migration.md)
- [Changes](development/changelog.md)
