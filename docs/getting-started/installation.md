# Installation

`slidereg` is a Python package with one command, `slidereg`. This page assumes that you can open a terminal, not that you have
installed a Python package before.

## What you need

- **Python 3.11 or newer** (developed and tested with 3.12). Check with `python --version`.
- Internet access for the installation, and a few GB of disk space.
- Enough memory for your slides: 64 GB for a whole Xenium slide. Two whole slides needed at most 39 GB with 10 threads. Only a folder for Xenium
  Explorer with all transcripts of a whole slide needs more, about 140 GB ([measurements](../guide/cluster.md#memory)).
- Linux. It is the only system slidereg is tested on. All dependencies also exist for macOS and Windows, but nobody has tried.

A GPU is not used. elastix does not have to be installed: it comes with the Python package `itk-elastix`.

## With pip

A *virtual environment* is a private folder of packages, so that slidereg cannot disturb anything else.

```bash
git clone https://github.com/YibiChen/slidereg.git
cd slidereg
python -m venv .venv                    # make the environment (once)
source .venv/bin/activate               # switch it on (in every new terminal)
pip install -e ".[final,explorer]"      # install slidereg with everything that writes results
```

## With conda or mamba

```bash
git clone https://github.com/YibiChen/slidereg.git
cd slidereg
mamba env create -f environment.yml     # an environment called "slidereg" with the package in it
mamba activate slidereg
```

`conda` works in the same way.

## Does it work?

```bash
slidereg presets                        # answers at once
slidereg example-data example           # writes a small made-up slide
```

Go on with the [quick start](quickstart.md), which registers that slide. When something fails, see [below](#if-something-goes-wrong).

## What to install

The package is divided so that a machine that only registers does not need everything:

| install | adds | needed for |
|---|---|---|
| `pip install -e .` | itk-elastix, numpy, scipy, scikit-image, tifffile, zarr, pandas, geopandas, matplotlib, ... | `register`, `register-nuclei`, `segment-nuclei`, `export-images`, `qc-images`, `map-tissues`, `unpack` |
| `pip install -e ".[final]"` | spatialdata, anndata, scanpy, h5py, rasterio, markdown | `export-final`, `segment-tissues`, `edit-tissues`, `example-data` |
| `pip install -e ".[explorer]"` | spatialdata, anndata, sopa | `export-explorer` |
| `pip install -e ".[dev]"` | pytest, h5py | running the tests |

Several at once: `pip install -e ".[final,explorer,dev]"`. `-e` means that the installed command uses the files in this folder, so
an update is `git pull` and nothing else (repeat the `pip install` when `pyproject.toml` has changed).

`map-tissues` can ask an AI for a proposal; that needs the Claude Code command line, see
[tissue pieces](../guide/tissue-pieces.md#3-sample-ids). `pigz`, when it is installed, makes packing archives faster.

## On a cluster

Make a new environment as above; do not install into one that others use. How many threads slidereg takes, how long the steps
take and an example job: [running on a cluster](../guide/cluster.md).

## If something goes wrong

| message | what to do |
|---|---|
| `slidereg: command not found` | The environment is not switched on: `source .venv/bin/activate` or `mamba activate slidereg`. `python -m slidereg` does the same as `slidereg`. |
| `No matching distribution found for zarr>=3.0` (or `itk-elastix`) | Python is older than 3.11. |
| `requires a different Python` | The same. |
| `not installed: spatialdata, ... This step needs the 'final' extra` | An extra is missing. The message ends with the command that installs it; see also the table above. |
| `[Errno 122] Disk quota exceeded` during `pip install` | The home folder of many clusters is small. Put the environment on a larger disk, and pip's cache too: `export PIP_CACHE_DIR=/scratch/$USER/pip`. |

Messages of the commands themselves: [troubleshooting](../guide/troubleshooting.md).

## Uninstall

Delete the environment (`rm -r .venv`, or `mamba env remove -n slidereg`) and the folder. slidereg keeps nothing elsewhere except
unpacked archives in the temporary folder (`slidereg unpack --clear` removes them).
