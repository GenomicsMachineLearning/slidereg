"""Packages that only some commands need (the extras of ``pyproject.toml``)."""
from __future__ import annotations

from importlib.util import find_spec

EXTRAS = dict(final=("spatialdata", "anndata", "scanpy", "h5py", "rasterio", "markdown"), explorer=("spatialdata", "anndata", "sopa"))


def need(extra, *packages):
    """Stop before any work starts when a package of ``extra`` is missing (default: all of them)."""
    if missing := [p for p in packages or EXTRAS[extra] if find_spec(p) is None]:
        raise ImportError(f"not installed: {', '.join(missing)}. This step needs the {extra!r} extra of slidereg: run "
                          f"pip install -e \".[{extra}]\" in the slidereg folder")
