"""What a finished step was made from, kept with its result, so that a later run knows whether it may use that result again.

A folder holds this as ``inputs.json``, a table in its own metadata. A result without such a note comes from slidereg 0.3 (or was
put there by hand) and is taken as it is.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from contextlib import contextmanager
from pathlib import Path

import numpy as np

INPUTS = "inputs.json"


@contextmanager
def complete(path):
    """A temporary name next to ``path`` to write to: the file gets its own name when it is complete. A run that is stopped
    meanwhile leaves the old file, never half of the new one."""
    part = Path(path).with_name(Path(path).name + ".part")
    yield part
    part.replace(path)


def content_id(path, pieces=64, chunk=65536):
    """A short text that stands for the content of a file, whatever its name and place: its size and 64 pieces of it, spread from
    the beginning to the end (a file of up to 4 MB is read completely)."""
    size = Path(path).stat().st_size
    h = hashlib.sha1(str(size).encode())
    with open(path, "rb") as f:
        for start in np.unique(np.linspace(0, max(size - chunk, 0), pieces).astype(np.int64)):
            f.seek(int(start))
            h.update(f.read(chunk))
    return h.hexdigest()[:16]


def plain(data):
    """``data`` as it comes back from a JSON file: tuples as lists, numpy numbers as numbers, paths and functions as text."""
    return json.loads(json.dumps(data, default=_plain_value))


def _plain_value(x):
    return x.item() if hasattr(x, "item") else str(x)


def read_json(path):
    """The content of a JSON file, None if there is no such file."""
    return json.loads(Path(path).read_text()) if Path(path).exists() else None


def write_json(path, data):
    with complete(path) as part:
        part.write_text(json.dumps(data, indent=1, default=_plain_value))


def write_arrays(path, **arrays):
    """Write arrays as an npz file (read with ``np.load``)."""
    with complete(path) as part, open(part, "wb") as f:
        np.savez(f, **arrays)


def emptied(folder):
    """``folder``, new or cleared of what an earlier run left in it."""
    folder = Path(folder)
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    return folder


def made_from(folder, inputs):
    """True unless ``folder`` was made from something else than ``inputs``."""
    return read_json(Path(folder) / INPUTS) in (None, plain(inputs))


def write_table(path, table):
    """Write a (Geo)DataFrame as a parquet file."""
    with complete(path) as part:
        table.to_parquet(part)


def save_table(path, table, inputs):
    """Write a DataFrame together with what it was made from."""
    table = table.copy(deep=False)
    table.attrs = dict(inputs=plain(inputs))
    write_table(path, table)


def load_table(path, inputs):
    """The DataFrame at ``path``; None if there is none or if it was made from something else than ``inputs``."""
    import pandas as pd

    if not Path(path).exists():
        return None
    table = pd.read_parquet(path)
    same = table.attrs.pop("inputs", None) in (None, plain(inputs))
    return table if same else None
