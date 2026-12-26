"""Which results of an earlier run may be used again: what a step was made from is kept with its result."""
import os

import numpy as np
import pandas as pd
import pytest

from slidereg.core.record import INPUTS, content_id, emptied, load_table, made_from, save_table, write_json


def test_a_file_is_known_by_its_content(tmp_path):
    data = np.random.default_rng(0).integers(0, 256, 500_000, np.uint8)
    a, b = tmp_path / "a.tif", tmp_path / "moved/other_name.svs"
    b.parent.mkdir()
    for f in (a, b):
        data.tofile(f)
    os.utime(b, (0, 0))
    assert content_id(a) == content_id(b)
    for changed in (np.append(data, 1), *(np.where(np.arange(len(data)) == k, data + 1, data) for k in (0, 250_000, len(data) - 1))):
        changed.astype(np.uint8).tofile(b)
        assert content_id(a) != content_id(b)


def test_a_table_is_used_again_only_for_the_same_inputs(tmp_path):
    f, inputs = tmp_path / "t.parquet", dict(image="abc", settings=dict(spacings_um=(45.0, 90.0), n=np.int64(3)))
    table = pd.DataFrame(dict(x=[1.5, 2.5], cell_id=["a", "b"]))
    save_table(f, table, inputs)
    assert load_table(f, inputs).equals(table) and not table.attrs
    assert load_table(f, dict(inputs, image="xyz")) is None and load_table(tmp_path / "none.parquet", inputs) is None
    table.to_parquet(f)                                                         # made by slidereg 0.3: no note, taken as it is
    assert load_table(f, dict(inputs, image="xyz")).equals(table)


def test_a_folder_is_used_again_only_for_the_same_inputs(tmp_path):
    folder = emptied(tmp_path / "step")
    assert made_from(folder, dict(a=1))                                         # no note
    write_json(folder / INPUTS, dict(a=1, size=(3, 4)))
    assert made_from(folder, dict(a=1, size=(3, 4))) and not made_from(folder, dict(a=2, size=(3, 4)))
    with pytest.raises(ValueError):                                             # stopped while writing: the old note stays whole
        write_json(folder / INPUTS, (loop := []).append(loop) or loop)
    assert made_from(folder, dict(a=1, size=(3, 4)))
    assert list(emptied(folder).iterdir()) == []


def test_a_change_inside_a_large_file_is_noticed(tmp_path):
    f, data = tmp_path / "image.tif", np.random.default_rng(0).integers(0, 256, 20_000_000, np.uint8)
    data.tofile(f)
    before = content_id(f)
    data[6_000_000:8_000_000] = 0
    data.tofile(f)
    assert content_id(f) != before
