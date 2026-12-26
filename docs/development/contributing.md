# Contributing

Bug reports, questions and pull requests are welcome at [github.com/YibiChen/slidereg](https://github.com/YibiChen/slidereg/issues).

## Report a problem

Please send:

- the command, and the last lines it printed (run it once more with `slidereg -v ...` for the full error);
- the output of `slidereg --version`;
- for a bad alignment: `qc/all_images.png` and `registration.json`. Look first whether they show something you may not share: `registration.json`
  holds the paths of your files.

## Set up

```bash
git clone https://github.com/YibiChen/slidereg
cd slidereg
pip install -e ".[dev,final,explorer]"
```

## Tests

```bash
pytest -q                     # everything, about 20 minutes
pytest -q -m "not slow"       # without the long ones
pytest tests/test_registration_multi.py
```

The tests need no data. They draw small slides with a known transform and compare the results with the truth. To speed them up, run the
files side by side.

If you change anything that touches coordinates, the tests that compare with a known transform have to pass, not only those that run through. If you
change how a registration is computed, look at a real slide as well: drawn tissue is easier than any real one.

Some settings are frozen, because the [accuracy on blind slides](../methods/validation.md) was measured with them (`STAGE2`, `CODEX_STAGE1`, `CODEX_RESIDUAL`,
`CELL_ANCHOR`). Changing one means measuring again.

## Where things are

See [architecture](architecture.md): the packages, what each may import, and a table "Where do I change ...?".

A few habits of the code: short, flat functions; `x` before `y`, micrometres everywhere; results that take long are written under another name and
renamed when complete; heavy libraries are imported where they are used; comments say why, not what.

## Documentation

The pages in `docs/` are Markdown and can be read on GitHub as they are. To build the web pages:

```bash
pip install -r docs/requirements.txt
python docs/build.py --open
```

`reference/cli.md` and `reference/python-api.md` are written from the code. After a change of options or docstrings:

```bash
python docs/reference.py
```

`tests/test_docs.py` checks that these two pages are up to date, that every link and figure exists, and that every `slidereg` command in the text is accepted by the real
command line.

## Pull requests

One topic per pull request. Describe what was wrong or missing and how you checked it. A new feature comes with a test and a few lines in the guide where a user would
look for it, and a line in the [changes](changelog.md).
