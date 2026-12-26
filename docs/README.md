# Documentation of slidereg

Start with [index.md](index.md): it lists all pages. They are plain Markdown and can be read on GitHub.

To build them as web pages:

```bash
pip install -r docs/requirements.txt
python docs/build.py --open
```

The result is in `docs/_build/html`. A broken link, or a page that is missing in the lists of `index.md`, stops the build.

| folder | |
|---|---|
| `getting-started/` | installation, a first run, the ideas behind it |
| `guide/` | one page per task |
| `reference/` | all commands, functions, settings, files and columns. `cli.md` and `python-api.md` are written by `python docs/reference.py`; do not edit them by hand. |
| `methods/` | how it works, and how accurate it is |
| `development/` | architecture, contributing, changes |
| `figures/` | pictures, and the scripts that made some of them |
