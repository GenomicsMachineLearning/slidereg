"""Write the reference pages that follow from the code: python docs/reference.py

* docs/reference/cli.md         every command and option, from the argument parser
* docs/reference/python-api.md  every public function and class, from signatures and docstrings

tests/test_docs.py fails when these pages are out of date."""
import argparse
import inspect
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent / "reference"
GROUPS = {
    "Registration": ["register", "register-nuclei", "segment-nuclei", "qc-images"],
    "Export": ["export-final", "export-images", "export-explorer"],
    "Tissue pieces": ["segment-tissues", "edit-tissues", "map-tissues"],
    "Utilities": ["example-data", "unpack", "presets"],
}
API = {
    "Registration": ["register_images", "Registration", "load_registration", "register_nuclei", "segment_nuclei", "load_result",
                     "RegistrationResult", "compose_field", "DisplacementField"],
    "Export": ["export_final", "export_registered", "export_images", "export_explorer"],
    "Tissue pieces and samples": ["segment_tissues", "edit_tissues", "map_tissues", "apply_mapping"],
    "Images": ["ImageSource", "Pair", "open_pyramid", "Image", "load_level", "Level", "robust_normalise", "load_xenium_polygons"],
    "Archives": ["open_zarr_targz", "build_zarr_targz", "clear_zarr_cache"],
    "The affine step alone": ["register", "register_paths", "register_pair", "register_samples", "register_pair_samples", "stitch",
                              "Preset", "get_preset", "list_presets"],
    "Threads": ["default_workers", "set_workers"],
}


def cell(text):
    return re.sub(r"\s+", " ", str(text)).replace("|", "\\|").replace("<", "&lt;").replace("*", "\\*")


# ------------------------------------------------------------------------------------------------------------ command line
def value(action):
    """What follows the option: a placeholder, the choices, or nothing."""
    if action.nargs == 0:
        return ""
    name = action.metavar or ("|".join(map(str, action.choices)) if action.choices else (action.dest if not action.option_strings else action.dest.upper()))
    return {None: name, "?": f"[{name}]", "*": f"[{name} ...]", "+": f"{name} ..."}.get(action.nargs, name)


def option_row(a):
    names = ", ".join(a.option_strings) or a.dest
    what = " ".join(x for x in (names, value(a) if a.option_strings else "") if x)
    text = cell((a.help or "").replace("%(default)s", str(a.default)))
    if a.required and a.option_strings:
        text = f"**required** {text}".strip()
    if a.default not in (None, False, argparse.SUPPRESS, []) and "default" not in text and a.nargs != 0:
        text += f" (default {cell(' '.join(map(str, a.default)) if isinstance(a.default, (list, tuple)) else a.default)})"
    return f"| `{what.replace('|', chr(92) + '|')}` | {text} |"


def command_section(name, p):
    use = " ".join(p.format_usage().replace("usage: ", "").replace("[-h] ", "").split())
    lines = [f"### `{name}`", "", p.description[0].upper() + cell(p.description)[1:] + ".", "", "```text", *wrap(use), "```", ""]
    positional, options, *groups = [(g.title, [a for a in g._group_actions if a.dest != "help"]) for g in p._action_groups]
    general = sorted(positional[1] + options[1], key=lambda a: a.dest == "workers")
    for title, actions in [("", general), *groups]:
        if actions:
            lines += [*([f"*{title[0].upper()}{title[1:]}*", ""] if title else []), "| argument | |", "|---|---|", *map(option_row, actions), ""]
    return lines


def wrap(text, width=95):
    """The usage line, broken between options."""
    out, line = [], ""
    for part in re.findall(r"\[[^\[\]]*(?:\[[^\[\]]*\][^\[\]]*)*\]|\S+", text):
        if line and len(line) + len(part) > width:
            out.append(line)
            line = "    "
        line += part + " "
    return [x.rstrip() for x in [*out, line]]


def cli_page():
    from slidereg.cli import build_parser

    commands = build_parser()._subparsers._group_actions[0].choices
    assert sorted(commands) == sorted(c for g in GROUPS.values() for c in g), "docs/reference.py: GROUPS misses a command"
    lines = ["# Command line", "", "*Written by `docs/reference.py` from the program itself; do not edit.*", "",
             "`slidereg <command> -h` shows the same text. `slidereg -v <command>` adds debug logging and the full traceback of an error.",
             "Progress goes to standard error. Every command prints a JSON summary to standard output, except `unpack`, `presets` and",
             "`example-data`. The exit code is 0 on success, 1 after an error and 2 for a wrong command line.", ""]
    for title, names in GROUPS.items():
        lines += [f"## {title}", ""]
        for name in names:
            lines += command_section(name, commands[name])
    return "\n".join(lines).rstrip() + "\n"


# ------------------------------------------------------------------------------------------------------------------ python
def signature(name, obj):
    """The signature, one line when it is short."""
    s = re.sub(r"\s*->\s*.*$", "", str(inspect.signature(obj)))
    s = re.sub(r": [^,()=]+(?= =|,|\))", "", s).replace(" = ", "=")
    text = f"{name}{s}"
    if len(text) <= 110:
        return [text]
    inside, out, line = text[len(name) + 1:-1], [f"{name}("], "    "
    for part in re.split(r", (?![^(\[{]*[)\]}])", inside):
        if len(line) + len(part) > 106:
            out.append(line.rstrip())
            line = "    "
        line += part + ", "
    return [*out, line.rstrip().rstrip(",") + ")"]


def prose(doc):
    """A docstring as Markdown."""
    return re.sub(r"``(.+?)``", r"`\1`", inspect.cleandoc(doc or "")).split("\n")


def api_page():
    import slidereg

    listed = [n for g in API.values() for n in g]
    missing = set(slidereg.__all__) - set(listed) - {"__version__"} if hasattr(slidereg, "__all__") else set()
    assert not missing, f"docs/reference.py: API misses {sorted(missing)}"
    lines = ["# Python API", "", "*Written by `docs/reference.py` from the docstrings; do not edit.*", "",
             "Everything here is imported from the package itself: `from slidereg import register_images`. Examples are in",
             "[Using the results in Python](../guide/python.md).", ""]
    for title, names in API.items():
        lines += [f"## {title}", ""]
        for name in names:
            obj = getattr(slidereg, name)
            lines += [f"### `{name}`", "", "```python", *signature(name, obj), "```", "", *prose(obj.__doc__), ""]
            if inspect.isclass(obj):
                for m, f in vars(obj).items():
                    if not m.startswith("_") and inspect.isfunction(f) and f.__doc__:
                        lines += [f"**`.{signature(m, f)[0].replace('(self, ', '(').replace('(self)', '()')}`** — " + " ".join(prose(f.__doc__)), ""]
    return "\n".join(lines).rstrip() + "\n"


PAGES = {"cli.md": cli_page, "python-api.md": api_page}

if __name__ == "__main__":
    for file, make in PAGES.items():
        (HERE / file).write_text(make())
        print("wrote", HERE / file)
