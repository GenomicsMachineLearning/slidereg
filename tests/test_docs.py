"""The documentation fits the program: generated pages are up to date, links and figures exist, and every ``slidereg`` command and
every call of a slidereg function in a code block uses names that exist."""
import ast
import importlib.util
import inspect
import re
import shlex
from pathlib import Path

import pytest
import yaml

import slidereg
from slidereg.cli import build_parser
from slidereg.export.final import FINAL
from slidereg.registration.multi import CONFIG, SOURCE
from slidereg.registration.nuclei import HE_SETTINGS

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
PAGES = [ROOT / "README.md", *sorted(p for p in DOCS.rglob("*.md") if "_build" not in p.parts), *sorted((ROOT / "examples").glob("*.md"))]
name = lambda p: str(p.relative_to(ROOT))
pytestmark = pytest.mark.skipif(not DOCS.exists(), reason="no docs folder next to the tests")


def blocks(page, *languages):
    """[(line number, text)] of the code blocks in one of the languages."""
    text = page.read_text()
    return [(text[:m.start()].count("\n") + 2, m[2]) for m in re.finditer(r"^```(\w+)\n(.*?)^```", text, re.M | re.S) if m[1] in languages]


def anchors(page):
    """The ids that GitHub gives to the headings of a page."""
    text = re.sub(r"^```.*?^```", "", page.read_text(), flags=re.M | re.S)
    titles = [re.sub(r"\[(.+?)\]\(.+?\)", r"\1", t) for t in re.findall(r"^#+ (.+)$", text, re.M)]
    return {re.sub(r"[^\w\- ]", "", t.lower()).strip().replace(" ", "-") for t in titles}


@pytest.mark.parametrize("page", ["cli.md", "python-api.md"])
def test_generated_pages_are_up_to_date(page):
    spec = importlib.util.spec_from_file_location("reference", DOCS / "reference.py")
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    assert (DOCS / "reference" / page).read_text() == reference.PAGES[page](), "run: python docs/reference.py"


@pytest.mark.parametrize("page", PAGES, ids=name)
def test_links_and_figures_exist(page):
    text = re.sub(r"^```.*?^```|`[^`\n]+`", "", page.read_text(), flags=re.M | re.S)
    wrong = []
    for link in re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(r"(?:src|href)=\"([^\"]+)\"", text):
        if re.match(r"\w+:", link):                                  # https:, mailto:
            continue
        path, _, anchor = link.partition("#")
        target = (page.parent / path).resolve() if path else page
        if not target.exists() or (anchor and anchor not in anchors(target)):
            wrong.append(link)
    assert not wrong


def test_every_page_and_figure_is_used():
    index = (DOCS / "index.md").read_text().partition("## All pages")[2]
    listed = {(DOCS / link).resolve() for link in re.findall(r"\]\((.+?\.md)\)", index)}
    assert listed == {p for p in PAGES if DOCS in p.parents} - {DOCS / "index.md", DOCS / "README.md"}
    everything = "\n".join(p.read_text() for p in PAGES)
    assert [f.name for f in (DOCS / "figures").iterdir() if f.suffix != ".py" and f.name not in everything] == []


def commands(text):
    """The ``slidereg`` calls of a shell block as argument lists."""
    text = re.sub(r"\\\n\s*", " ", text)
    text = re.sub(r"\$\{\w+(?:\[@\])?:?\+(.*?)\}(?=\s)", r"\1", text)          # ${X:+--option "$X"}: as if X were given
    for line in text.splitlines():
        for part in re.split(r"&&|\|\||[;|]", re.sub(r"(^|\s)#.*", "", line)):
            words = shlex.split(re.sub(r"^\s*(do|then|time)\s+|\s*[12]?>{1,2}\s*\S+|\s&$", "", part))
            if words[:1] == ["slidereg"]:
                yield words[1:]


@pytest.mark.parametrize("page", [*PAGES, *sorted((ROOT / "examples").glob("*.sh"))], ids=name)
def test_commands_are_accepted_by_the_parser(page, capsys):
    shell = [(1, page.read_text())] if page.suffix == ".sh" else blocks(page, "bash")
    for line, text in shell:
        for args in commands(text):
            args = [re.sub(r"\$\{?\w+(\[@\])?\}?", "3", a) for a in args]         # a shell variable: any value
            if "..." in args:                                        # an example that leaves something out
                continue
            try:
                build_parser().parse_args(args)
            except SystemExit as e:
                assert e.code in (0, None), f"{name(page)}:{line}: slidereg {' '.join(args)}\n{capsys.readouterr().err}"


@pytest.mark.parametrize("page", PAGES, ids=name)
def test_python_blocks_call_what_exists(page):
    if page.name == "python-api.md":                                 # signatures, not code
        return
    for line, text in blocks(page, "python"):
        known = {n: getattr(slidereg, n) for n in slidereg.__all__}
        tree = ast.parse(text)
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module.partition(".")[0] == "slidereg":
                module = importlib.import_module(node.module)
                known.update({a.asname or a.name: getattr(module, a.name) for a in node.names})
        for call in (n for n in ast.walk(tree) if isinstance(n, ast.Call)):
            f = call.func
            if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id == "slidereg":
                f = getattr(slidereg, f.attr)
            elif isinstance(f, ast.Name) and f.id in known:
                f = known[f.id]
            else:
                continue
            takes = inspect.signature(f).parameters
            if any(p.kind is p.VAR_KEYWORD for p in takes.values()):
                continue
            assert {k.arg for k in call.keywords} - {None} <= set(takes), f"{name(page)}:{line}: {ast.unparse(call)}"


@pytest.mark.parametrize("page", [*PAGES, *sorted((ROOT / "examples").glob("*.yaml"))], ids=name)
def test_settings_files_have_known_keys(page):
    texts = [page.read_text()] if page.suffix == ".yaml" else [t for _, t in blocks(page, "yaml")]
    for config in map(yaml.safe_load, texts):
        assert set(config) <= set(CONFIG)
        for image in config["images"].values():
            assert isinstance(image, str) or set(image) <= {*SOURCE, "modality", *HE_SETTINGS}


def rows(page, first):
    """The rows of the tables of a page whose header begins with the cell ``first``, as lists of cells."""
    for table in re.findall(rf"^\| {first} \|.*\n\|[-|]+\|\n((?:\|.*\n)+)", (DOCS / page).read_text(), re.M):
        yield from ([c.strip() for c in re.split(r"(?<!\\)\|", line)[1:-1]] for line in table.splitlines())


@pytest.mark.parametrize("header, settings", [("key", HE_SETTINGS), ("name", FINAL)])
def test_settings_are_listed_with_their_defaults(header, settings):
    listed = 0
    for names, default, *_ in rows("reference/config.md", f"{header} \\| default"):
        names, values = re.findall(r"`(\w+)`", names), default.split(", ")
        for i, key in enumerate(names):
            shown = settings[key]
            shown = [shown] if not isinstance(shown, tuple) else shown
            given = values if len(names) == 1 else [values[i]]
            assert [str(yaml.safe_load(v)) for v in given] == [f"{v:g}" if isinstance(v, float) else str(v) for v in shown] or \
                [float(yaml.safe_load(v)) for v in given] == [float(v) for v in shown], key
            listed += 1
    assert listed >= 10


def test_messages_that_troubleshooting_explains_exist():
    """Every quoted message is in the code; "..." stands for what differs."""
    texts = []
    for f in Path(slidereg.__file__).parent.rglob("*.py"):
        for node in ast.walk(ast.parse(f.read_text())):
            if isinstance(node, ast.JoinedStr):
                texts.append("".join(v.value if isinstance(v, ast.Constant) else "\0" for v in node.values))
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                texts.append(re.sub(r"%(\(\w+\))?[-+.\d]*[sdfgr]", "\0", node.value))
    messages = [m for cells in rows("guide/troubleshooting.md", "message") for m in re.findall(r"`([^`]+)`", cells[0])]
    assert len(messages) > 20
    parts = lambda m: [p.strip(" ,;") for p in m.split("...") if len(p.strip(" ,;")) > 1]
    assert [m for m in messages if not any(all(p in t for p in parts(m)) for t in texts)] == []
