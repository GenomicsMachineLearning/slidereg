"""Sphinx configuration of the slidereg documentation. Build: python docs/build.py (see docs/README.md)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GITHUB = "https://github.com/YibiChen/slidereg"

project = "slidereg"
author = "slidereg authors"
copyright = "2026, slidereg authors"
release = version = re.search(r'"(.+)"', (ROOT / "src/slidereg/_version.py").read_text())[1]

extensions = ["myst_parser", "sphinx_copybutton"]
source_suffix = {".md": "markdown"}
exclude_patterns = ["_build", "README.md"]
myst_heading_anchors = 3                                    # links like page.md#a-heading, as on GitHub
suppress_warnings = ["misc.highlighting_failure"]
smartquotes = False                                         # "--option" in a sentence stays as it is

html_theme = "furo"
html_title = f"slidereg {release}"
html_static_path = ["_static"]
html_logo = "_static/logo.svg"
html_css_files = ["custom.css"]
html_theme_options = {
    "source_repository": GITHUB + "/",
    "source_branch": "master",
    "source_directory": "docs/",
}
copybutton_exclude = ".linenos, .gp, .go"


def lists_to_toctrees(app, docname, source):
    """index.md lists the pages as normal links, so that it reads well on GitHub. On the web pages each list becomes a toctree."""
    if docname != "index":
        return
    before, found, lists = source[0].partition("## All pages\n")
    toctree = lambda m: "\n".join(["```{toctree}", ":maxdepth: 1", f":caption: {m[1]}", "",
                                   *re.sub(r"- \[(.+?)\]\((.+?)\.md\)", r"\1 <\2>", m[2]).splitlines(), "```", ""])
    source[0] = before + found + re.sub(r"\*\*(.+?)\*\*\n\n((?:- \[.+\n)+)", toctree, lists)


def setup(app):
    app.connect("source-read", lists_to_toctrees)
