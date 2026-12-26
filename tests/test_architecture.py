"""The parts of the package keep apart: imports go downwards only (docs/development/architecture.md)."""
import ast
from pathlib import Path

import slidereg

ROOT = Path(slidereg.__file__).parent
MAY_USE = dict(core=set(), io={"core"}, qc={"core", "io"}, refine={"core", "io", "qc", "registration"}, tissue={"core", "io"},
               registration={"core", "io", "qc"}, export={"core", "io", "qc", "refine"},
               cli={"core", "io", "qc", "refine", "tissue", "registration", "export", "example"})
ON_PURPOSE = {("registration/nuclei.py", "tissue"), ("registration/multi.py", "tissue"), ("export/final.py", "tissue"),
              ("export/registered.py", "registration")}


def imported_parts(file):
    """The sub-packages of slidereg that a module imports."""
    package = file.relative_to(ROOT).parts[:-1]
    for node in ast.walk(ast.parse(file.read_text())):
        if isinstance(node, ast.ImportFrom) and node.level:
            base = package[:len(package) - node.level + 1]
            names = [*base, *(node.module or "").split(".")] if node.module else [*base]
            yield from [names[0]] if names and names[0] else [a.name for a in node.names]


def test_imports_go_downwards():
    crossings = set()
    for part, allowed in MAY_USE.items():
        for file in (ROOT / part).glob("*.py"):
            crossings |= {(str(file.relative_to(ROOT)), other) for other in imported_parts(file) if other in MAY_USE and other not in {part, *allowed}}
    assert crossings == ON_PURPOSE
