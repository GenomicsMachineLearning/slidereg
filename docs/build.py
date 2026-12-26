"""Build the documentation into docs/_build/html: python docs/build.py [--open]

Warnings are errors, so a broken link or a page that is in no table of contents stops the build."""
import subprocess
import sys
import webbrowser
from pathlib import Path

DOCS = Path(__file__).resolve().parent
OUT = DOCS / "_build" / "html"

failed = subprocess.run([sys.executable, "-m", "sphinx", "-b", "html", "-W", "--keep-going", "-q", str(DOCS), str(OUT)]).returncode
if failed:
    sys.exit(failed)
print(f"wrote {OUT / 'index.html'}")
if "--open" in sys.argv:
    webbrowser.open((OUT / "index.html").as_uri())
