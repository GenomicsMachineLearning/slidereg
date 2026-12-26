"""Names of samples and images: files are named after them, and so are the parts of an export."""
from __future__ import annotations

import re

ELEMENTS = {"target", "xenium_dapi_stage2", "xenium_stains", "transcripts", "table", "xenium_protein_counts", "sample_polygon",
            *(f"{kind}_{state}{end}" for kind in ("cell", "nucleus") for state in ("stage2", "final") for end in ("", "_polygons"))}


def check_names(names, what="sample name"):
    """Raise a ValueError unless every name can also be the name of a file."""
    if bad := [n for n in names if not n.strip() or n != n.strip() or n.startswith(".") or re.search(r'[\\/:*?"<>|\x00-\x1f]', n)]:
        raise ValueError(f"{what} {', '.join(map(repr, bad))}: files are named after it, so it cannot be empty, begin with a dot, begin or "
                         'end with a space, or hold / \\ : * ? " < > |')


def check_image_names(names, xenium=None):
    """Raise a ValueError unless images can be exported under these names. ``xenium``: the name of the Xenium run (no other image
    may be called xenium)."""
    seen = {}
    for name in names:
        low = name.lower()
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            raise ValueError(f"{name!r} cannot name an image here: use letters, digits, _ . and -")
        if low in ELEMENTS or low.endswith("_protein") or (low == "xenium" and name != xenium):
            raise ValueError(f"{name!r} cannot name an image here: an export has another part with this name")
        if low in seen:
            raise ValueError(f"two images are named {seen[low]!r} and {name!r}; the names must differ in more than upper and lower case")
        seen[low] = name
