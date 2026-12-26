"""Arguments that several commands share."""
from __future__ import annotations

import argparse
import json

KINDS = ["xenium", "qptiff", "tiff"]


def channel(v):
    """Channel argument: an integer index, else a name or RGB spec."""
    if v is None:
        return None
    return int(v) if v.lstrip("-").isdigit() else v


def workers_parent():
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("--workers", type=int, default=None, metavar="N",
                   help="threads to use (default: SLURM_CPUS_PER_TASK, else PBS_CPUS, else all visible cores). Sets elastix's "
                        "thread count and the thread pools.")
    return p


def add_command(sub, name, run, help, workers=True):
    p = sub.add_parser(name, help=help, description=help, parents=[workers_parent()] if workers else [])
    p.set_defaults(run=run)
    return p


def add_image_args(p, which, required=True):
    p.add_argument(f"--{which}", required=required, help=f"{which} image: Xenium output folder, .qptiff, or any TIFF/OME-TIFF/SVS")
    p.add_argument(f"--{which}-kind", choices=KINDS, help="override the kind inferred from the path")
    p.add_argument(f"--{which}-channel", help="registration channel: a name or index, or hematoxylin|gray_inv|gray for RGB "
                   "(default: the nuclear stain)")
    p.add_argument(f"--{which}-px-um", type=float, help="pixel size (um/px) when the file has none (most H&E TIFFs)")


def add_mapping_args(p, geojson):
    p.add_argument("--mapping", help=f"CSV with the columns piece and sample_id: names the polygons of {geojson} by sample")
    p.add_argument("--allow-unverified", action="store_true", help="accept a --mapping with rows marked 'check' that nobody "
                   "has verified")


def named_values(items, option):
    """['he=0.25', 'codex=0.5'] -> {'he': '0.25', 'codex': '0.5'}"""
    out = {}
    for item in items or []:
        name, eq, value = item.partition("=")
        if not (name and eq and value):
            raise ValueError(f"{option} takes NAME=VALUE, got {item!r}")
        if name in out:
            raise ValueError(f"{option}: {name} is given twice")
        out[name] = value
    return out


def print_json(data):
    print(json.dumps(data, indent=1, default=float))
