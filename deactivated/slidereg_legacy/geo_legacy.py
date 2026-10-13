"""Functions moved out of slidereg.geo (not part of the workflow, not imported by the package)."""
from __future__ import annotations

import json
import logging
from pathlib import Path
import numpy as np
from slidereg.register import RegistrationResult


def write_cell_case_table(xenium_dir, geojson, out_parquet, in_px_um=XENIUM_PX_UM):
    """Write ``cell_id, case`` for every Xenium cell (``case`` is null outside all polygons).
    Returns the DataFrame."""
    cells = load_xenium_cells(xenium_dir)
    case, n_over = assign_points_to_polygons(cells.x_centroid, cells.y_centroid, geojson, in_px_um)
    import pandas as pd

    df = pd.DataFrame({"cell_id": cells.cell_id.values, "case": case})
    if n_over:
        log.warning("%d cells fall in more than one polygon; the first polygon in the file wins",
                    n_over)
    Path(out_parquet).parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out_parquet, index=False)
    inside = df.case.notna().mean()
    log.info("%s: %.1f%% of %d cells assigned to %d cases", Path(out_parquet).name, 100 * inside,
             len(df), df.case.nunique())
    return df


def transfer_geojson(path_in, path_out, res: RegistrationResult, in_unit="px",
                     in_px_um=XENIUM_PX_UM, to="px", px_um=None, max_edge_um=50.0, decimals=2,
                     xenium_dir=None):
    """Move every geometry of a GeoJSON file through the transform (fixed -> moving image).

    in_unit: 'px' (coordinates are pixels of the fixed image at ``in_px_um`` um/px, e.g. Xenium
             morphology pixels = 0.2125) or 'um'.
    to:      'px' (moving image pixels at ``px_um``, default scale0: what QuPath expects) or 'um'.
    max_edge_um: edges longer than this are subdivided before transforming, because the transform
             bends space and a long straight edge does not stay straight.
    xenium_dir: if given, report the fraction of its cells that fall inside the input polygons
             (a wrong ``in_unit`` shows up at once).
    Properties, feature order and extra keys are kept unchanged. Returns a report dict.
    """
    import shapely
    from shapely.geometry import mapping, shape

    from .apply import transform_points

    gj = json.loads(Path(path_in).read_text())
    scale = in_px_um if in_unit == "px" else 1.0
    report = dict(n_features=len(gj["features"]), in_unit=in_unit, to=to)
    if xenium_dir is not None:
        cells = load_xenium_cells(xenium_dir)
        case, _ = assign_points_to_polygons(cells.x_centroid, cells.y_centroid, gj, scale)
        frac = float((case != None).mean())                      # noqa: E711
        report["cell_coverage"] = frac
        log.info("%.1f%% of the %d Xenium cells fall inside the input polygons", 100 * frac,
                 len(cells))
        if frac < 0.9:
            log.warning("only %.1f%% of cells are inside the polygons. If they should cover most of "
                        "the tissue, check in_unit/in_px_um (currently %s, %g um per unit)",
                        100 * frac, in_unit, scale)
    n_before = n_after = 0
    for f in gj["features"]:
        g = shape(f["geometry"])
        n_before += len(shapely.get_coordinates(g))
        g = shapely.transform(g, lambda xy: xy * scale)             # to um
        if max_edge_um:
            g = shapely.segmentize(g, max_edge_um)
        xy = shapely.get_coordinates(g)
        n_after += len(xy)
        g = shapely.set_coordinates(g, np.round(transform_points(xy, res, to, px_um),
                                                decimals))
        new = json.loads(json.dumps(mapping(g)))
        for k, v in f["geometry"].items():                         # keep e.g. QuPath's "plane"
            new.setdefault(k, v)
        f["geometry"] = new
    report.update(vertices_before=n_before, vertices_after=n_after)
    Path(path_out).parent.mkdir(parents=True, exist_ok=True)
    Path(path_out).write_text(json.dumps(gj))
    log.info("wrote %s (%d features, %d -> %d vertices)", path_out, report["n_features"],
             n_before, n_after)
    return report
