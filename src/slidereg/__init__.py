"""slidereg: nucleus-level registration of whole-slide images (Xenium, CODEX, H&E) and the final registered export.

One workflow: ``register_nuclei`` (affine -> coarse B-spline -> fine B-spline) -> ``export_final`` (cell refinement,
masks, transcripts, protein, QC, SpatialData archive).

Convention: ``fixed`` is the reference image (Xenium), ``moving`` is the image that is mapped onto it (H&E or CODEX), both
in physical um (edge-based: pixel (0, 0) spans [0, px]). The transform T maps *fixed* um to *moving* um, so it serves both
point/polygon transfer (fixed -> moving) and resampling a moving image into the fixed frame.
"""
import os

from .parallel import default_workers, set_workers                                # noqa: E402

# ITK/elastix default to every visible core, which is far slower than a scheduler allocation, and
# itk.elastix_registration_method(number_of_threads=...) segfaults in some installs. Set the
# thread count through the environment, before itk is imported (an explicit value set by the user
# in the environment wins).
os.environ.setdefault("ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS", str(default_workers()))

from .image import Level, robust_normalise                                       # noqa: E402
from .loaders import Image, load_level, open_pyramid                                        # noqa: E402
from .presets import Preset, get_preset, list_presets                             # noqa: E402
from .transform import DisplacementField                                          # noqa: E402
from .register import RegistrationResult, load_result, register, register_paths   # noqa: E402
from .samples import register_samples, stitch, compose_field                      # noqa: E402
from .apply import load_xenium_polygons                                           # noqa: E402
from .archive import open_zarr_targz, clear_zarr_cache, build_zarr_targz          # noqa: E402
from .nucleusreg import register_nuclei                                           # noqa: E402
from .codexreg import register_codex_two_stage                                    # noqa: E402
from .cellanchor import run_cell_anchor, evaluate_independent                     # noqa: E402
from .finalexport import export_final                                             # noqa: E402
from .tissues import edit_tissues, segment_tissues                                # noqa: E402
from .mapping import apply_mapping, map_tissues                                   # noqa: E402

__version__ = "0.3.0"
__all__ = [
    "Level", "robust_normalise", "load_level",
    "register_nuclei", "register_codex_two_stage", "run_cell_anchor", "evaluate_independent", "export_final",
    "segment_tissues", "edit_tissues", "map_tissues", "apply_mapping",
    "open_zarr_targz", "clear_zarr_cache", "build_zarr_targz",
    "load_result", "RegistrationResult", "register", "register_paths", "register_samples", "stitch", "compose_field", "DisplacementField", "load_xenium_polygons", "open_pyramid", "Image",
    "Preset", "get_preset", "list_presets", "default_workers", "set_workers",
]
