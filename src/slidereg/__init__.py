"""slidereg: nucleus-level registration of whole-slide images (Xenium, CODEX / IF, H&E, IHC) and the registered export.

=================  ==========================================================================================================
``core``           geometry shared by everything: orientations, displacement fields, transforms, polygons, thread counts
``io``             images of any kind as lazy pyramid levels, Xenium output folders, OME-TIFF, packed zarr archives
``tissue``         the tissue pieces of a slide with many samples: outline, correct, name
``registration``   one image pair down to single nuclei; any number of images at once
``refine``         small per-cell shifts on top of a registration
``qc``             how good is a registration: numbers and pictures
``export``         cells, transcripts, protein and images on one pixel grid; OME-TIFFs; Xenium Explorer
``cli``            the ``slidereg`` command
=================  ==========================================================================================================

Convention: ``fixed`` is the reference image and ``moving`` the one that is mapped onto it, both in physical um (edge-based:
pixel (0, 0) spans [0, px]). A transform T maps *fixed* um to *moving* um, so it serves both point and polygon transfer
(fixed -> moving) and resampling a moving image into the fixed frame.
"""
import os

from .core.parallel import default_workers, set_workers

# ITK/elastix default to every visible core, which is far slower than a scheduler allocation, and
# itk.elastix_registration_method(number_of_threads=...) segfaults in some installs. Set the
# thread count through the environment, before itk is imported (an explicit value set by the user
# in the environment wins).
os.environ.setdefault("ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS", str(default_workers()))

from ._version import __version__                                                                          # noqa: E402
from .core.field import DisplacementField                                                                  # noqa: E402
from .core.image import Level, robust_normalise                                                            # noqa: E402
from .core.result import RegistrationResult, load_result                                                   # noqa: E402
from .export.explorer import export_explorer                                                               # noqa: E402
from .export.final import export_final                                                                     # noqa: E402
from .export.registered import export_images, export_registered                                            # noqa: E402
from .io.archive import build_zarr_targz, clear_zarr_cache, open_zarr_targz                                # noqa: E402
from .io.images import Image, load_level, open_pyramid                                                     # noqa: E402
from .io.source import ImageSource, Pair                                                                   # noqa: E402
from .io.xenium import load_xenium_polygons                                                                # noqa: E402
from .registration.elastix import register, register_pair, register_paths                                  # noqa: E402
from .registration.folder import Registration, load_registration                                        # noqa: E402
from .registration.multi import register_images                                                         # noqa: E402
from .registration.nuclei import register_nuclei                                                           # noqa: E402
from .registration.nucleus_masks import segment_nuclei                                                     # noqa: E402
from .registration.presets import Preset, get_preset, list_presets                                         # noqa: E402
from .registration.samples import compose_field, register_pair_samples, register_samples, stitch           # noqa: E402
from .tissue.edit import edit_tissues                                                                      # noqa: E402
from .tissue.mapping import apply_mapping                                                                  # noqa: E402
from .tissue.propose import map_tissues                                                                    # noqa: E402
from .tissue.segment import segment_tissues                                                                # noqa: E402

__all__ = [
    # registration
    "register_images", "load_registration", "Registration", "register_nuclei", "segment_nuclei", "load_result", "RegistrationResult",
    "register", "register_pair", "register_paths", "register_pair_samples", "register_samples", "stitch", "compose_field",
    "DisplacementField", "Preset", "get_preset", "list_presets",
    # export
    "export_final", "export_registered", "export_images", "export_explorer",
    # tissue pieces
    "segment_tissues", "edit_tissues", "map_tissues", "apply_mapping",
    # reading
    "ImageSource", "Pair", "Image", "Level", "open_pyramid", "load_level", "robust_normalise", "load_xenium_polygons",
    "open_zarr_targz", "clear_zarr_cache", "build_zarr_targz",
    # threads
    "default_workers", "set_workers", "__version__",
]

from . import _compat                                                                                      # noqa: E402

__getattr__ = _compat.package_getattr                       # the names and module paths of slidereg 0.3
