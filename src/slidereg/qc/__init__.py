"""How good is a registration? Shifts in small windows (``windows``), contrast of nucleus outlines (``contrast``), pictures
(``figures``)."""
from .contrast import nuclear_contrast
from .windows import (fine_patch_qc, fine_summary, jacobian_at, local_shifts, overlay_window, qc_by_case, refine_translation,
                      run_fine_qc, shift_summary, tissue_centres, warp_level, window_pair)

__all__ = ["nuclear_contrast", "fine_patch_qc", "fine_summary", "jacobian_at", "local_shifts", "overlay_window", "qc_by_case",
           "refine_translation", "run_fine_qc", "shift_summary", "tissue_centres", "warp_level", "window_pair"]
