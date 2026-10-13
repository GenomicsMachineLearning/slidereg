import numpy as np

from slidereg.finalexport import KIND, relax_window

A, B = 1_000_007, 1_000_011            # large label ids: never renumbered


def test_deprecated_functions_warn_and_current_defaults():
    import inspect

    import pytest

    from slidereg import cli
    from slidereg.localrefine import refine_local
    from slidereg.nucleusreg import register_nuclei
    from slidereg.presets import get_preset

    with pytest.warns(DeprecationWarning, match="register-nuclei"):
        with pytest.raises(Exception):
            refine_local(None, None, None, None, None)
    assert inspect.signature(register_nuclei).parameters["stage2"].default is True
    assert get_preset("he_dapi").deprecated and not get_preset("he_dapi_affine").deprecated
    a = cli.build_parser().parse_args(["register-nuclei", "--fixed", "x", "--moving", "y", "--out", "o"])
    assert a.no_stage2 is False and "export-samples" in cli.DEPRECATED
