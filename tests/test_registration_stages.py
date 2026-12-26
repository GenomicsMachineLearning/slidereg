import pytest

from slidereg.registration.presets import get_preset, list_presets
from slidereg.registration.stages import (Affine, BSpline, Rigid, apply_overrides, physical_factors,
                             stages_from_dicts)


def _po():
    import itk
    return itk.ParameterObject.New()


def test_physical_factors_reach_coarsest():
    assert physical_factors(0.85, 50.0) == (64, 32, 16, 8, 4, 2, 1)
    assert physical_factors(1.7, 50.0)[0] * 1.7 >= 50.0
    assert physical_factors(100.0, 50.0) == (1,)


@pytest.mark.slow
def test_affine_map():
    m = Affine(iters=77, bins=16, extra={"MaximumStepLength": 2}).to_parameter_map(_po(), 0.85)
    assert m["Transform"] == ("AffineTransform",)
    assert m["MaximumNumberOfIterations"] == ("77",)
    assert m["NumberOfHistogramBins"] == ("16",)
    assert m["MaximumStepLength"] == ("2",)
    assert m["AutomaticTransformInitialization"] == ("true",)
    assert int(m["NumberOfResolutions"][0]) == 7
    assert len(m["ImagePyramidSchedule"]) == 14


def test_only_first_linear_stage_initialises():
    m = Rigid().to_parameter_map(_po(), 1.0, first=False)
    assert "AutomaticTransformInitialization" not in m or m["AutomaticTransformInitialization"] != ("true",)


def test_bspline_map_penalty_toggle():
    m = BSpline(grid_um=60, bending_weight=2.0).to_parameter_map(_po(), 0.85)
    assert [float(v) for v in m["FinalGridSpacingInPhysicalUnits"]] == [60.0, 60.0]
    assert m["Metric"][1] == "TransformBendingEnergyPenalty" and float(m["Metric1Weight"][0]) == 2.0
    m0 = BSpline(bending_weight=0).to_parameter_map(_po(), 0.85)
    assert len(m0["Metric"]) == 1


def test_overrides_by_kind_index_and_extra():
    st = [Affine(), BSpline()]
    out = apply_overrides(st, ["bspline.grid_um=60", "0.iters=512", "affine.extra.Foo=[1, 2]",
                               "affine.factors=[8, 4, 2, 1]"])
    assert out[1].grid_um == 60 and out[0].iters == 512
    assert out[0].extra == {"Foo": [1, 2]} and out[0].factors == (8, 4, 2, 1)
    assert st[1].grid_um == 125.0                       # input untouched
    with pytest.raises(ValueError):
        apply_overrides(st, ["bspline.nope=1"])
    with pytest.raises(ValueError):
        apply_overrides(st, ["rigid.iters=1"])


def test_stages_from_dicts_roundtrip():
    st = [Affine(coarsest_um=30.0), BSpline(grid_um=90.0)]
    back = stages_from_dicts([s.to_dict() for s in st])
    assert back == st
    with pytest.raises(ValueError):
        stages_from_dicts([{"kind": "affine", "bogus": 1}])


def test_presets():
    names = list_presets()
    assert set(names) == {"dapi_affine", "he_dapi_affine"}
    p = get_preset("he_dapi_affine")
    p.stages[0].coarsest_um = 1.0                       # copies are independent
    assert get_preset("he_dapi_affine").stages[0].coarsest_um == 100.0
    assert get_preset("dapi_affine").fixed_channel == "DAPI" and get_preset("dapi_affine").moving_channel == "DAPI"


def test_similarity_map_uses_the_similarity_transform():
    from slidereg.registration.stages import Similarity

    m = Similarity(iters=10).to_parameter_map(_po(), 1.7)
    assert m["Transform"] == ("SimilarityTransform",)
    assert m["MaximumNumberOfIterations"] == ("10",)
