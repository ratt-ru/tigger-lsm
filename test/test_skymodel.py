"""SkyModel / Source / ModelClasses API."""
import copy
import math

import pytest

from Tigger.Models import ModelClasses, SkyModel
from conftest import ARCSEC, DEC0, RA0


def names(sources):
    return [src.name for src in sources]


@pytest.mark.parametrize("selection, expected", [
    (None, ["A", "B", "C", "D", "E"]),
    ("all", ["A", "B", "C", "D", "E"]),
    ("A C", ["A", "C"]),
    ("A,C", ["A", "C"]),
    (":2", ["A", "B"]),            # the 2 brightest
    ("2:", ["C", "D", "E"]),
    ("1:3", ["B", "C"]),
    ("-:2", ["C", "D", "E"]),      # all but the 2 brightest
    ("!A", ["B", "C", "D", "E"]),  # leading negation starts from all sources
    ("all -B -E", ["A", "C", "D"]),
    ("=calibrator", ["A", "C"]),
    ("all !=calibrator", ["B", "D", "E"]),
    ("=faint B", ["B", "D"]),
])
def test_source_subset_selection(small_model, selection, expected):
    """Results come back sorted by decreasing brightness."""
    assert names(small_model.getSourceSubset(selection)) == expected


def test_indexing_and_lookup(small_model):
    assert len(small_model) == 5
    assert small_model["C"].name == "C"
    assert small_model[0].name == "A"
    assert names(small_model[1:3]) == ["B", "C"]
    assert names(iter(small_model)) == ["A", "B", "C", "D", "E"]
    with pytest.raises(KeyError):
        small_model.findSource("nope")
    with pytest.raises(TypeError):
        small_model[1.5]
    with pytest.raises(TypeError):
        small_model["A"] = None


def test_add_and_set_sources(small_model):
    extra = SkyModel.Source("F", ModelClasses.Position(RA0, DEC0 + 600 * ARCSEC), ModelClasses.Flux(0.1))
    small_model.addSources([extra])
    assert len(small_model) == 6 and small_model["F"] is extra
    small_model.setSources(small_model.sources[:2])
    assert names(small_model) == ["A", "B"]
    with pytest.raises(KeyError):
        small_model.findSource("C")


def test_sources_near(small_model):
    near = small_model.getSourcesNear(RA0, DEC0, tolerance=90 * ARCSEC)
    assert sorted(names(near)) == ["A", "B"]


def test_field_center_and_ref_freq(small_model):
    assert small_model.hasFieldCenter()
    assert small_model.fieldCenter() == pytest.approx((RA0, DEC0))
    small_model.setFieldCenter(1.0, 0.5)
    assert small_model.fieldCenter() == (1.0, 0.5)
    assert small_model.refFreq() == 1.4e9
    small_model.setPrimaryBeam("cos(r)")
    assert small_model.primaryBeam() == "cos(r)"


def test_tags_are_collected_from_sources(small_model):
    src = small_model["A"]
    assert "calibrator" in src.getTagNames()
    assert dict(src.getTags())["calibrator"] is True
    assert {"calibrator", "faint"} <= set(small_model.tagnames)


def test_type_and_tag_groupings(small_model):
    small_model.initGroupings()
    assert small_model.getTypeGrouping("Gau").func(small_model["B"])
    assert not small_model.getTypeGrouping("Gau").func(small_model["A"])
    assert small_model.getTagGrouping("calibrator").func(small_model["A"])
    style = small_model.getSourcePlotStyle(small_model["A"])
    assert style is not None


def test_model_items_validate_attribute_types():
    with pytest.raises(TypeError, match="too few"):
        ModelClasses.Position(1.0)
    with pytest.raises(TypeError, match="too many"):
        ModelClasses.Flux(1.0, 2.0)
    with pytest.raises(TypeError, match="invalid type"):
        ModelClasses.Flux(object())
    with pytest.raises(TypeError, match="unknown parameters"):
        ModelClasses.Flux(1.0, bogus=1)


def test_sources_accept_extra_attributes():
    src = SkyModel.Source("X", ModelClasses.Position(0.0, 0.0), ModelClasses.Flux(1.0), custom=3, note="hi")
    assert (src.custom, src.note) == (3, "hi")
    assert {"custom", "note"} <= set(src.getTagNames())


def test_register_class_updates_allowed_types():
    """Regression: registerClass assigned AllowedTypesTuple as a local, so registered classes never reached it."""

    class CustomShape(ModelClasses.Shape):
        typecode = "Cst"

    CustomShape.registerClass()
    assert CustomShape in ModelClasses.AllowedTypesTuple
    assert ModelClasses.AllowedTypes["CustomShape"] is CustomShape


def test_rescale():
    flux = ModelClasses.Polarization(2.0, 0.2, 0.4, 0.0)
    flux.rescale(0.5)
    assert (flux.I, flux.Q, flux.U, flux.V) == (1.0, 0.1, 0.2, 0.0)
    plain = ModelClasses.Flux(3.0)
    plain.rescale(2)
    assert plain.I == 6.0


def test_copy_is_deep_by_default(small_model):
    src = small_model["A"]
    clone = src.copy()
    clone.flux.rescale(2)
    assert src.flux.I == 10.0 and clone.flux.I == 20.0
    shallow = src.copy(deep=False)
    assert shallow.flux is src.flux
    assert copy.deepcopy(src).flux is not src.flux


@pytest.mark.parametrize("expression, r, fq, expected", [
    ("max(cos(65*1e-9*fq*r)**6,.01)", 0.0, 1.4e9, 1.0),                      # NEWSTAR default, uses math.cos
    ("max(cos(65*1e-9*fq*r)**6,.01)", 0.005, 1.4e9, math.cos(65 * 1.4 * 0.005) ** 6),
    ("max(cos(65*1e-9*fq*r)**6,.01)", 0.02, 1.4e9, 0.01),                    # clipped at the floor
    ("exp(-(r/0.01)**2)", 0.01, 1e9, math.exp(-1)),
    ("1.0", 0.5, 1e9, 1.0),
])
def test_primary_beam_function(expression, r, fq, expected):
    """Regression: expressions were eval'd without math's names, so 'cos(...)' etc. failed since 2018."""
    assert SkyModel.primary_beam_function(expression)(r, fq) == pytest.approx(expected)


@pytest.mark.parametrize("expression", ["'text'", "1", "undefined_name(r)", "r +"])
def test_primary_beam_function_rejects_bad_expressions(expression):
    with pytest.raises(Exception):
        SkyModel.primary_beam_function(expression)


def test_gaussian_shape_errors_and_typecode():
    shape = ModelClasses.Gaussian(10 * ARCSEC, 5 * ARCSEC, math.pi / 4, ex_err=ARCSEC)
    assert shape.typecode == "Gau"
    src = SkyModel.Source("G", ModelClasses.Position(0.0, 0.0), ModelClasses.Flux(1.0), shape=shape)
    assert src.typecode == "Gau"
