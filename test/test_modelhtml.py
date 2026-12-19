import math
import os

import pytest

from Tigger.Models.Formats import ModelHTML
from Tigger.Models.Formats.ModelHTML import parse_value

HERE = os.path.dirname(os.path.abspath(__file__))


@pytest.mark.parametrize("text, expected", [
    ("2.0", 2.0),
    ("-0.7", -0.7),
    ("3", 3),
    ("'m000'", "m000"),
    ("True", True),
    ("None", None),
    ("(1+2j)", 1 + 2j),
    ("[1, -2.5, 'a']", [1, -2.5, "a"]),
    ("(0.1, -0.5)", (0.1, -0.5)),
    ("{'a': 1}", {"a": 1}),
    ("np.float64(20.000000000000004)", 20.000000000000004),
    ("numpy.int64(7)", 7),
    ("np.True_", True),
])
def test_parse_value_literals(text, expected):
    assert parse_value(text) == expected


def test_parse_value_non_finite():
    assert math.isnan(parse_value("nan"))
    assert parse_value("-inf") == -math.inf
    assert math.isnan(parse_value("np.float64(nan)"))


@pytest.mark.parametrize("text", [
    "1+1+1",
    "__import__('os').getcwd()",
    "open('x')",
    "np.load('x')",
    "ModelClasses",
])
def test_parse_value_refuses_code(text):
    with pytest.raises(ValueError):
        parse_value(text)


def _model():
    from Tigger.Models import ModelClasses, SkyModel
    sources = [
        SkyModel.Source("A", ModelClasses.Position(0.1, -0.5), ModelClasses.Polarization(2.0, 0, 0, 0),
                        spectrum=ModelClasses.SpectralIndex(-0.7, 1.4e9)),
        SkyModel.Source("B", ModelClasses.Position(0.11, -0.49), ModelClasses.Polarization(0.5, 0.1, 0, 0),
                        shape=ModelClasses.Gaussian(1e-4, 5e-5, 0.5)),
    ]
    return SkyModel.SkyModel(*sources)


def test_load_save_roundtrip(tmp_path):
    out = str(tmp_path / "roundtrip.lsm.html")
    ModelHTML.save(_model(), out)
    again = ModelHTML.load(out)
    assert [src.name for src in again.sources] == ["A", "B"]
    a, b = again.sources
    assert (a.pos.ra, a.pos.dec, a.flux.I, a.spectrum.spi) == (0.1, -0.5, 2.0, -0.7)
    assert (b.flux.Q, b.shape.ex, b.shape.ey, b.shape.pa) == (0.1, 1e-4, 5e-5, 0.5)


def test_load_does_not_execute_mdlval(tmp_path):
    out = tmp_path / "model.lsm.html"
    ModelHTML.save(_model(), str(out))
    marker = tmp_path / "executed"
    src = out.read_text()
    crafted = src.replace('mdlval="', 'mdlval="__import__(\'pathlib\').Path(%r).touch() or ' % str(marker), 1)
    assert crafted != src
    out.write_text(crafted)
    ModelHTML.load(str(out))
    assert not marker.exists()
