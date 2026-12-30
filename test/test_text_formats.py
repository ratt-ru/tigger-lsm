"""Save and load of sky models through the ASCII and BBS text formats"""
import math

import numpy
import pytest

from Tigger.Models import ModelClasses, SkyModel
from Tigger.Models.Formats import ASCII, BBS

ARCSEC = math.pi / 180 / 3600
FREQ0 = 1.4e9


def make_source(name, spi, shape=None, freq0=FREQ0, dec=-0.5, flux=2.0, **tags):
    return SkyModel.Source(name, ModelClasses.Position(0.1, dec), ModelClasses.Polarization(flux, 0, 0, 0),
                           shape=shape and ModelClasses.Gaussian(*shape),
                           spectrum=ModelClasses.SpectralIndex(spi, freq0), **tags)


SHAPE = 20 * ARCSEC, 10 * ARCSEC, math.radians(30)


@pytest.mark.parametrize("fmt", [ASCII, BBS])
@pytest.mark.parametrize("spi", [-0.7, [-0.7, -0.1], [-0.7, 0.0, 0.02]])
def test_round_trip(fmt, spi, tmp_path):
    """All sources come back with the same spectrum and shape, also next to a source with a single term"""
    filename = str(tmp_path / "model.txt")
    fmt.save(SkyModel.SkyModel(make_source("A", spi, SHAPE), make_source("B", -0.8, dec=-0.5001)), filename)
    loaded = fmt.load(filename)
    a, b = loaded.sources
    assert (a.name, b.name) == ("A", "B")
    assert a.spectrum.spi == pytest.approx(spi)
    assert b.spectrum.spi == pytest.approx(-0.8)
    assert a.spectrum.freq0 == FREQ0
    assert a.shape.getShape() == pytest.approx(SHAPE)
    assert b.shape is None
    # and once more, now with the format string that came with the file
    fmt.save(loaded, filename)
    assert fmt.load(filename).sources[0].spectrum.spi == pytest.approx(spi)


@pytest.mark.parametrize("fmt", [ASCII, BBS])
def test_numpy_scalars(fmt, tmp_path):
    """NumPy scalars are written as plain numbers"""
    filename = str(tmp_path / "model.txt")
    dtype = numpy.float64
    src = make_source("A", [dtype(-0.7), dtype(-0.1)], [dtype(x) for x in SHAPE], dtype(FREQ0), dtype(-0.5), dtype(2))
    fmt.save(SkyModel.SkyModel(src), filename)
    assert "float" not in open(filename).read()
    src, = fmt.load(filename).sources
    assert src.flux.I == 2
    assert src.pos.dec == pytest.approx(-0.5, abs=1e-7)
    assert src.spectrum.spi == pytest.approx([-0.7, -0.1])
    assert src.shape.getShape() == pytest.approx(SHAPE)


def test_ascii_numpy_tags(tmp_path):
    filename = str(tmp_path / "model.txt")
    ASCII.save(SkyModel.SkyModel(make_source("A", -0.7, r=numpy.float64(0.25))), filename)
    line = open(filename).read().split("\n")[1]
    assert set(line.split()[-1].split(",")) == {"r=0.25"}


def test_ascii_columns(tmp_path):
    """Columns for higher-order terms are only added if they are needed, and never to an explicit format"""
    filename = str(tmp_path / "model.txt")

    def header(spi, **kw):
        ASCII.save(SkyModel.SkyModel(make_source("A", spi)), filename, **kw)
        return open(filename).readline().strip()

    assert header(-0.7) == "#format: " + ASCII.DefaultDMSFormatString
    assert " spi spi2 spi3 rm " in header([-0.7, -0.1, 0.02])
    explicit = "name ra_d dec_d i spi freq0"
    assert header([-0.7, -0.1], format=explicit) == "#format: " + explicit
    assert ASCII.load(filename).sources[0].spectrum.spi == -0.7


def test_bbs_units(tmp_path):
    """The file has arcseconds, degrees, and spectral terms for a base-10 logarithm"""
    filename = str(tmp_path / "model.catalog")
    spi = [-0.7, -0.1, 0.02]
    src = make_source("A", spi, SHAPE)
    BBS.save(SkyModel.SkyModel(src), filename)
    line = [x for x in open(filename) if x.startswith("A,")][0]
    fields, terms = line[:line.index("[")], line[line.index("[") + 1:line.index("]")]
    assert "SpectralIndexDegree" not in open(filename).readline()  # refused by current makesourcedb
    assert fields.startswith("A, GAUSSIAN,")
    assert [float(x) for x in line[line.index("]") + 2:].split(",")] == pytest.approx([20, 10, 30])
    # evaluate the terms like makesourcedb documents it
    x = 1.7
    log = math.log10(x)
    expected = x ** sum(float(c) * log ** i for i, c in enumerate(terms.split(",")))
    assert src.spectrum.normalized_intensity(FREQ0 * x) == pytest.approx(expected)


def test_bbs_load_other_files(tmp_path):
    """Files in the styles of WSClean and of older makesourcedb versions"""
    filename = tmp_path / "model.catalog"
    filename.write_text("""\
# (Name, Type, Ra, Dec, I, SpectralIndex, LogarithmicSI, ReferenceFrequency='1.4e9', MajorAxis, MinorAxis, Orientation) = format
A, GAUSSIAN, 00:22:55.1, -28.38.52.4, 2.0, [-0.7, 0.23025850929940458], true, 1.5e9, 20, 10, 30
B, POINT, 00:22:56.1, -28.38.52.4, 1.0, [-0.7, -0.1], false, 1.5e9
C, POINT, 00:22:57.1, -28.38.52.4, 1.0, [], true, 1.5e9
""")
    a, b, c = BBS.load(str(filename)).sources
    assert a.spectrum.spi == pytest.approx([-0.7, 0.1])
    assert a.spectrum.freq0 == 1.5e9
    assert a.shape.getShape() == pytest.approx(SHAPE)
    assert b.spectrum is None and c.spectrum is None

    filename.write_text("""\
# (Name, Type, Ra, Dec, I, ReferenceFrequency='1.4e9', SpectralIndexDegree='0', SpectralIndex:0='0.0') = format
A, POINT, 00:22:55.1, -28.38.52.4, 2.0, , , -0.7
""")
    model = BBS.load(str(filename))
    assert model.sources[0].spectrum.spi == -0.7
    # a second term gets its own field
    model.sources[0].spectrum.spi = [-0.7, -0.1]
    BBS.save(model, str(filename))
    assert "SpectralIndex:1" in open(str(filename)).readline()
    assert BBS.load(str(filename)).sources[0].spectrum.spi == pytest.approx([-0.7, -0.1])
