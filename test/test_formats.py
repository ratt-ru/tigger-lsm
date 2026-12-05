"""Load/save round trips for every sky model format, and the format registry."""
import math

import numpy as np
import pytest

import Tigger
from Tigger.Models import ModelClasses
from Tigger.Models import Formats
from Tigger.Models.Formats import ASCII, BBS, AIPSCC
from conftest import ARCSEC, DEG, RA0, DEC0, make_small_model

ASCII_FORMAT = "name ra_d dec_d i q u v spi rm emaj_s emin_s pa_d freq0 tags..."
BBS_FORMAT_WITH_RM = ("Name, Type, Patch, Ra, Dec, I, Q, U, V, ReferenceFrequency, RotationMeasure, "
                      "SpectralIndexDegree='0', SpectralIndex:0='0.0', MajorAxis, MinorAxis, Orientation")


def by_name(model):
    return {src.name: src for src in model.sources}


def assert_same_sources(original, loaded, names=None, pos_tol=1e-9, flux_tol=1e-9):
    """Positions, Stokes I and shapes of the sources in `loaded` match `original` (optionally renamed)."""
    names = names or {name: name for name in by_name(original)}
    orig, new = by_name(original), by_name(loaded)
    assert sorted(new) == sorted(names.values())
    for oldname, newname in names.items():
        a, b = orig[oldname], new[newname]
        assert b.pos.ra == pytest.approx(a.pos.ra, abs=pos_tol)
        assert b.pos.dec == pytest.approx(a.pos.dec, abs=pos_tol)
        assert b.flux.I == pytest.approx(a.flux.I, rel=flux_tol)
        assert (b.shape is None) == (a.shape is None)
        if a.shape:
            assert (b.shape.ex, b.shape.ey) == pytest.approx((a.shape.ex, a.shape.ey), rel=1e-6)
            assert b.shape.pa == pytest.approx(a.shape.pa, abs=1e-6)


def test_registry_lists_all_formats():
    formats = Formats.listFormats()
    for name in ("Tigger", "ASCII", "BBS", "NEWSTAR", "AIPSCC", "AIPSCCFITS", "Gaul"):
        assert name in formats


@pytest.mark.parametrize("filename, expected", [
    ("model.lsm.html", "Tigger"),
    ("model.txt", "ASCII"),
    ("model.cat", "BBS"),
    ("model.MDL", "NEWSTAR"),
    ("model.gaul", "Gaul"),
    ("model.cc", "AIPSCC"),
])
def test_determine_format_from_extension(filename, expected):
    name, import_func, export_func, doc = Formats.determineFormat(filename)
    assert name == expected and callable(import_func)


def test_unknown_extension_is_not_resolved():
    assert Formats.determineFormat("model.unknown") == (None, None, None, None)
    with pytest.raises(TypeError, match="Cannot determine model format"):
        Formats.resolveFormat("model.unknown", None)


def test_resolve_format_checks_direction():
    """AIPSCC can be read but not written."""
    assert Formats.resolveFormat("model.cc", None, io="input")[0] == "AIPSCC"
    with pytest.raises(TypeError):
        Formats.resolveFormat("model.cc", None, io="output")
    assert Formats.resolveFormat("whatever", "BBS", io="output")[0] == "BBS"


def test_tigger_html_round_trip_preserves_everything(small_model, tmp_path):
    filename = tmp_path / "model.lsm.html"
    Tigger.save(small_model, str(filename), verbose=False)
    loaded = Tigger.load(str(filename), verbose=False)

    assert_same_sources(small_model, loaded)
    assert loaded.fieldCenter() == pytest.approx((RA0, DEC0))
    assert loaded.refFreq() == 1.4e9
    src = by_name(loaded)
    assert (src["A"].flux.Q, src["A"].flux.U) == (0.1, 0.2)
    assert isinstance(src["B"].flux, ModelClasses.PolarizationWithRM) and src["B"].flux.rm == 30.0
    assert src["A"].spectrum.spi == -0.7 and src["C"].spectrum.spi == -1.0
    assert src["A"].calibrator and src["C"].calibrator and src["D"].faint
    assert not getattr(src["B"], "calibrator", False)


def test_ascii_round_trip(small_model, tmp_path):
    filename = tmp_path / "model.txt"
    ASCII.save(small_model, str(filename), format=ASCII_FORMAT)
    assert filename.read_text().startswith("#format: " + ASCII_FORMAT)
    loaded = Tigger.load(str(filename), verbose=False)

    assert_same_sources(small_model, loaded)
    src = by_name(loaded)
    assert src["B"].flux.rm == 30.0
    assert src["A"].spectrum.spi == pytest.approx(-0.7)
    assert src["A"].calibrator and src["D"].faint


def test_ascii_load_parses_inline_format_and_sexagesimal_positions(tmp_path):
    filename = tmp_path / "model.txt"
    filename.write_text(
        "#format: name ra_h ra_m ra_s dec_d dec_m dec_s i spi freq0\n"
        "S1 05 42 36.0 +49 51 07.0 2.5 -0.8 1.4e9\n"
        "S2 05 42 00.0 -10 30 00.0 1.0 0 1.4e9\n"
        "# a comment line\n"
    )
    loaded = Tigger.load(str(filename), verbose=False)
    src = by_name(loaded)
    assert src["S1"].pos.ra == pytest.approx((5 + 42 / 60 + 36 / 3600) * 15 * DEG)
    assert src["S1"].pos.dec == pytest.approx((49 + 51 / 60 + 7 / 3600) * DEG)
    assert src["S2"].pos.dec == pytest.approx(-(10 + 30 / 60) * DEG)
    assert src["S1"].flux.I == 2.5 and src["S1"].spectrum.spi == -0.8


def test_ascii_save_defaults_to_the_dms_format(small_model, tmp_path):
    filename = tmp_path / "model.txt"
    ASCII.save(small_model, str(filename))
    assert filename.read_text().startswith("#format: " + ASCII.DefaultDMSFormatString)
    assert_same_sources(small_model, Tigger.load(str(filename), verbose=False), pos_tol=1e-6, flux_tol=1e-6)


def test_gaul_model_saves_to_ascii_without_explicit_format(data_dir, tmp_path):
    """Regression: gaul models carry an empty ASCII_Format, which used to fail with "illegal format string"."""
    model = Tigger.load(str(data_dir / "deep4.gaul"), verbose=False)
    filename = tmp_path / "deep4.txt"
    ASCII.save(model, str(filename))
    assert len(Tigger.load(str(filename), verbose=False)) == len(model)


def test_bbs_round_trip(small_model, tmp_path):
    filename = tmp_path / "model.cat"
    BBS.save(small_model, str(filename))
    loaded = Tigger.load(str(filename), verbose=False)

    assert_same_sources(small_model, loaded, pos_tol=1e-8)
    src = by_name(loaded)
    assert (src["A"].flux.Q, src["A"].flux.U) == pytest.approx((0.1, 0.2))
    assert src["A"].spectrum.spi == pytest.approx(-0.7)


def test_bbs_rotation_measure_needs_it_in_the_format(small_model, tmp_path):
    default, with_rm = tmp_path / "default.cat", tmp_path / "rm.cat"
    BBS.save(small_model, str(default))
    BBS.save(small_model, str(with_rm), format=BBS_FORMAT_WITH_RM)
    assert not hasattr(by_name(Tigger.load(str(default), verbose=False))["B"].flux, "rm")
    assert by_name(Tigger.load(str(with_rm), verbose=False))["B"].flux.rm == pytest.approx(30.0)


def test_bbs_load_rejects_file_without_format_line(tmp_path):
    filename = tmp_path / "bad.cat"
    filename.write_text("A, POINT, 05:42:36.0, +49.51.07.0, 1.0\n")
    with pytest.raises(ValueError, match="format specification"):
        BBS.load(str(filename))


def test_newstar_round_trip(small_model, tmp_path):
    """NEWSTAR stores float32 values and renames sources N<id>, in model order."""
    filename = tmp_path / "model.MDL"
    Tigger.save(small_model, str(filename), verbose=False)
    loaded = Tigger.load(str(filename), verbose=False)

    renames = {name: f"N{i + 1}" for i, name in enumerate("ABCDE")}
    assert_same_sources(small_model, loaded, names=renames, pos_tol=1e-6, flux_tol=1e-6)
    assert loaded.fieldCenter() == pytest.approx((RA0, DEC0))
    src = by_name(loaded)
    assert src["N1"].flux.Q == pytest.approx(0.1) and src["N1"].flux.U == pytest.approx(0.2)
    assert src["N2"].flux.rm == pytest.approx(30.0)
    assert src["N1"].spectrum.spi == pytest.approx(-0.7)


def test_newstar_load_rejects_other_files(data_dir):
    with pytest.raises(TypeError, match="NEWSTAR"):
        Tigger.Models.Formats.NEWSTAR.load(str(data_dir / "deep4.gaul"))


def test_aipscc_text_load(tmp_path):
    """An AIPS clean-component list gives offsets in arcsec from a centre that must be supplied."""
    filename = tmp_path / "model.cc"
    filename.write_text(
        "  Comp #   Delta-X (arcsec)   Delta-Y (arcsec)   Flux (Jy)   Total (Jy)\n"
        "       1        0.0                0.0              1.5         1.5\n"
        "       2       10.0              -20.0              0.5         2.0\n"
        "     garbage line\n"
    )
    with pytest.raises(ValueError, match="centre"):
        AIPSCC.load(str(filename))
    model = AIPSCC.load(str(filename), center=(RA0, DEC0))
    src = by_name(model)
    assert sorted(src) == ["cc1", "cc2"]
    assert (src["cc1"].pos.ra, src["cc1"].pos.dec) == pytest.approx((RA0, DEC0))
    assert src["cc2"].flux.I == 0.5
    assert src["cc2"].pos.dec < DEC0 and src["cc2"].pos.ra > RA0
    # the position itself is exact: 10" east, 20" south of the centre
    assert Tigger.Coordinates.angular_dist_pos_angle(RA0, DEC0, src["cc2"].pos.ra, src["cc2"].pos.dec)[0] == \
        pytest.approx(math.hypot(10, 20) * ARCSEC, rel=1e-6)


@pytest.mark.xfail(strict=True, reason="Projection.SinWCS l is too large by 1/cos(dec0): FITSWCSpix.xscale is "
                                       "computed from the change in RA per pixel rather than CDELT1")
def test_aipscc_radial_distance(tmp_path):
    filename = tmp_path / "model.cc"
    filename.write_text("2 10.0 -20.0 0.5 2.0\n")
    src = AIPSCC.load(str(filename), center=(RA0, DEC0)).sources[0]
    assert src.r == pytest.approx(math.hypot(10, 20) * ARCSEC, rel=1e-4)


def test_gaul_load(data_dir):
    model = Tigger.load(str(data_dir / "deep4.gaul"), verbose=False)
    assert len(model) == 38
    assert all(src.flux.I > 0 for src in model.sources)
    assert model.refFreq() is not None


def test_load_reference_model(refmodel):
    assert len(refmodel) == 325
    brightest = max(refmodel.sources, key=lambda src: src.brightness())
    assert brightest.name == "A0"
    assert {src.typecode for src in refmodel.sources} >= {"pnt"}


def test_model_save_method_uses_extension(small_model, tmp_path):
    filename = tmp_path / "copy.lsm.html"
    small_model.save(str(filename), verbose=False)
    assert len(Tigger.load(str(filename), verbose=False)) == 5


def test_brightness_prefers_apparent_flux():
    model = make_small_model()
    src = by_name(model)["A"]
    assert src.brightness() == 10.0
    src.setAttribute("Iapp", 3.0)
    assert src.brightness() == 3.0


def test_spectral_index_normalized_intensity():
    spectrum = ModelClasses.SpectralIndex(-0.7, 1.4e9)
    assert spectrum.normalized_intensity(1.4e9) == 1
    assert spectrum.normalized_intensity(2.8e9) == pytest.approx(2 ** -0.7)
    curved = ModelClasses.SpectralIndex([-0.7, 0.1], 1.4e9)
    assert curved.normalized_intensity(2.8e9) == pytest.approx(2 ** (-0.7 + 0.1 * np.log(2)))
