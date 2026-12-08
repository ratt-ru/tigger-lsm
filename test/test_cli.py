"""The console scripts, run in-process via their main() functions."""
import builtins
import math

import numpy as np
import pytest
from astropy.io import fits

import Tigger
from Tigger.bin.tigger_convert import substitute_pattern
from Tigger.Models.Formats import ds9
from conftest import DEG

MODEL = "3C147-HI6.refmodel.lsm.html"
IMAGE = "3C147tmp.fits"


def load(path):
    return Tigger.load(str(path), verbose=False)


def flux_by_name(model):
    return {src.name: src.flux.I for src in model.sources}


# ---------------------------------------------------------------- tigger-restore

@pytest.fixture
def restored(run_cli, tmp_path):
    """Runs tigger-restore with extra options, returns the restored image minus the input image."""
    background = fits.getdata(IMAGE)

    def restore(*options, model=MODEL):
        out = tmp_path / f"restored{len(list(tmp_path.iterdir()))}.fits"
        assert run_cli("tigger_restore", "-f", *options, IMAGE, model, out) == 0
        return fits.getdata(out) - background

    return restore


def brightest_only_model(tmp_path, refmodel):
    model = refmodel
    model.setSources([max(model.sources, key=lambda src: src.brightness())])
    path = tmp_path / "brightest.lsm.html"
    Tigger.save(model, str(path), verbose=False)
    return path


def test_restore_num_sources_uses_the_brightest(restored, tmp_path, refmodel):
    """Regression: sources were sorted faintest-first, so -n N restored the N faintest."""
    np.testing.assert_allclose(restored("-n", 1), restored(model=brightest_only_model(tmp_path, refmodel)),
                               atol=1e-5)


def test_restore_scale_all_sources(restored):
    """Regression: -s ignored the factor and always scaled by 0.01."""
    np.testing.assert_allclose(restored("-s", "2"), 2 * restored(), rtol=1e-5, atol=1e-5)


def test_restore_scale_n_brightest(restored, tmp_path, refmodel):
    brightest = restored(model=brightest_only_model(tmp_path, refmodel))
    np.testing.assert_allclose(restored("-s", "3,1"), restored() + 2 * brightest, rtol=1e-5, atol=1e-4)


def test_restore_with_explicit_beam(restored):
    default, wide = restored(), restored("-b", "60")  # 60" circular beam, wider than the header's
    assert wide.sum() > default.sum()


def test_restore_refuses_to_overwrite(run_cli, tmp_path):
    out = tmp_path / "exists.fits"
    out.write_bytes(b"")
    assert run_cli("tigger_restore", IMAGE, MODEL, out) != 0


# ---------------------------------------------------------------- tigger-tag

@pytest.fixture
def model_copy(tmp_path, data_dir):
    path = tmp_path / "model.lsm.html"
    path.write_bytes((data_dir / MODEL).read_bytes())
    return path


def test_tag_by_name_and_remove(run_cli, model_copy):
    assert run_cli("tigger_tag", model_copy, "A0", "+hot", "level=int:3", "-f") == 0
    model = load(model_copy)
    tagged = [src.name for src in model.sources if getattr(src, "hot", False)]
    assert tagged == ["A0"] and model["A0"].level == 3

    assert run_cli("tigger_tag", model_copy, "A0", "/hot", "-f") == 0
    assert not hasattr(load(model_copy)["A0"], "hot")


def test_tag_by_comparison_with_units(run_cli, model_copy, refmodel):
    assert run_cli("tigger_tag", model_copy, "r<5m", "+inner", "-f") == 0
    expected = {src.name for src in refmodel.sources if src.r < 5 / 60 * DEG}
    assert {src.name for src in load(model_copy).sources if getattr(src, "inner", False)} == expected
    assert 0 < len(expected) < len(refmodel)


def test_tag_wildcard_to_separate_output(run_cli, model_copy, tmp_path):
    out = tmp_path / "out.lsm.html"
    assert run_cli("tigger_tag", model_copy, "A0?", "!faint", "-o", out, "-f") == 0
    sources = load(out).sources
    marked = {src.name for src in sources if hasattr(src, "faint")}
    assert marked == {"A0a", "A0b", "A0c", "A0d", "A0e", "A0f", "A0g", "A0h", "A0i"}
    assert all(src.faint is False for src in sources if src.name in marked)
    assert not any(hasattr(src, "faint") for src in load(model_copy).sources)  # input untouched


def test_tag_list_mode_changes_nothing(run_cli, model_copy, capsys):
    before = model_copy.read_bytes()
    assert run_cli("tigger_tag", model_copy, "A0", "-l") == 0
    assert "A0" in capsys.readouterr().out
    assert model_copy.read_bytes() == before


# ---------------------------------------------------------------- tigger-convert

def test_convert_select_by_flux(run_cli, tmp_path, refmodel):
    out = tmp_path / "bright.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "--select", "I>1", "-f") == 0
    assert sorted(flux_by_name(load(out))) == sorted(src.name for src in refmodel.sources if src.flux.I > 1)


def test_convert_remove_source_and_prefix(run_cli, tmp_path, refmodel):
    out = tmp_path / "out.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "--remove-source", "A0", "--prefix", "X_", "-f") == 0
    names = set(flux_by_name(load(out)))
    assert len(names) == len(refmodel) - 1
    assert "X_A0" not in names and all(name.startswith("X_") for name in names)


def test_convert_ref_freq(run_cli, tmp_path):
    out = tmp_path / "out.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "--ref-freq", "1000", "-f") == 0
    assert load(out).refFreq() == pytest.approx(1e9)


def test_convert_append(run_cli, tmp_path, refmodel):
    out = tmp_path / "both.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "--append", "deep4.gaul", "-f") == 0
    assert len(load(out)) == len(refmodel) + 38


def test_convert_primary_beam_expression_round_trip(run_cli, tmp_path, refmodel):
    """app-to-int divides by the beam gain, int-to-app multiplies by it again."""
    intrinsic, apparent = tmp_path / "int.lsm.html", tmp_path / "app.lsm.html"
    beam = "cos(min(65*fq*1e-9*r,1.0881))**6"
    assert run_cli("tigger_convert", MODEL, intrinsic, "--primary-beam", beam, "--app-to-int", "-f") == 0
    assert run_cli("tigger_convert", intrinsic, apparent, "--primary-beam", beam, "--int-to-app", "-f") == 0
    original, boosted, back = flux_by_name(refmodel), flux_by_name(load(intrinsic)), flux_by_name(load(apparent))
    assert all(boosted[name] >= original[name] for name in original)
    assert any(boosted[name] > 1.01 * original[name] for name in original)
    for name in original:
        assert back[name] == pytest.approx(original[name], rel=1e-6)


def test_convert_cluster_and_rename(run_cli, tmp_path, refmodel):
    out = tmp_path / "renamed.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "--rename", "--cluster-dist", "60", "-f") == 0
    model = load(out)
    assert len(model) == len(refmodel)
    assert all(src.name[0].isalpha() for src in model.sources)
    clusters = {src.cluster for src in model.sources}
    assert 1 < len(clusters) < len(refmodel)


def test_convert_refuses_to_overwrite_without_force(run_cli, tmp_path):
    out = tmp_path / "exists.lsm.html"
    out.write_text("")
    assert run_cli("tigger_convert", MODEL, out) != 0


def test_convert_conflicting_options(run_cli, tmp_path):
    assert run_cli("tigger_convert", MODEL, tmp_path / "x.lsm.html", "--app-to-int", "--int-to-app") != 0


def hide_module(monkeypatch, prefix):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == prefix or name.startswith(prefix + "."):
            raise ImportError(f"No module named {name!r} (hidden by test)")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


def test_convert_measures_center_without_casacore(run_cli, monkeypatch, tmp_path, capsys):
    hide_module(monkeypatch, "casacore")
    code = run_cli("tigger_convert", MODEL, tmp_path / "x.lsm.html", "-f", "--center", "j2000,5h42m36s,+49d51m07s")
    assert code == 1
    assert "astro-tigger-lsm[casacore]" in capsys.readouterr().out


def test_convert_degree_center_needs_no_casacore(run_cli, monkeypatch, tmp_path):
    hide_module(monkeypatch, "casacore")
    out = tmp_path / "x.lsm.html"
    assert run_cli("tigger_convert", MODEL, out, "-f", "--center", "85.5deg,49.9deg") == 0
    assert load(out).fieldCenter() == pytest.approx((85.5 * DEG, 49.9 * DEG))


def test_convert_fits_beam_without_cattery(run_cli, monkeypatch, tmp_path, capsys):
    hide_module(monkeypatch, "Cattery")
    code = run_cli("tigger_convert", MODEL, tmp_path / "x.lsm.html", "-f", "--primary-beam", "beam_$(xy)_$(reim).fits")
    assert code == 1
    assert "astro-tigger-lsm[beams]" in capsys.readouterr().out


@pytest.mark.parametrize("pattern, expected", [
    ("beam_$(xy)_$(reim).fits", "beam_xx_re.fits"),
    ("B_$(XY)_$REIM.fits", "B_XX_RE.fits"),
    ("B_$XY_$REIM.fits", "B_$XY_RE.fits"),  # "_" is a word character: $XY_ is not a substitution
    ("b_$(corr)_$realimag.fits", "b_xx_real.fits"),
    ("cost$$_$xy", "cost$_xx"),
    ("plain.fits", "plain.fits"),
])
def test_substitute_pattern(pattern, expected):
    subs = dict(corr="xx", xy="xx", CORR="XX", XY="XX", reim="re", REIM="RE", ReIm="Re",
                realimag="real", REALIMAG="REAL", RealImag="Real")
    assert substitute_pattern(pattern, **subs) == expected


# ---------------------------------------------------------------- ds9 regions / make-brick

def test_ds9_unknown_shape_raises_key_error(refmodel):
    """Regression: used to `raise("KeyError")`, which is itself a TypeError."""
    with pytest.raises(KeyError, match="unknown region shape"):
        ds9.LSM2Reg.src_to_reg(refmodel.sources[0], shape="hexagon")


def test_make_brick_adds_model_to_image(run_cli, tmp_path):
    image = tmp_path / "brick.fits"
    image.write_bytes(open(IMAGE, "rb").read())
    before = fits.getdata(image).copy()
    assert run_cli("tigger_make_brick", MODEL, image) == 0
    after = fits.getdata(image)
    assert after.shape == before.shape and not np.array_equal(after, before)
    assert math.isfinite(float(after.sum()))
