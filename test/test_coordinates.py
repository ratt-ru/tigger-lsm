"""Tigger.Coordinates: sexagesimal formatting, spherical geometry and projections."""
import math

import numpy as np
import pytest
from astropy.io import fits

from Tigger import Coordinates
from Tigger.Coordinates import DEG, Projection
from conftest import ARCSEC, DEC0, RA0


def test_ra_hms():
    assert Coordinates.ra_hms(0) == (0, 0, 0)
    h, m, s = Coordinates.ra_hms((5 + 42 / 60 + 36.5 / 3600) * 15 * DEG)
    assert (h, m) == (5, 42) and s == pytest.approx(36.5)
    assert Coordinates.ra_hms(-15 * DEG)[0] == 23  # wraps into [0, 24h)


def test_dec_sdms_keeps_sign_of_small_negative_declinations():
    assert Coordinates.dec_sdms(-0.5 * DEG)[0] == "-"
    sign, d, m, s = Coordinates.dec_sdms(-(10 + 30 / 60 + 15 / 3600) * DEG)
    assert (sign, d, m) == ("-", 10, 30) and s == pytest.approx(15)
    assert Coordinates.dec_sdms(49.5 * DEG)[:3] == ("+", 49, 30)


def test_radec_string():
    text = Coordinates.radec_string((5 + 42 / 60 + 36 / 3600) * 15 * DEG, (49 + 51 / 60 + 7 / 3600) * DEG)
    assert text.startswith("5h42m36") and "+49" in text and "51" in text


@pytest.mark.parametrize("ra2, dec2, dist, pa", [
    (RA0, DEC0 + 1 * DEG, 1 * DEG, 0),             # due north
    (RA0, DEC0 - 1 * DEG, 1 * DEG, math.pi),       # due south
    (RA0 + 0.1 * DEG / math.cos(DEC0), DEC0, 0.1 * DEG, math.pi / 2),   # east (approximately)
])
def test_angular_dist_pos_angle(ra2, dec2, dist, pa):
    d, p = Coordinates.angular_dist_pos_angle(RA0, DEC0, ra2, dec2)
    assert d == pytest.approx(dist, rel=1e-3)
    # (east is only approximately PA 90: meridians converge, by 0.06 deg here)
    assert abs(math.remainder(p - pa, 2 * math.pi)) < 2e-3


def test_angular_dist_pos_angle2_agrees():
    ra2, dec2 = RA0 + 0.3 * DEG, DEC0 - 0.2 * DEG
    d1, p1 = Coordinates.angular_dist_pos_angle(RA0, DEC0, ra2, dec2)
    d2, p2 = Coordinates.angular_dist_pos_angle2(RA0, DEC0, ra2, dec2)
    assert d2 == pytest.approx(d1, rel=1e-9)
    assert abs(math.remainder(p2 - p1, 2 * math.pi)) < 1e-9


def test_angular_dist_is_symmetric_and_zero_on_self():
    assert Coordinates.angular_dist_pos_angle(RA0, DEC0, RA0, DEC0)[0] == pytest.approx(0, abs=1e-12)
    a = Coordinates.angular_dist_pos_angle(RA0, DEC0, 1.0, 0.2)[0]
    b = Coordinates.angular_dist_pos_angle(1.0, 0.2, RA0, DEC0)[0]
    assert a == pytest.approx(b)


def image_header(dec_deg, cdelt_deg=1 / 1800, n=101):
    hdr = fits.Header()
    hdr["NAXIS"], hdr["NAXIS1"], hdr["NAXIS2"] = 2, n, n
    hdr["CTYPE1"], hdr["CRVAL1"], hdr["CDELT1"], hdr["CRPIX1"] = "RA---SIN", RA0 / DEG, -cdelt_deg, n // 2 + 1
    hdr["CTYPE2"], hdr["CRVAL2"], hdr["CDELT2"], hdr["CRPIX2"] = "DEC--SIN", dec_deg, cdelt_deg, n // 2 + 1
    return hdr


def test_get_wcs_info_finds_axes():
    wcs, refpix, refsky, ra_axis, dec_axis = Coordinates.get_wcs_info(image_header(30))
    assert (ra_axis, dec_axis) == (0, 1)
    assert refsky[0] == pytest.approx(RA0 / DEG) and refsky[1] == pytest.approx(30)


def test_fits_wcs_pix_round_trip():
    """Regression: with an integer CRPIX (as in the test images), radec() truncated fractional pixels."""
    proj = Projection.FITSWCSpix(image_header(DEC0 / DEG))
    assert proj.has_projection()
    x0, y0 = proj.lm(RA0, DEC0)
    assert (x0, y0) == pytest.approx((50, 50), abs=1e-6)  # 0-based reference pixel
    ra, dec = RA0 + 0.01 * DEG, DEC0 - 0.02 * DEG
    assert proj.radec(*proj.lm(ra, dec)) == pytest.approx((ra, dec), abs=1e-10)


def test_fits_wcs_pix_vectorised_lm_matches_scalar():
    proj = Projection.FITSWCSpix(image_header(DEC0 / DEG))
    ras = np.array([RA0, RA0 + 0.01 * DEG, RA0 - 0.02 * DEG])
    decs = np.array([DEC0, DEC0 + 0.01 * DEG, DEC0 - 0.01 * DEG])
    xs, ys = proj.lm(ras, decs)
    for ra, dec, x, y in zip(ras, decs, xs, ys):
        assert (x, y) == pytest.approx(proj.lm(ra, dec))


def test_fits_wcs_pix_without_celestial_axes_falls_back_to_pixels(capsys):
    hdr = fits.Header()
    hdr["NAXIS"], hdr["NAXIS1"], hdr["NAXIS2"] = 2, 10, 10
    proj = Projection.FITSWCSpix(hdr)
    assert not proj.has_projection()
    assert "falling back to pixel coordinates" in capsys.readouterr().out


def test_fits_wcs_pix_yscale_is_cdelt2():
    proj = Projection.FITSWCSpix(image_header(DEC0 / DEG, cdelt_deg=1 / 1800))
    assert proj.yscale == pytest.approx(DEG / 1800, rel=1e-3)


@pytest.mark.xfail(strict=True, reason="FITSWCSpix.xscale is the change in RA per pixel, i.e. CDELT1/cos(dec), "
                                       "rather than the angular pixel size CDELT1")
@pytest.mark.parametrize("dec_deg", [30, 60])
def test_fits_wcs_pix_xscale_is_cdelt1(dec_deg):
    proj = Projection.FITSWCSpix(image_header(dec_deg, cdelt_deg=1 / 1800))
    assert abs(proj.xscale) == pytest.approx(DEG / 1800, rel=1e-3)


def test_sin_wcs_m_is_direction_cosine():
    proj = Projection.SinWCS(RA0, DEC0)
    assert proj.lm(RA0, DEC0) == pytest.approx((0, 0), abs=1e-12)
    l, m = proj.lm(RA0, DEC0 + 20 * ARCSEC)
    assert l == pytest.approx(0, abs=1e-12)
    assert m == pytest.approx(math.sin(20 * ARCSEC), rel=1e-3)


@pytest.mark.xfail(strict=True, reason="SinWCS inherits FITSWCSpix.xscale, so l is too large by 1/cos(dec0)")
def test_sin_wcs_l_is_direction_cosine():
    proj = Projection.SinWCS(RA0, DEC0)
    l, m = proj.lm(RA0 + 20 * ARCSEC / math.cos(DEC0), DEC0)
    assert l == pytest.approx(math.sin(20 * ARCSEC), rel=1e-3)


def test_projections_compare_by_parameters():
    a, b, c = Projection.SinWCS(RA0, DEC0), Projection.SinWCS(RA0, DEC0), Projection.SinWCS(RA0, DEC0 + DEG)
    assert a == b and not (a != b)
    assert a != c
