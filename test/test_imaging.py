"""Tigger.Tools.Imaging: PSF fitting and restoring."""
import math

import numpy as np
import pytest
from astropy.io import fits

from Tigger.Tools import Imaging

DEG = math.pi / 180
ARCSEC = DEG / 3600
N = 65


def write_psf(path, fwhm_maj, fwhm_min, pa_deg, dec_deg=0.0, pix_arcsec=1.0):
    """Writes an elliptical Gaussian PSF (FWHM in arcsec, PA North through East) with negative sidelobes
    beyond its core, so that fitPsf's auto-cropping finds an edge."""
    s_maj, s_min = fwhm_maj / pix_arcsec / Imaging.FWHM, fwhm_min / pix_arcsec / Imaging.FWHM
    y, x = np.mgrid[0:N, 0:N] - N // 2
    east, north = -x, y  # RA increases to the left
    pa = pa_deg * DEG
    u = north * math.cos(pa) + east * math.sin(pa)
    v = -north * math.sin(pa) + east * math.cos(pa)
    image = np.exp(-0.5 * ((u / s_maj) ** 2 + (v / s_min) ** 2))
    image[image < 1e-3] = -1e-4
    hdr = fits.Header()
    axes = [("RA---SIN", 10.0, -pix_arcsec / 3600, N // 2 + 1), ("DEC--SIN", dec_deg, pix_arcsec / 3600, N // 2 + 1),
            ("STOKES", 1.0, 1.0, 1.0), ("FREQ", 1.4e9, 1e6, 1.0)]
    for i, (ctype, crval, cdelt, crpix) in enumerate(axes, 1):
        hdr[f"CTYPE{i}"], hdr[f"CRVAL{i}"], hdr[f"CDELT{i}"], hdr[f"CRPIX{i}"] = ctype, crval, cdelt, crpix
    fits.writeto(path, image[np.newaxis, np.newaxis].astype(np.float32), hdr)
    return str(path)


def fwhm_arcsec(sigma_rad):
    return sigma_rad * Imaging.FWHM / ARCSEC


def assert_pa(fitted_rad, expected_deg):
    """PAs of an ellipse are equivalent modulo 180 degrees."""
    assert abs(math.remainder(math.degrees(fitted_rad) - expected_deg, 180)) < 0.5


@pytest.mark.parametrize("pa", [0, 30, 120])
def test_fit_psf(tmp_path, pa):
    """Regression: gaussfitter2 called np.ndices, so PSF fitting (tigger-restore --psf) always crashed."""
    gmaj, gmin, grot = Imaging.fitPsf(write_psf(tmp_path / "psf.fits", 8, 4, pa))
    assert (fwhm_arcsec(gmaj), fwhm_arcsec(gmin)) == pytest.approx((8, 4), rel=1e-3)
    assert_pa(grot, pa)


def test_fit_psf_with_explicit_crop(tmp_path):
    gmaj, gmin, _ = Imaging.fitPsf(write_psf(tmp_path / "psf.fits", 6, 6, 0), cropsize=31)
    assert (fwhm_arcsec(gmaj), fwhm_arcsec(gmin)) == pytest.approx((6, 6), rel=1e-3)


@pytest.mark.xfail(strict=True, reason="fitPsf converts x sizes with FITSWCSpix.xscale, which is CDELT1/cos(dec)")
def test_fit_psf_away_from_the_equator(tmp_path):
    gmaj, gmin, _ = Imaging.fitPsf(write_psf(tmp_path / "psf.fits", 8, 4, 30, dec_deg=60))
    assert (fwhm_arcsec(gmaj), fwhm_arcsec(gmin)) == pytest.approx((8, 4), rel=1e-2)


def test_restore_with_fitted_psf(run_cli, tmp_path):
    psf = write_psf(tmp_path / "psf.fits", 8, 4, 30)
    out = tmp_path / "restored.fits"
    assert run_cli("tigger_restore", "-f", "--psf-file", psf, "3C147tmp.fits", "3C147-HI6.refmodel.lsm.html", out) == 0
    assert np.isfinite(fits.getdata(out)).all()


def test_fit_psf_rejects_2d_images(tmp_path):
    path = tmp_path / "flat.fits"
    fits.writeto(path, np.zeros((5, 5), np.float32))
    with pytest.raises(RuntimeError, match="illegal PSF shape"):
        Imaging.fitPsf(str(path))
