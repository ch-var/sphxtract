"""Tests on synthetic SPHEREx-like cutouts (no network access needed)."""
import numpy as np
from astropy.io import fits

from sphxtract.fitsio import parse_hdus
from sphxtract.photometry import PhotometryConfig, measure
from sphxtract.wavelength import wavelength_at

PIX = 6.15 / 3600.0
N = 31
RA, DEC = 150.0, 2.0


def _header():
    h = fits.Header()
    h["CTYPE1"], h["CTYPE2"] = "RA---TAN", "DEC--TAN"
    h["CRPIX1"] = h["CRPIX2"] = (N + 1) / 2
    h["CRVAL1"], h["CRVAL2"] = RA, DEC
    h["CDELT1"], h["CDELT2"] = -PIX, PIX
    h["PC1_1"], h["PC1_2"], h["PC2_1"], h["PC2_2"] = 1.0, 0.0, 0.0, 1.0
    h["CRPIX1W"] = h["CRPIX2W"] = 1.0
    h["CRVAL1W"] = h["CRVAL2W"] = 0.0
    h["CDELT1W"] = h["CDELT2W"] = 1.0
    h["MJD-AVG"] = 61000.5
    return h


def _wave_table(wav=2.0, bw=0.03):
    X = np.arange(0.0, 64.0, 8.0)
    Y = np.arange(0.0, 64.0, 8.0)
    V = np.zeros((len(Y), len(X), 2))
    V[..., 0], V[..., 1] = wav, bw
    return X, Y, V


def _hdus(image, flags=None, var=None):
    h = _header()
    flags = np.zeros(image.shape, dtype=">i4") if flags is None else flags.astype(">i4")
    var = np.full(image.shape, 1e-4, dtype=">f4") if var is None else var.astype(">f4")
    hl = fits.HDUList([fits.PrimaryHDU(),
                       fits.ImageHDU(image.astype(">f4"), header=h, name="IMAGE"),
                       fits.ImageHDU(flags, name="FLAGS"),
                       fits.ImageHDU(var, name="VARIANCE")])
    import io
    b = io.BytesIO()
    hl.writeto(b)
    return parse_hdus(b.getvalue(), 4)


def _to_mjy():
    return (PIX * np.pi / 180) ** 2 * 1e9


def test_parse_partial_fits():
    hdus = _hdus(np.zeros((N, N)))
    assert len(hdus) == 4 and hdus[1][0]["NAXIS1"] == N


def test_wavelength_lookup():
    w, b = wavelength_at(_wave_table(2.5, 0.04), _header(), 10.3, 20.7)
    assert np.isclose(w, 2.5) and np.isclose(b, 0.04)


def test_flat_background_gives_zero_flux():
    res = measure(_hdus(np.full((N, N), 3.0)), _wave_table(), RA, DEC)
    assert np.isclose(res["bkg_mJy_pix"], 3.0 * _to_mjy())
    assert abs(res["f1"]) < 1e-9 and abs(res["f2"]) < 1e-9


def test_point_source_flux_recovered():
    """A compact source well inside the small aperture is recovered by both apertures."""
    img = np.full((N, N), 1.0)
    c = (N - 1) // 2
    img[c, c] += 100.0                    # all the source flux in the central pixel
    res = measure(_hdus(img), _wave_table(), RA, DEC)
    expected = 100.0 * _to_mjy()
    assert np.isclose(res["f1"], expected, rtol=1e-6)
    assert np.isclose(res["f2"], expected, rtol=1e-6)
    assert res["badfrac1"] == 0


def test_masked_pixels_are_reported_and_corrected():
    """With a flat source, masking a pixel inside the aperture leaves the flux unchanged
    (the masked area is scaled up) and is reported as badfrac."""
    img = np.full((N, N), 1.0)
    c = (N - 1) // 2
    yy, xx = np.mgrid[0:N, 0:N]
    img[np.hypot(xx - c, yy - c) < 4] += 5.0
    ref = measure(_hdus(img), _wave_table(), RA, DEC)
    flags = np.zeros((N, N), dtype=np.int64)
    flags[c, c + 1] = 1                   # bit 0 is a bad-pixel bit
    res = measure(_hdus(img, flags=flags), _wave_table(), RA, DEC)
    assert 0 < res["badfrac1"] < 0.2
    assert np.isclose(res["f1"], ref["f1"], rtol=1e-6)


def test_custom_apertures():
    cfg = PhotometryConfig(apertures=(1.0, 2.0, 4.0), r_in=6.0, r_out=9.0)
    res = measure(_hdus(np.full((N, N), 2.0)), _wave_table(), RA, DEC, cfg)
    assert {"f1", "f2", "f3"} <= set(res)
