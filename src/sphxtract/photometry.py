"""Aperture photometry on one SPHEREx image.

Fluxes are measured in circular apertures (default radii 1.5 and 3.0 pixels, i.e. 9.2 and
18.5 arcsec) around the source position. The background is the median of an annulus (default
6-9 pixels), clipped iteratively at three times the normalised median absolute deviation.
Pixels with any of the bad-pixel flag bits set are excluded; the aperture sum is scaled up by
the fraction of the aperture area that was masked, and that fraction is returned so that
heavily masked measurements can be rejected later.
"""
from dataclasses import dataclass, field

import numpy as np
from astropy.wcs import WCS

from .fitsio import image_array
from .wavelength import wavelength_at

# SPHEREx Level-2 FLAGS bits treated as bad (see the SPHEREx Explanatory Supplement).
DEFAULT_BAD_BITS = (0, 1, 2, 6, 7, 9, 10, 11, 15, 17, 19, 20, 22, 23, 24, 25, 26, 27, 28)


@dataclass
class PhotometryConfig:
    """Aperture radii and background annulus in pixels, and the flag bits treated as bad."""
    apertures: tuple = (1.5, 3.0)
    r_in: float = 6.0
    r_out: float = 9.0
    bad_bits: tuple = field(default=DEFAULT_BAD_BITS)
    subpixels: int = 5          # sub-sampling per axis for the aperture edge

    @property
    def bad_mask(self):
        return sum(1 << b for b in self.bad_bits)


def _clipped_background(values, nsig=3.0, niter=4, nmin=10):
    """Median and robust scatter of the annulus pixels after iterative clipping."""
    bk = values
    for _ in range(niter):
        med = np.median(bk)
        mad = 1.4826 * np.median(np.abs(bk - med))
        keep = bk[np.abs(bk - med) < nsig * mad]
        if keep.size < nmin:
            break
        bk = keep
    med = np.median(bk)
    return med, 1.4826 * np.median(np.abs(bk - med)), bk.size


def _aperture_weights(xx, yy, x0, y0, radius, nsub):
    """Fraction of each pixel inside a circle, from ``nsub`` x ``nsub`` sub-pixel samples."""
    offsets = (np.arange(nsub) - (nsub - 1) / 2) / nsub
    sel = np.hypot(xx - x0, yy - y0) < radius + 1
    w = np.zeros(xx.shape)
    for dx in offsets:
        for dy in offsets:
            w[sel] += (np.hypot(xx[sel] + dx - x0, yy[sel] + dy - y0) <= radius) / nsub ** 2
    return w


def measure(hdus, wave_table, ra, dec, config=PhotometryConfig()):
    """Measure one image.

    ``hdus`` is the list returned by :func:`sphxtract.fitsio.fetch_first_hdus` (primary, IMAGE,
    FLAGS, VARIANCE, ...). Returns a dict with the wavelength and bandwidth (micron), MJD, the
    background per pixel and, for each aperture ``k``, the flux ``f{k}``, its error ``e{k}`` (mJy)
    and the masked fraction ``badfrac{k}``; or ``None`` if the annulus has too few good pixels.
    """
    h = hdus[1][0]
    im = image_array(h, hdus[1][1])
    flags = image_array(hdus[2][0], hdus[2][1])
    var = image_array(hdus[3][0], hdus[3][1])

    x0, y0 = WCS(h).all_world2pix([[ra, dec]], 1)[0]          # 1-based pixel position
    wav, bw = wavelength_at(wave_table, h, x0, y0)

    # pixel solid angle (sr); images are in MJy/sr, so flux [mJy] = sum * sr * 1e9
    cd = np.array([[h["PC1_1"], h["PC1_2"]], [h["PC2_1"], h["PC2_2"]]]) \
        * np.array([[h.get("CDELT1", 1)], [h.get("CDELT2", 1)]])
    to_mjy = abs(np.linalg.det(cd)) * (np.pi / 180) ** 2 * 1e9

    ny, nx = im.shape
    yy, xx = np.mgrid[1:ny + 1, 1:nx + 1]
    r = np.hypot(xx - x0, yy - y0)
    bad = ((flags & config.bad_mask) != 0) | ~np.isfinite(im) | ~np.isfinite(var)

    annulus = im[(r >= config.r_in) & (r <= config.r_out) & ~bad]
    if annulus.size < 10:
        return None
    bkg, bkg_sigma, n_bkg = _clipped_background(annulus)

    out = {"wav_um": wav, "bw_um": bw, "mjd": h.get("MJD-AVG", np.nan), "bkg_mJy_pix": bkg * to_mjy}
    for k, radius in enumerate(config.apertures, start=1):
        w = _aperture_weights(xx, yy, x0, y0, radius, config.subpixels)
        area = w.sum()
        masked = w[bad].sum()
        good_area = area - masked
        scale = area / max(good_area, 1e-9)
        ok = ~bad & (w > 0)
        flux = (np.sum(w[ok] * im[ok]) - good_area * bkg) * scale * to_mjy
        err = np.sqrt(np.sum(w[ok] ** 2 * var[ok]) + (good_area * bkg_sigma) ** 2 / n_bkg) * scale * to_mjy
        out[f"f{k}"], out[f"e{k}"], out[f"badfrac{k}"] = flux, err, masked / area
    return out
