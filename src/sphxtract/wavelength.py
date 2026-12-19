"""Wavelength and bandwidth at a source position from the SPHEREx WCS-WAVE lookup table.

Each SPHEREx detector has a fixed wavelength map, stored in the ``WCS-WAVE`` binary table of
every Level-2 image as control points ``X``, ``Y`` and values ``VALUES`` (wavelength,
bandwidth). The table is the same for all images of a detector, so it is read once per detector
and cached on disk.
"""
import io
import os
import threading

import numpy as np
from astropy.io import fits

from .net import IRSA, http_get


class WaveTables:
    """Cache of the WCS-WAVE tables, one per detector (D1-D6), in memory and in ``cache_dir``."""

    def __init__(self, cache_dir):
        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)
        self._tables = {}
        self._lock = threading.Lock()

    def get(self, det, uri=None, ra=None, dec=None, size_deg=None):
        """Return ``(X, Y, V)`` for detector ``det``; download it with a cutout of ``uri`` if needed."""
        with self._lock:
            if det in self._tables:
                return self._tables[det]
            fn = os.path.join(self.cache_dir, det + ".npz")
            if os.path.exists(fn):
                z = np.load(fn)
                self._tables[det] = (z["X"], z["Y"], z["V"])
                return self._tables[det]
            if uri is None:
                raise KeyError(f"no wavelength table cached for {det}")
            url = f"{IRSA}/{uri}?center={ra},{dec}d&size={size_deg:.4f}"
            with http_get(url, timeout=300) as r:
                hdul = fits.open(io.BytesIO(r.read()))
            t = hdul["WCS-WAVE"].data
            X = np.array(t["X"][0], dtype=float)
            Y = np.array(t["Y"][0], dtype=float)
            # FITS TDIM (2, nX, nY) corresponds to a numpy array of shape (nY, nX, 2)
            V = np.array(t["VALUES"][0], dtype=float).reshape(len(Y), len(X), 2)
            np.savez(fn, X=X, Y=Y, V=V)
            self._tables[det] = (X, Y, V)
            return self._tables[det]


def wavelength_at(table, header, x, y):
    """Wavelength and bandwidth (micron) at 1-based cutout pixel ``(x, y)``.

    The cutout pixel is converted to detector coordinates with the ``*W`` keywords of the image
    header and the lookup table is interpolated bilinearly.
    """
    X, Y, V = table
    xd = (x - header["CRPIX1W"]) * header["CDELT1W"] + header["CRVAL1W"]
    yd = (y - header["CRPIX2W"]) * header["CDELT2W"] + header["CRVAL2W"]
    fi = np.clip(np.interp(xd, X, np.arange(len(X))), 0, len(X) - 1.001)
    fj = np.clip(np.interp(yd, Y, np.arange(len(Y))), 0, len(Y) - 1.001)
    i0, j0 = int(fi), int(fj)
    ti, tj = fi - i0, fj - j0
    v = ((1 - ti) * (1 - tj) * V[j0, i0] + ti * (1 - tj) * V[j0, i0 + 1]
         + (1 - ti) * tj * V[j0 + 1, i0] + ti * tj * V[j0 + 1, i0 + 1])
    return v[0], v[1]
