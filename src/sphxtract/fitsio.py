"""Reading the first extensions of a SPHEREx cutout while it downloads.

A SPHEREx Level-2 cutout ends with a large point-spread-function table (EPSF). Photometry needs
only the first HDUs (primary, IMAGE, FLAGS, VARIANCE, ZODI), so the download is stopped as soon as
these are complete. This saves most of the transfer time for large samples.
"""
import time

import numpy as np
from astropy.io import fits

from .net import http_get

BLOCK = 2880


def _header_end(buf, off):
    """Return ``(header_bytes, offset_after_header)``, or ``None`` if the header is incomplete."""
    pos = off
    while pos + BLOCK <= len(buf):
        blk = buf[pos:pos + BLOCK]
        pos += BLOCK
        for i in range(36):
            if blk[i * 80:i * 80 + 8] == b"END     ":
                return buf[off:pos], pos
    return None


def _data_size(header_bytes):
    """Size in bytes (padded to whole FITS blocks) of the data unit that follows a header."""
    h = fits.Header.fromstring(header_bytes.decode("ascii", "replace"))
    naxis = h.get("NAXIS", 0)
    if naxis == 0:
        return 0, h
    size = abs(h["BITPIX"]) // 8
    for i in range(1, naxis + 1):
        size *= h["NAXIS%d" % i]
    size += h.get("PCOUNT", 0)
    return int(np.ceil(size / BLOCK) * BLOCK), h


def parse_hdus(buf, nhdu):
    """Parse the first ``nhdu`` HDUs from a partial FITS byte string.

    Returns a list of ``(header, data_bytes)`` pairs, or ``None`` if the bytes do not yet contain
    all ``nhdu`` HDUs.
    """
    off, out = 0, []
    for _ in range(nhdu):
        he = _header_end(buf, off)
        if he is None:
            return None
        header_bytes, off = he
        size, h = _data_size(header_bytes)
        if off + size > len(buf):
            return None
        out.append((h, buf[off:off + size]))
        off += size
    return out


def fetch_first_hdus(url, nhdu=5, retries=3, chunk=16384):
    """Download ``url`` until its first ``nhdu`` HDUs are complete and return them."""
    for k in range(retries):
        try:
            with http_get(url) as r:
                buf = b""
                while True:
                    part = r.read(chunk)
                    if not part:
                        break
                    buf += part
                    if len(buf) > 5 * BLOCK:
                        hdus = parse_hdus(buf, nhdu)
                        if hdus is not None:
                            return hdus
                hdus = parse_hdus(buf, nhdu)
                if hdus is not None:
                    return hdus
                raise IOError("incomplete FITS file")
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(3 * (k + 1))


def image_array(header, data):
    """2-D array of an IMAGE extension: float64 for BITPIX=-32, unsigned 32-bit flags for BITPIX=32."""
    shape = (header["NAXIS2"], header["NAXIS1"])
    n = shape[0] * shape[1]
    if header["BITPIX"] == -32:
        return np.frombuffer(data[:n * 4], dtype=">f4").reshape(shape).astype(np.float64)
    return np.frombuffer(data[:n * 4], dtype=">i4").reshape(shape).astype(np.int64) & 0xFFFFFFFF
