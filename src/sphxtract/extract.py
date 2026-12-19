"""Spectrum of one source, and batch extraction of a target list.

For each target, all SPHEREx Level-2 spectral images that contain the position are found with
the IRSA TAP service, a small cutout of each image is downloaded and measured with
:func:`sphxtract.photometry.measure`. The result is one row per image, which together sample the
0.75-5 micron spectrum. Images are processed in parallel threads.
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor

from .fitsio import fetch_first_hdus
from .net import IRSA, tap
from .photometry import PhotometryConfig, measure
from .wavelength import WaveTables

PIXEL_ARCSEC = 6.15
COLUMNS = ["wav_um", "bw_um", "det", "mjd", "bkg_mJy_pix"]


def find_images(ra, dec, release="dr1"):
    """Return ``(uri, band)`` for every Level-2 spectral image of ``release`` containing the position."""
    q = ("SELECT a.uri, p.energy_bandpassname FROM spherex.artifact a JOIN spherex.plane p "
         "ON a.planeid=p.planeid WHERE CONTAINS(POINT('ICRS',%.6f,%.6f), p.poly)=1 "
         "AND a.uri LIKE '%%/%s/%%'" % (ra, dec, release))
    lines = tap(q).strip().split("\n")[1:]
    return [tuple(line.split(",")) for line in lines if line]


def extract_source(name, ra, dec, outdir, wave_tables, config=PhotometryConfig(),
                   nthreads=12, release="dr1", log=print):
    """Extract the spectrum of one source and write ``<outdir>/<name>.csv``.

    Returns a summary dict (number of images found, measured and failed, and the run time), or
    ``None`` if the output file already exists.
    """
    fn = os.path.join(outdir, name + ".csv")
    if os.path.exists(fn):
        return None
    t0 = time.time()
    size_deg = (config.r_out + 2) * 2 * PIXEL_ARCSEC / 3600.0
    images = find_images(ra, dec, release)
    for uri, band in images:                      # make sure each detector's wavelength table is cached
        wave_tables.get(band[-2:], uri, ra, dec, size_deg)

    def one(item):
        uri, band = item
        det = band[-2:]
        try:
            hdus = fetch_first_hdus(f"{IRSA}/{uri}?center={ra},{dec}d&size={size_deg:.4f}")
            res = measure(hdus, wave_tables.get(det), ra, dec, config)
            return None if res is None else dict(res, det=det)
        except Exception as e:
            return {"error": str(e)[:120]}

    with ThreadPoolExecutor(nthreads) as pool:
        results = list(pool.map(one, images))
    good = sorted((r for r in results if r and "error" not in r), key=lambda r: r["wav_um"])
    n_err = sum(1 for r in results if r and "error" in r)

    nap = len(config.apertures)
    cols = COLUMNS + [f"{c}{k}" for k in range(1, nap + 1) for c in ("f", "e", "badfrac")]
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        f.write(f"# {name} ra={ra} dec={dec} SPHEREx {release.upper()}; apertures r={list(config.apertures)} pix; "
                f"annulus {config.r_in}-{config.r_out} pix; mJy\n")
        f.write(",".join(cols) + "\n")
        for r in good:
            vals = [f"{r['wav_um']:.4f}", f"{r['bw_um']:.4f}", r["det"], f"{r['mjd']:.3f}", f"{r['bkg_mJy_pix']:.4g}"]
            for k in range(1, nap + 1):
                vals += [f"{r[f'f{k}']:.5g}", f"{r[f'e{k}']:.3g}", f"{r[f'badfrac{k}']:.3f}"]
            f.write(",".join(vals) + "\n")
    os.replace(tmp, fn)
    summary = dict(name=name, images=len(images), measured=len(good), errors=n_err, seconds=round(time.time() - t0))
    log(f"{name}: {len(images)} images, {len(good)} measured, {n_err} errors, {summary['seconds']} s")
    return summary


def extract_list(targets, outdir, cache_dir=None, config=PhotometryConfig(), nthreads=12,
                 release="dr1", log=print):
    """Extract every ``(name, ra, dec)`` in ``targets``. Targets already done are skipped, so an
    interrupted run can simply be restarted."""
    os.makedirs(outdir, exist_ok=True)
    tables = WaveTables(cache_dir or os.path.join(outdir, "wcs_wave_cache"))
    summaries = []
    for i, (name, ra, dec) in enumerate(targets, start=1):
        try:
            s = extract_source(name, ra, dec, outdir, tables, config, nthreads, release, log)
            if s:
                summaries.append(s)
        except Exception as e:
            log(f"{name}: failed ({str(e)[:200]})")
        log(f"progress {i}/{len(targets)}")
    return summaries
