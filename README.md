# sphxtract

Aperture spectrophotometry of SPHEREx spectral images for lists of sources.

SPHEREx observes the whole sky at 0.75–5 µm through linear variable filters, so every image
samples a source at a different wavelength. `sphxtract` finds all SPHEREx Level-2 spectral images
that contain a position, downloads a small cutout of each from the NASA/IPAC Infrared Science
Archive (IRSA), and measures the source in circular apertures with a local background. The
measurements from the few hundred images of a source make up its 0.75–5 µm spectrum.

It is meant for samples of tens to thousands of sources, and for sources whose extended emission
matters, such as nearby galaxies and the hosts of active galactic nuclei. For a single point
source, the forced point-spread-function photometry of the IRSA SPHEREx Spectrophotometry Tool is
an alternative.

## Method

For each source:

1. All Level-2 spectral images of the chosen release that contain the position are found with the
   IRSA TAP service.
2. A cutout of each image is requested from the IRSA cutout service. Only the first extensions
   (IMAGE, FLAGS, VARIANCE) are read; the download stops before the large PSF table.
3. The wavelength and bandwidth at the source position come from the image's `WCS-WAVE` lookup
   table (cached once per detector).
4. Fluxes are measured in circular apertures (default radii 1.5 and 3.0 pixels, i.e. 9.2 and
   18.5 arcsec) with exact sub-pixel weights. The background is the median of an annulus
   (default 6–9 pixels), clipped at three times the normalised median absolute deviation.
   Flagged pixels are excluded and the aperture sum is scaled by the masked area; the masked
   fraction is reported so that heavily masked images can be rejected.

## Installation

```
pip install git+https://github.com/ch-var/sphxtract
```

Requires Python ≥ 3.9, NumPy, Astropy and `cryptography`.

## Usage

Prepare a CSV file with columns `name`, `ra`, `dec` (degrees, ICRS):

```
name,ra,dec
NGC1365,53.40170,-36.14019
Mrk9,114.23760,58.77041
```

and run

```
sphxtract targets.csv -o spectra --log extraction_log.txt
```

or, from Python,

```python
from sphxtract import extract_list, PhotometryConfig

targets = [("NGC1365", 53.40170, -36.14019)]
extract_list(targets, "spectra", config=PhotometryConfig(apertures=(1.5, 3.0), r_in=6, r_out=9))
```

Each source gives `spectra/<name>.csv`, one row per image:

| column | meaning |
|---|---|
| `wav_um`, `bw_um` | wavelength and bandwidth at the source position (µm) |
| `det` | detector (D1–D6) |
| `mjd` | observation date |
| `bkg_mJy_pix` | background per pixel (mJy) |
| `f1`, `e1`, `badfrac1` | flux, error (mJy) and masked fraction in the first aperture |
| `f2`, `e2`, `badfrac2` | the same for the second aperture, and so on |

Runs can be interrupted and restarted: sources already done are skipped. A typical source
(about 250 images) takes 1–2 minutes; sources near the ecliptic poles, with thousands of images,
take longer.

## Tests

```
pip install -e ".[test]"
pytest
```

The tests use synthetic cutouts and need no network access.

## Citation

If you use sphxtract, please cite the software (Varnava 2026, https://doi.org/10.5281/zenodo.25416736) and
Varnava (in prep.), *Machine learning and causal inference with SPHEREx spectra of hard X-ray
selected active galactic nuclei*.

## Notes

The code was developed with the assistance of an AI tool (Claude, Anthropic), under the author's
direction, and was validated against WISE photometry and published AKARI measurements.

## Licence

MIT. SPHEREx data are provided by IRSA; please follow the
[IRSA acknowledgement guidelines](https://irsa.ipac.caltech.edu/frequently_used_acknowledgments.html).
