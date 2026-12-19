"""Command-line interface: ``sphxtract targets.csv -o spectra/``."""
import argparse
import csv
import time

from . import __version__
from .extract import extract_list
from .net import complete_chain, tap
from .photometry import PhotometryConfig


def read_targets(path):
    """Read a CSV file with columns ``name``, ``ra`` and ``dec`` (degrees, ICRS)."""
    with open(path, newline="") as f:
        return [(r["name"], float(r["ra"]), float(r["dec"])) for r in csv.DictReader(f)]


def main(argv=None):
    p = argparse.ArgumentParser(prog="sphxtract", description="SPHEREx aperture spectrophotometry of a target list.")
    p.add_argument("targets", help="CSV file with columns name, ra, dec (degrees)")
    p.add_argument("-o", "--outdir", default="spectra", help="output folder (default: spectra)")
    p.add_argument("--apertures", type=float, nargs="+", default=[1.5, 3.0], help="aperture radii in pixels")
    p.add_argument("--annulus", type=float, nargs=2, default=[6.0, 9.0], help="background annulus radii in pixels")
    p.add_argument("--threads", type=int, default=12, help="parallel downloads per target")
    p.add_argument("--release", default="dr1", help="SPHEREx data release (default: dr1)")
    p.add_argument("--log", default=None, help="also append messages to this file")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    a = p.parse_args(argv)

    def log(msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
        print(line, flush=True)
        if a.log:
            with open(a.log, "a", encoding="utf-8") as f:
                f.write(line + "\n")

    log("TLS: " + complete_chain())
    tap("SELECT TOP 1 obs_id FROM spherex.obscore", retries=2)
    config = PhotometryConfig(apertures=tuple(a.apertures), r_in=a.annulus[0], r_out=a.annulus[1])
    targets = read_targets(a.targets)
    log(f"{len(targets)} targets")
    extract_list(targets, a.outdir, config=config, nthreads=a.threads, release=a.release, log=log)
    log("finished")


if __name__ == "__main__":
    main()
