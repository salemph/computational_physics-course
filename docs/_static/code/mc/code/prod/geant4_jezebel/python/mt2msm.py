#!/usr/bin/env python3
"""mt2msm.py -- the MT2MSM step: KENO-style fission-source mesh tally -> mesh source.

    python3 python/mt2msm.py results/keff

Reads   fission_source_3dmap.csv  (12x12x12 mesh, fission neutrons born per cell, active
                                   generations of --mode keff) and fission_spectrum.csv
Writes  fission_source_msm.csv    (i,j,k,probability,cell bounds): the spatial source pdf
        fission_spectrum_pdf.csv  (e_lo_MeV,e_hi_MeV,probability): the energy pdf
used by --mode fixed.  As in SCALE, space and energy are separated: every cell gets the
same (core-averaged) fission spectrum, an excellent approximation for a bare fast sphere.

Checks printed: number of sites, non-empty cells, the source centroid (must be ~0 for
Jezebel) and the mean
fission-neutron energy (about 2.1 MeV for Pu-239 fission).
"""
import csv
import math
import sys
from pathlib import Path

R = 6.38493                      # cm, Jezebel radius


def main():
    d = Path(sys.argv[1] if len(sys.argv) > 1 else "results/keff")
    cells = list(csv.DictReader(open(d / "fission_source_3dmap.csv")))
    spec = list(csv.DictReader(open(d / "fission_spectrum.csv")))
    total = sum(float(c["fission_neutrons"]) for c in cells)
    if total <= 0:
        raise SystemExit("Empty fission-source mesh: run --mode keff first.")
    cx = cy = cz = 0.0
    with open(d / "fission_source_msm.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["i", "j", "k", "probability", "x_lo_cm", "x_hi_cm", "y_lo_cm", "y_hi_cm",
                    "z_lo_cm", "z_hi_cm"])
        nonzero = 0
        for c in cells:
            p = float(c["fission_neutrons"]) / total
            nonzero += p > 0
            b = [float(c[k]) for k in ("x_lo_cm", "x_hi_cm", "y_lo_cm", "y_hi_cm", "z_lo_cm", "z_hi_cm")]
            cx += p * (b[0] + b[1]) / 2
            cy += p * (b[2] + b[3]) / 2
            cz += p * (b[4] + b[5]) / 2
            w.writerow([c["i"], c["j"], c["k"], f"{p:.10g}", *b])
    stot = sum(float(s["fission_neutrons"]) for s in spec)
    mean_e = 0.0
    with open(d / "fission_spectrum_pdf.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["e_lo_MeV", "e_hi_MeV", "probability"])
        for s in spec:
            p = float(s["fission_neutrons"]) / stot
            lo, hi = float(s["e_lo_MeV"]), float(s["e_hi_MeV"])
            mean_e += p * (hi - lo) / math.log(hi / lo)      # mean of a log-uniform bin
            w.writerow([s["e_lo_MeV"], s["e_hi_MeV"], f"{p:.10g}"])
    print(f"fission sites tallied: {total:.0f} in {nonzero} of {len(cells)} cells")
    print(f"source centroid: ({cx:+.3f}, {cy:+.3f}, {cz:+.3f}) cm  (expected ~0)")
    print(f"mean fission-neutron energy: {mean_e:.3f} MeV")
    print(f"wrote {d / 'fission_source_msm.csv'} and {d / 'fission_spectrum_pdf.csv'}")


if __name__ == "__main__":
    main()
