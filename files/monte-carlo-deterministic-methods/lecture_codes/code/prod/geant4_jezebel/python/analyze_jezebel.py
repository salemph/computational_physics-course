#!/usr/bin/env python3
"""analyze_jezebel.py -- summary and plots of the two Geant4 stages.

    python3 python/analyze_jezebel.py results/keff results/fixed

keff : k per generation, running mean of the active generations and its error; the
       error is also recomputed from batches of 10 generations, which accounts for the
       generation-to-generation correlation (the plain error underestimates it).
       Benchmark: PU-MET-FAST-001 k_eff = 1.0000 +- 0.0020 (ICSBEP).
fixed: region-tally flux per source neutron with its batch error, the uncollided
       estimate, and the flux spectrum in the air sphere.
"""
import csv
import math
import statistics as st
import sys
from pathlib import Path


def keff(d):
    rows = list(csv.DictReader(open(d / "keff_history.csv")))
    act = [float(r["k_generation"]) for r in rows if r["active"] in ("1", "true")]
    m = st.fmean(act)
    s_plain = st.stdev(act) / math.sqrt(len(act))
    nb = 10
    blocks = [st.fmean(act[i:i + nb]) for i in range(0, len(act) - nb + 1, nb)]
    s_block = st.stdev(blocks) / math.sqrt(len(blocks)) if len(blocks) > 1 else float("nan")
    print(f"k_eff = {m:.5f} +- {s_plain:.5f} (plain) / +- {s_block:.5f} (blocks of {nb});"
          f" {len(act)} active of {len(rows)} generations")
    print(f"benchmark 1.00000 +- 0.00200: difference {m - 1:+.5f}"
          f" ({(m - 1) / math.hypot(s_block, 0.002):+.2f} combined sigma)")
    return rows


def fixed(d):
    b = [float(r["flux_per_cm2_per_source_neutron"]) for r in csv.DictReader(open(d / "region_tally_batches.csv"))]
    m, s = st.fmean(b), st.stdev(b) / math.sqrt(len(b))
    print(f"air-sphere flux = {m:.5e} +- {s:.2e} /cm2 per source neutron ({len(b)} batches, rel. {s / m:.2%})")
    # Point-source estimate: leakage L per source neutron spread over 4 pi d^2.
    print(f"for comparison 1/(4 pi d^2) = {1 / (4 * math.pi * 100**2):.5e} /cm2 per LEAKING neutron"
          f" -> implied leakage per source neutron {m * 4 * math.pi * 100**2:.3f}")
    return list(csv.DictReader(open(d / "region_tally_energy.csv")))


def main():
    dk = Path(sys.argv[1] if len(sys.argv) > 1 else "results/keff")
    df = Path(sys.argv[2] if len(sys.argv) > 2 else "results/fixed")
    hist = keff(dk) if (dk / "keff_history.csv").exists() else None
    spec = fixed(df) if (df / "region_tally_batches.csv").exists() else None
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if hist:
        g = [int(r["generation"]) for r in hist]
        fig, ax = plt.subplots()
        ax.plot(g, [float(r["k_generation"]) for r in hist], lw=0.6, label="k per generation")
        act = [r for r in hist if r["active"] in ("1", "true")]
        ax.plot([int(r["generation"]) for r in act], [float(r["k_mean_active"]) for r in act], label="running mean")
        ax.axhline(1.0, color="k", ls=":", label="benchmark 1.000")
        ax.set_xlabel("generation")
        ax.set_ylabel("k")
        ax.legend()
        fig.tight_layout()
        fig.savefig(dk / "keff_history.png", dpi=150)
    if spec:
        lo = [float(r["e_lo_MeV"]) for r in spec]
        hi = [float(r["e_hi_MeV"]) for r in spec]
        f = [float(r["flux_per_cm2_per_source_neutron"]) for r in spec]
        fig, ax = plt.subplots()
        ax.step(lo, [fi / math.log(h / l) for fi, l, h in zip(f, lo, hi)], where="post")
        ax.set_xscale("log")
        ax.set_xlim(1e-3, 20)
        ax.set_xlabel("E (MeV)")
        ax.set_ylabel("flux per unit lethargy (/cm2 per source neutron)")
        ax.set_title("Neutron flux in the air sphere at x = 100 cm")
        fig.tight_layout()
        fig.savefig(df / "region_tally_spectrum.png", dpi=150)


if __name__ == "__main__":
    main()
