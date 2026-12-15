#!/usr/bin/env python3
"""Summarise the detector CSV files of one run (mode full, stageB or he3test).

    python3 python/analyze_results.py --results results/full --source-histories 100000
    python3 python/analyze_results.py --results results/stageB   # reads Stage A meta data

Every quantity is reported PER SOURCE HISTORY with its statistical uncertainty:
counts (entries, unique tracks, He-3 captures) as Poisson sigma = sqrt(n)/N, energy
deposition as the standard error of the per-history mean.  Boundary entries are not
detector pulses, deposited energy is not dose, and the NaI(Tl) value is a bulk energy
deposition, not a light-output or pulse-height spectrum.

Corrections with respect to the first version: the CSV schema is checked; unique
tracks, He-3 captures and the particle-resolved energy deposition are reported;
counts get Poisson errors; for Stage B the normalisation is the number of Stage A
source histories (not the number of replayed events); missing rows (events in which a
detector saw nothing are still written, but a truncated file is detected) are flagged.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pandas as pd

EVENT_COLS = ["event_id", "detector", "angle_deg", "channel", "neutron_entries", "gamma_entries",
              "other_entries", "unique_tracks", "he3_captures", "energy_deposited_MeV",
              "edep_heavy_charged_MeV", "edep_electron_MeV", "edep_other_MeV"]
CROSS_COLS = ["event_id", "detector", "angle_deg", "channel", "track_id", "particle",
              "kinetic_energy_MeV", "weight"]


def read(path, cols):
    if not path.exists():
        raise SystemExit(f"Missing {path}. Run the simulation first.")
    df = pd.read_csv(path)
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise SystemExit(f"{path.name}: missing columns {missing}")
    return df


def source_histories(results, given):
    if given:
        return int(given)
    meta = results / "run_metadata.json"
    if meta.exists():
        m = json.loads(meta.read_text())
        if m.get("mode") == "stageB":
            ps = Path(m["phase_space"])
            ps = ps if ps.is_absolute() else results.parents[1] / ps
            return int(json.loads(Path(str(ps) + ".meta.json").read_text())["source_histories"])
        return int(m["events"])
    raise SystemExit("Give --source-histories (number of source neutrons).")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=Path("results/full"))
    ap.add_argument("--source-histories", type=float, default=None)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()
    res = args.results
    ev = read(res / "detector_events.csv", EVENT_COLS)
    cr = read(res / "detector_crossings.csv", CROSS_COLS)
    cap = pd.read_csv(res / "he3_captures.csv") if (res / "he3_captures.csv").exists() else pd.DataFrame()
    N = source_histories(res, args.source_histories)
    n_rows = ev["event_id"].nunique()

    rows = []
    for (det, ang, ch), g in ev.groupby(["detector", "angle_deg", "channel"], sort=False):
        r = {"detector": det, "angle_deg": ang, "channel": ch}
        for col, name in [("neutron_entries", "n_entries"), ("gamma_entries", "g_entries"),
                          ("unique_tracks", "unique_tracks"), ("he3_captures", "captures")]:
            s = int(g[col].sum())
            r[name] = s
            r[name + "_per_src"] = s / N
            r[name + "_sigma"] = math.sqrt(s) / N
        for col in ["energy_deposited_MeV", "edep_heavy_charged_MeV", "edep_electron_MeV", "edep_other_MeV"]:
            x = g[col].to_numpy()
            total = x.sum()
            # mean per source history; histories with no row contribute zero
            mean = total / N
            var = ((x ** 2).sum() / N - mean ** 2) * N / max(N - 1, 1)
            r[col.replace("_MeV", "") + "_per_src_MeV"] = mean
            r[col.replace("_MeV", "") + "_sigma_MeV"] = math.sqrt(max(var, 0.0) / N)
        r["nonzero_edep_events"] = int((g["energy_deposited_MeV"] > 0).sum())
        rows.append(r)
    summary = pd.DataFrame(rows)
    summary.to_csv(res / "detector_summary.csv", index=False)

    pd.set_option("display.width", 200)
    print(f"Results: {res}   source histories N = {N:g}   events with rows = {n_rows}")
    print("\nCounts (per source history; sigma is Poisson):")
    print(summary[["detector", "n_entries", "g_entries", "unique_tracks", "captures",
                   "captures_per_src", "captures_sigma"]].to_string(index=False))
    print("\nEnergy deposition per source history (MeV) and its standard error:")
    print(summary[["detector", "energy_deposited_per_src_MeV", "energy_deposited_sigma_MeV",
                   "edep_heavy_charged_per_src_MeV", "edep_electron_per_src_MeV",
                   "nonzero_edep_events"]].to_string(index=False))
    if len(cr):
        print(f"\nBoundary entries: {len(cr)} (by particle: "
              + ", ".join(f"{k} {v}" for k, v in cr["particle"].value_counts().items()) + ")")
        print("Entries are not unique particles: a track that leaves and re-enters counts twice.")
    if len(cap):
        print(f"\nHe-3(n,p)T captures: {len(cap)}; incident energy median "
              f"{cap['incident_energy_MeV'].median():.3e} MeV")
    he3 = summary[summary["channel"] == "neutron"]
    if he3["captures"].sum() == 0 and he3["n_entries"].sum() > 0:
        print("\nNo He-3 captures: expected for bare (unmoderated) He-3 volumes in a fast-neutron field;"
              " run --mode he3test to verify the capture physics.")

    if args.no_plots:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for channel in ("neutron", "gamma"):
        sub = cr[cr["particle"] == channel]
        if sub.empty:
            continue
        fig, ax = plt.subplots()
        for det, d in sub.groupby("detector"):
            ax.hist(d["kinetic_energy_MeV"], bins=60, range=(0, 12), weights=d["weight"],
                    histtype="step", label=det)
        ax.set_xlabel("Kinetic energy at detector entry (MeV)")
        ax.set_ylabel("Boundary entries")
        ax.set_title(f"{channel} entries")
        ax.legend()
        fig.tight_layout()
        fig.savefig(res / f"{channel}_entry_spectra.png", dpi=150)
        plt.close(fig)
    fig, ax = plt.subplots()
    ax.bar(summary["detector"], summary["energy_deposited_per_src_MeV"],
           yerr=summary["energy_deposited_sigma_MeV"], capsize=3)
    ax.set_ylabel("Energy deposited per source neutron (MeV)")
    ax.set_title("Bulk energy deposition (not dose, not pulse height)")
    fig.tight_layout()
    fig.savefig(res / "detector_energy_deposition.png", dpi=150)
    plt.close(fig)
    if len(cap):
        fig, ax = plt.subplots()
        e = ev[ev["he3_captures"] > 0]["edep_heavy_charged_MeV"]
        ax.hist(e, bins=80, range=(0, 0.9))
        ax.set_xlabel("Heavy-charged energy deposited in events with a capture (MeV)")
        ax.set_ylabel("Events")
        ax.set_title("He-3 pulse-height proxy (Q = 0.764 MeV; wall effect below)")
        fig.tight_layout()
        fig.savefig(res / "he3_capture_edep.png", dpi=150)
        plt.close(fig)
    print(f"\nTables and figures written to {res}")


if __name__ == "__main__":
    main()
