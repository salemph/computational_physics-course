#!/usr/bin/env python3
"""Validate a Stage A phase-space file before it is replayed in Stage B.

    python3 python/check_phase_space.py results/stageA/phase_space.csv

Checks: header, finite non-negative energies, positive weights, unit directions,
points on the capsule outer surface and directions pointing outwards, event grouping
(rows of one source event must be contiguous), and the side-car meta data.  Prints the
leakage per source history by particle and the mean energy of the leaking neutrons.

Corrections with respect to the first version: outward direction, surface position,
contiguous event grouping and the meta-data normalisation are now checked; the
per-particle leakage is reported.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

REQUIRED = ["event_id", "track_id", "parent_id", "pdg", "particle", "kinetic_energy_MeV",
            "x_mm", "y_mm", "z_mm", "ux", "uy", "uz", "time_ns", "weight",
            "exit_volume", "creator_process"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--outer-radius-mm", type=float, default=30.0)
    ap.add_argument("--outer-halfz-mm", type=float, default=55.0)
    ap.add_argument("--tol-mm", type=float, default=1e-2)
    args = ap.parse_args()
    if not args.file.is_file():
        raise SystemExit(f"File not found: {args.file}")

    n, bad = 0, []
    wsum = Counter()
    esum = defaultdict(float)
    seen_events, last = set(), None
    with args.file.open(newline="") as f:
        reader = csv.DictReader(f)
        missing = [c for c in REQUIRED if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit("Missing columns: " + ", ".join(missing))
        for line, row in enumerate(reader, start=2):
            try:
                ev = int(row["event_id"])
                if ev != last:
                    if ev in seen_events:
                        raise ValueError(f"event {ev} is not contiguous")
                    seen_events.add(ev)
                    last = ev
                e, w = float(row["kinetic_energy_MeV"]), float(row["weight"])
                x, y, z = (float(row[k]) for k in ("x_mm", "y_mm", "z_mm"))
                u = [float(row[k]) for k in ("ux", "uy", "uz")]
                if not math.isfinite(e) or e < 0:
                    raise ValueError("invalid energy")
                if not math.isfinite(w) or w <= 0:
                    raise ValueError("invalid weight")
                norm = math.sqrt(sum(c * c for c in u))
                if abs(norm - 1.0) > 1e-6:
                    raise ValueError(f"direction norm {norm}")
                rho = math.hypot(x, y)
                side = abs(rho - args.outer_radius_mm) < args.tol_mm
                cap = abs(abs(z) - args.outer_halfz_mm) < args.tol_mm
                if not (side or cap):
                    raise ValueError(f"point not on the outer surface (rho={rho:.4f}, z={z:.4f} mm)")
                outward = (x * u[0] + y * u[1]) / max(rho, 1e-12) if side else math.copysign(1, z) * u[2]
                if outward < -1e-9:
                    raise ValueError("direction points inwards")
                n += 1
                wsum[row["particle"]] += w
                esum[row["particle"]] += w * e
            except (ValueError, KeyError) as exc:
                bad.append((line, str(exc)))

    print(f"Rows: {n}   source events with records: {len(seen_events)}   invalid rows: {len(bad)}")
    for line, msg in bad[:20]:
        print(f"  line {line}: {msg}")
    meta_path = Path(str(args.file) + ".meta.json")
    N = None
    if meta_path.exists():
        meta = json.loads(meta_path.read_text())
        N = meta["source_histories"]
        print(f"Meta data: {N} source histories, {meta['records']} records, "
              f"{meta['events_with_records']} events with records")
        if meta["records"] != n + len(bad) or meta["events_with_records"] != len(seen_events):
            bad.append((0, "meta data do not match the file"))
            print("  meta data do NOT match the file")
    else:
        print("No .meta.json: the Stage B normalisation (source histories) is unknown.")
    for p in sorted(wsum):
        per = f" = {wsum[p] / N:.5f} per source history" if N else ""
        print(f"  {p:10s} weight {wsum[p]:.6g}{per}; mean energy {esum[p] / wsum[p]:.4g} MeV")
    if bad:
        sys.exit(2)
    if n == 0:
        sys.exit("No phase-space records found.")


if __name__ == "__main__":
    main()
