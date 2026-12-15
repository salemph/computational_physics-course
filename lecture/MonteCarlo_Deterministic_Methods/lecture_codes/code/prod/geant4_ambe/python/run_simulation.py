#!/usr/bin/env python3
"""Configure, build and run the Am-Be lead-capsule Geant4 application, then analyse it.

    python3 python/run_simulation.py --mode he3test --events 10000      # capture test first
    python3 python/run_simulation.py --mode full    --events 100000 --seed 1234567

Corrections with respect to the first version: the generated macro is written to
build/ (the hand-written macros/run.mac is no longer overwritten), the Python that
runs the analysis is the current interpreter (sys.executable), every Geant4 log is
kept in results/<mode>/geant4.log, and the seeds and command lines are recorded in
results/<mode>/run_config.json.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
EXE = BUILD / "neutron_capsule"


def run(cmd, log=None):
    print("\n$", " ".join(map(str, cmd)), flush=True)
    if log is None:
        subprocess.run(list(map(str, cmd)), cwd=ROOT, check=True)
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w", encoding="utf-8") as f:
        proc = subprocess.run(list(map(str, cmd)), cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        tail = log.read_text(errors="replace").splitlines()[-25:]
        print("\n".join(tail))
        raise SystemExit(f"Command failed with exit status {proc.returncode}; log: {log}")
    print(f"  log: {log.relative_to(ROOT)}")


def macro(path, seed, events):
    path.write_text("/control/verbose 1\n/run/verbose 1\n/event/verbose 0\n/tracking/verbose 0\n"
                    f"/random/setSeeds {seed} {seed + 1}\n/run/beamOn {events}\n", encoding="utf-8")
    return path


def geant4_run(mode, mac, results):
    log = results / "geant4.log"
    run([EXE, mac, "--mode", mode, "--output", results], log)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["full", "he3test"], default="full")
    ap.add_argument("--events", type=int, default=100_000)
    ap.add_argument("--seed", type=int, default=1234567)
    ap.add_argument("--no-build", action="store_true")
    args = ap.parse_args()
    if args.events < 1 or args.seed < 1:
        ap.error("--events and --seed must be positive")

    if not args.no_build:
        if not shutil.which("cmake"):
            raise SystemExit("CMake not found in PATH.")
        BUILD.mkdir(exist_ok=True)
        run(["cmake", "-S", ROOT, "-B", BUILD, "-DCMAKE_BUILD_TYPE=Release"])
        run(["cmake", "--build", BUILD, "--parallel", str(os.cpu_count() or 2)])
    if not EXE.exists():
        raise SystemExit(f"Executable not found: {EXE}")
    if not os.environ.get("G4NEUTRONHPDATA"):
        print("WARNING: G4NEUTRONHPDATA is not set; QGSP_BIC_HP needs the G4NDL data set.")

    analyze = [sys.executable, ROOT / "python" / "analyze_results.py"]
    config = {"mode": args.mode, "events": args.events, "seed": args.seed}

    results = ROOT / "results" / args.mode
    mac = macro(BUILD / f"{args.mode}.mac", args.seed, args.events)
    geant4_run(args.mode, mac, results)
    run([*analyze, "--results", results, "--source-histories", args.events])
    (results / "run_config.json").write_text(json.dumps(config, indent=2) + "\n")


if __name__ == "__main__":
    main()
