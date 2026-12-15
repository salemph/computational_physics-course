#!/usr/bin/env python3
"""Configure, build and run the Am-Be lead-capsule Geant4 application, then analyse it.

    python3 python/run_simulation.py --mode full    --events 100000 --seed 1234567
    python3 python/run_simulation.py --mode staged  --events 100000 --seed 1234567
    python3 python/run_simulation.py --mode he3test --events 10000

--mode staged runs Stage A (source + capsule -> phase space), checks the phase-space
file, writes the Stage B macro with /run/beamOn = events_with_records, runs Stage B and
analyses it normalised per Stage A source history.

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


def geant4_run(mode, mac, extra, results):
    log = results / "geant4.log"
    run([EXE, mac, "--mode", mode, "--output", results, *extra], log)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["full", "staged", "he3test"], default="full")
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

    if args.mode in ("full", "he3test"):
        results = ROOT / "results" / args.mode
        mac = macro(BUILD / f"{args.mode}.mac", args.seed, args.events)
        geant4_run(args.mode, mac, [], results)
        run([*analyze, "--results", results, "--source-histories", args.events])
    else:
        resA, resB = ROOT / "results" / "stageA", ROOT / "results" / "stageB"
        ps = resA / "phase_space.csv"
        geant4_run("stageA", macro(BUILD / "stageA.mac", args.seed, args.events),
                   ["--phase-space", ps], resA)
        run([sys.executable, ROOT / "python" / "check_phase_space.py", ps])
        meta = json.loads(Path(str(ps) + ".meta.json").read_text())
        n_b = int(meta["events_with_records"])
        if n_b < 1:
            raise SystemExit("Stage A wrote no phase-space records.")
        geant4_run("stageB", macro(BUILD / "stageB.mac", args.seed + 2, n_b),
                   ["--phase-space", ps], resB)
        run([*analyze, "--results", resB, "--source-histories", meta["source_histories"]])
        results = resB
    (results / "run_config.json").write_text(json.dumps(config, indent=2) + "\n")


if __name__ == "__main__":
    main()
