#!/usr/bin/env python3
"""run_jezebel.py -- build and run the three steps of the Geant4 translation of detector.inp.

    python3 python/run_jezebel.py                      # course defaults (hours, not days)
    python3 python/run_jezebel.py --npg 80000 --gen 1525 --nsk 25 --per-batch 10000000
                                                       # the SCALE run sizes
    python3 python/run_jezebel.py --cu                 # copper instead of gallium (old input)

Steps: (1) jezebel --mode keff  (KENO-VI), (2) mt2msm.py (MT2MSM),
(3) jezebel --mode fixed (MAVRIC), (4) analyze_jezebel.py.  Logs: results/*/geant4.log.
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
EXE = BUILD / "jezebel"


def run(cmd, log=None):
    cmd = [str(c) for c in cmd]
    print("\n$", " ".join(cmd), flush=True)
    if log is None:
        subprocess.run(cmd, cwd=ROOT, check=True)
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as f:
        p = subprocess.run(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    if p.returncode:
        print("\n".join(log.read_text(errors="replace").splitlines()[-25:]))
        raise SystemExit(f"failed ({p.returncode}); log: {log}")
    print(f"  log: {log.relative_to(ROOT)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--npg", type=int, default=20000)
    ap.add_argument("--gen", type=int, default=250)
    ap.add_argument("--nsk", type=int, default=50)
    ap.add_argument("--per-batch", type=int, default=1_000_000)
    ap.add_argument("--batches", type=int, default=10)
    ap.add_argument("--cu", action="store_true")
    ap.add_argument("--no-build", action="store_true")
    a = ap.parse_args()
    if not a.no_build:
        if not shutil.which("cmake"):
            raise SystemExit("CMake not found in PATH.")
        run(["cmake", "-S", ROOT, "-B", BUILD, "-DCMAKE_BUILD_TYPE=Release"])
        run(["cmake", "--build", BUILD, "--parallel", os.cpu_count() or 2])
    if not os.environ.get("G4NEUTRONHPDATA"):
        print("WARNING: G4NEUTRONHPDATA is not set; QGSP_BIC_HP needs the G4NDL data set.")
    extra = ["--cu"] if a.cu else []
    k, f = ROOT / "results" / "keff", ROOT / "results" / "fixed"
    run([EXE, "macros/jezebel.mac", "--mode", "keff", "--npg", a.npg, "--gen", a.gen, "--nsk", a.nsk,
         "--output", k, *extra], k / "geant4.log")
    run([sys.executable, ROOT / "python" / "mt2msm.py", k])
    run([EXE, "macros/jezebel.mac", "--mode", "fixed", "--msm", k, "--per-batch", a.per_batch,
         "--batches", a.batches, "--output", f, *extra], f / "geant4.log")
    run([sys.executable, ROOT / "python" / "analyze_jezebel.py", k, f])


if __name__ == "__main__":
    main()
