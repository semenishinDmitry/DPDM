#!/usr/bin/env python3
"""Repeated CPU timings of the shipped examples; writes fresh result bundles."""
import argparse
import json
from pathlib import Path
import platform
import statistics
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--exe", type=Path, default=Path("build/dustppd"))
parser.add_argument("--repeats", type=int, default=3)
args = parser.parse_args()
if args.repeats < 1:
    parser.error("--repeats must be positive")
args.output.mkdir(parents=True, exist_ok=False)
root = Path(__file__).resolve().parents[2]
exe = args.exe.resolve()
report = {"platform": platform.platform(), "repeats": args.repeats, "measurements": {}}
for name in ("reference", "magnetic_traps", "alma_settling", "dipole_coagulation", "mhd_ensembles", "dust_ionization"):
    elapsed = []
    for repeat in range(args.repeats):
        target = (args.output / (name + str(repeat))).resolve()
        if name == "reference":
            command = [str(exe), "run", str(root / "configs/reference/paper_1m_100au.toml"), "-q", "-s", str(target.with_suffix(".json"))]
        else:
            command = [str(exe), "research", str(root / "configs/research" / (name + ".toml")), "-o", str(target)]
        start = time.perf_counter()
        subprocess.run(command, cwd=root, check=True, stdout=subprocess.DEVNULL)
        elapsed.append(time.perf_counter() - start)
    report["measurements"][name] = {"seconds": elapsed, "median_seconds": statistics.median(elapsed)}
    (args.output / "benchmark.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
