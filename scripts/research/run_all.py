#!/usr/bin/env python3
"""Run and archive all five research examples, optionally plotting each bundle.
The destination must not exist. A source diff, source hashes and executable hash
record the exact local implementation, including uncommitted files.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exe", type=Path, default=Path("build/dustppd"))
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    executable = args.exe.resolve()
    destination = args.output.resolve()
    destination.mkdir(parents=True, exist_ok=False)
    tracked_sources = []
    for pattern in ("include/**/*.hpp", "src/**/*.cpp", "apps/*.cpp", "configs/**/*.toml", "configs/**/*.csv", "scripts/research/*.py", "cmake/**/*.cmake", "tests/**/*.cpp", "tests/**/*.hpp", "tests/**/*.py", "tests/**/*.cmake", "tests/**/CMakeLists.txt", "python/**/*.py", "python/*.cpp", "python/**/CMakeLists.txt", "docs/research/*.md"):
        tracked_sources.extend(root.glob(pattern))
    manifest = {
        "platform": platform.platform(), "processor": platform.processor(),
        "python": sys.version, "executable_sha256": sha256(executable),
        "sources_sha256": {str(p.relative_to(root)): sha256(p) for p in sorted(set(tracked_sources))},
        "commands": [],
    }
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, text=True, capture_output=True)
    manifest["git_revision"] = git.stdout.strip() if git.returncode == 0 else None
    diff = subprocess.run(["git", "diff", "--binary", "HEAD"], cwd=root, capture_output=True)
    (destination / "source.patch").write_bytes(diff.stdout)
    # Hashes identify untracked sources; bundle their contents as well, because
    # git diff alone cannot reconstruct a working tree with new files.
    import tarfile
    with tarfile.open(destination / "source.tar.gz", "w:gz") as archive:
        for path in sorted(set(tracked_sources + [root / "CMakeLists.txt", root / "pyproject.toml"])):
            archive.add(path, arcname=str(path.relative_to(root)))
    for module in ("magnetic_traps", "alma_settling", "dipole_coagulation", "mhd_ensembles", "dust_ionization"):
        config = root / "configs" / "research" / (module + ".toml")
        target = destination / module
        command = [str(executable), "research", str(config), "-o", str(target)]
        start = time.perf_counter()
        result = subprocess.run(command, cwd=root)
        manifest["commands"].append({"argv": command, "seconds": time.perf_counter()-start, "returncode": result.returncode})
        (destination / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        result.check_returncode()
        if args.plot:
            subprocess.run([sys.executable, str(root / "scripts/research/plot.py"), str(target)], check=True)
        artifacts = {str(p.relative_to(target)): sha256(p) for p in sorted(target.rglob("*")) if p.is_file()}
        (target / "checksums.json").write_text(json.dumps(artifacts, indent=2) + "\n")


if __name__ == "__main__":
    main()
