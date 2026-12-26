"""Reproduce Appendix B using a temporary copy. Use --list for an inventory only."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
GROUPS = ("joint/check", "joint/lower", "disk/check", "three/check",
          "last/check", "first/check", "four/check", "crossing/check")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true",
                        help="Check the eight entry points and print paths without running them")
    args = parser.parse_args()
    for group in GROUPS:
        path = Path("verification") / (group + ".py")
        if not (ROOT / path).is_file():
            parser.error(f"Missing entry point {path}")
        if args.list:
            print(path)
    if args.list:
        return
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        parser.error("Run Python with assertions enabled and PYTHONOPTIMIZE unset")
    env = os.environ.copy()
    env.setdefault("CXX", "g++")
    env.setdefault("JOBS", "3")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONUNBUFFERED"] = "1"
    if not shutil.which(env["CXX"]):
        parser.error("CXX must name a C++20 compiler")
    if not env["JOBS"].isdecimal() or int(env["JOBS"]) < 1:
        parser.error("JOBS must be a positive integer")
    out = Path(tempfile.mkdtemp(prefix="cube5-run-", dir=Path.cwd()))
    print(f"Writing new logs in {out}", flush=True)
    with tempfile.TemporaryDirectory(prefix="cube5-") as tmp:
        shutil.copytree(ROOT / "verification", Path(tmp) / "verification")
        for group in GROUPS:
            log = out / (group.replace("/", "_") + ".log")
            print(f"Running {group}", flush=True)
            with log.open("wb") as stream:
                proc = subprocess.run(
                    [sys.executable, "-B", f"verification/{group}.py"],
                    cwd=tmp, env=env, stdout=stream, stderr=subprocess.STDOUT,
                    check=False)
            lines = log.read_text(errors="replace").strip().splitlines()
            if proc.returncode or not lines or not lines[-1].startswith("PASS"):
                raise SystemExit(f"Stopped at {group} (exit {proc.returncode}). See {log}")
            print(lines[-1], flush=True)


if __name__ == "__main__":
    main()
