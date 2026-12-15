"""Run from any directory with Python 3.10+. See README.md for dependencies."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"
OUT = ROOT / "results"


def execute(name, *args, log=None):
    command = [sys.executable, "-B", "-u", str(SCRIPTS / (name + ".py")), *args]
    print("Running", name, *args, flush=True)
    if not log:
        subprocess.run(command, check=True, cwd=ROOT)
        return
    p = subprocess.run(
        command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8"
    )
    if p.returncode:
        print(p.stdout[-3500:], flush=True)
        p.check_returncode()
    (OUT / log).write_text(p.stdout, encoding="utf-8")
    print(p.stdout[-450:], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage", choices=["check", "lean", "python", "all"], nargs="?", default="check"
    )
    parser.add_argument(
        "--jobs", type=int, default=3, help="Workers used for the energy resultants"
    )
    args = parser.parse_args()
    if args.jobs < 1 or not __debug__:
        raise SystemExit("Use --jobs >= 1 and Python without -O.")
    OUT.mkdir(exist_ok=True)
    os.environ.update(PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    sys.stdout.reconfigure(encoding="utf-8")
    if args.stage in ("python", "all"):
        for name in [
            "baseline8",
            "ccd_rank",
            "large_ccd",
            "ccd_quadrics",
            "ccsd48",
            "ccsd_branches",
            "degree34",
            "physical_diagonal",
            "rccd_local",
            "rccd_tail",
            "rccsd_fock",
            "block48",
        ]:
            execute(name)
        execute("levels124")
        execute("rccs", log="rccs-build.txt")
        execute("veronese_gb", log="gb-build.txt")
        execute("ccsd_cubics", log="ccsd-cubic-build.txt")
        execute("physical_residue", "1", "2", "3", "4", log="residues1-4-log.txt")
        for k in [5, 6]:
            execute("physical_residue", str(k), log=f"residues{k}-log.txt")
        execute("resultant620", str(args.jobs), log="rccsd-resultant-build.txt")
        execute("rccd_exact", str(args.jobs), log="rccd-exact-build.txt")
        execute("tables")
    execute("generate_fixed_lean", "--check")
    if args.stage in ("lean", "all"):
        execute("check_lean")
    if args.stage != "lean":
        if args.stage == "check":
            execute("verify_results")
        else:
            execute("verify_results", log="verification.json")
    print("PASS", args.stage, flush=True)


if __name__ == "__main__":
    main()
