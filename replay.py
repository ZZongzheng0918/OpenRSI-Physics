"""Verify this snapshot and compare the chosen scripts with their recorded outputs."""
from pathlib import Path
import argparse
import hashlib
import subprocess
import sys

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--exact", action="store_true", help="only the three standard-library checks")
args = parser.parse_args()
if sys.version_info < (3, 10) or not __debug__:
    raise SystemExit("Use Python 3.10+ without -O or -OO")
rows = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
for row in rows:
    digest, name = row.split("  ", 1)
    f = (root / name).resolve()
    if root not in f.parents or hashlib.sha256(f.read_bytes()).hexdigest() != digest:
        raise SystemExit("Hash mismatch in " + name)
print("PASS", len(rows), "manifest entries", flush=True)
tests = ["verify", "check_edges", "check_ode"]
if not args.exact:
    tests += ["check_modes", "check_limits"]
for test in tests:
    run = subprocess.run([sys.executable, "-I", "-B", test + ".py"], cwd=root / "submission",
                         stdout=subprocess.PIPE, check=True, text=True, encoding="utf-8")
    reference = (root / "submission" / (test + "-output.txt")).read_text(encoding="utf-8")
    if run.stdout.strip() != reference.strip():
        raise SystemExit("Unexpected output from " + test + "\n" + run.stdout)
    print("PASS", test, "recorded output matched", flush=True)
print("PASS", len(tests), "supporting scripts")
