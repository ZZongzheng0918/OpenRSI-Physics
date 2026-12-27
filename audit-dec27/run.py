"""Replay the original revision and its supplemental certificates for PC-90963."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
here = Path(__file__).resolve().parent
base = here.parent
for row in (here / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    digest, name = row.split("  ", 1)
    f = (here / name).resolve()
    if f.parent != here or sha256(f.read_bytes()).hexdigest() != digest:
        raise RuntimeError("File mismatch in " + name)
print("PASS supplement manifest", flush=True)
jobs = [(base / "replay.py", "original"), (here / "crossing_check.py", "crossing"),
        (here / "late_check.py", "late")]
for script, tag in jobs:
    print("Running", script.name, flush=True)
    result = subprocess.run([sys.executable, "-X", "utf8", "-I", "-B", str(script)],
                            cwd=base, stdout=subprocess.PIPE, text=True, encoding="utf-8", check=True)
    recorded = (here / (tag + "-output.txt")).read_text(encoding="utf-8")
    if result.stdout.strip() != recorded.strip():
        print(result.stdout)
        raise RuntimeError("Unexpected output from " + script.name)
    print("PASS", tag, "record matched", flush=True)
print("All recorded outputs reproduced. The analytic arguments require mathematical review.")
