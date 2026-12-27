"""Read-only checks on the standalone package. No network."""
import hashlib
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parent
lines = (base/"SHA256SUMS").read_text(encoding="ascii").splitlines()
for line in lines:
    digest,name = line.split("  ",1)
    if hashlib.sha256((base/name).read_bytes()).hexdigest()!=digest:
        raise SystemExit("digest mismatch in "+name)
print("SHA-256 verified for",len(lines),"files",flush=True)
for name in ("exact","decision"):
    result = subprocess.run([sys.executable,"-I","-B",str(base/"checks"/(name+".py"))],
                            check=True,stdout=subprocess.PIPE)
    actual = result.stdout.decode("ascii").splitlines()
    expected = (base/"records"/(name+".txt")).read_text(encoding="ascii").splitlines()
    if actual != expected:
        raise SystemExit("record mismatch in "+name)
    print(name,"passed",flush=True)
print("Lean replay and optional numerical checks are separate. See README.md.")
