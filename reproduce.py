"""Read-only reproduction for the standalone PC-2714 partial result."""
import hashlib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
lines = (root/"SHA256SUMS").read_text(encoding="ascii").splitlines()
for line in lines:
    expected, name = line.split("  ", 1)
    data = (root/name).read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise SystemExit("SHA-256 mismatch in " + name)
print("SHA-256 OK:", len(lines), "files", flush=True)
for script in ("independent.py", "regression.py"):
    subprocess.run([sys.executable, "-I", "-B", str(root/"checks"/script)],
                   cwd=root, check=True)
print("All local diagnostics passed. The full Lean checker result is separate.")
