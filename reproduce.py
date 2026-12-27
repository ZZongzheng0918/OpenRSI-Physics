"""Read-only verification. Run with python -I -B reproduce.py."""
import hashlib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Enable assertions for this check.")
entries = (root / "SHA256SUMS").read_text(encoding="ascii").splitlines()
for entry in entries:
    expected, path = entry.split("  ", 1)
    if hashlib.sha256((root / path).read_bytes()).hexdigest() != expected:
        raise SystemExit("Byte mismatch in " + path)
print("Matched", len(entries), "files in SHA256SUMS", flush=True)
for script in sorted((root/"checks").glob("*.py")):
    print("Checking", script.name, flush=True)
    result = subprocess.run([sys.executable, "-I", "-B", str(script)],
                            cwd=root, check=True, stdout=subprocess.PIPE)
    output = result.stdout.decode("ascii").splitlines()
    print("\n".join(output), flush=True)
    archive = root / "records" / {"verify": "examples.txt", "exact": "exact.txt"}.get(
        script.stem, script.stem + ".txt")
    if archive.is_file():
        if archive.read_text(encoding="ascii").splitlines() != output:
            raise SystemExit("Output mismatch in " + archive.name)
print("Local checks passed. Run Lean separately as described in README.md.")
