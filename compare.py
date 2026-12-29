"""Compare all coefficient maps from Python expansion and JS interpolation."""
from pathlib import Path
import json
import subprocess
import runpy

here = Path(__file__).resolve().parent

def compare():
    raw = subprocess.check_output(
        ["node", str(here / "interpolate.js"), "--rows"], text=True)
    tables = {}
    for line in raw.splitlines():
        if not line.startswith("["):
            print(line)
            continue
        tag, powers, value = json.loads(line)
        table = tables.setdefault(tag, {})
        key = tuple(powers)
        if len(key) != 6 or key in table or min(key) < 0 or not int(value):
            raise ArithmeticError("bad monomial")
        table[key] = int(value)
    count = []
    def check(tag, python_coefficients):
        if python_coefficients != tables.pop(tag):
            raise ArithmeticError("coefficient mismatch for "+tag)
        count.append(len(python_coefficients))
    runpy.run_path(str(here / "verify.py"))["geometry"](check)
    runpy.run_path(str(here / "alternate.py"))["certify"](check)
    if tables or count != [1800,1017,1515]:
        raise ArithmeticError("unexpected table set")
    print("PASS: all", sum(count), "nonzero coefficients and their exponents agree.")

if __name__ == "__main__":
    compare()
