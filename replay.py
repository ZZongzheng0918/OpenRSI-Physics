"""Run all independent checks without replacing any saved transcript."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ("periodic5_check", "density5_check", "transport5_check",
          "bound5", "heat5_check", "independent6", "bridge6")
EXACT = {"density5_check", "transport5_check", "bound5", "independent6"}

def run():
    if not __debug__:
        raise RuntimeError("do not run with -O")
    for name in CHECKS:
        print("=== "+name+" ===",flush=True)
        result=subprocess.run([sys.executable, "-I", "-B", str(ROOT/(name+".py"))],
                              cwd=ROOT, stdout=subprocess.PIPE, text=True, check=True)
        line=result.stdout.strip()
        print(line,flush=True)
        if line != (ROOT/(name+".txt")).read_text(encoding="utf-8").strip():
            if name in EXACT:raise ArithmeticError(name+" mismatches saved rational output")
            print("Numerical output differs from the saved platform. Review printed values.")
        else:print("Matches saved output.")
    entries=[json.loads(s) for s in (ROOT/"trace/session.jsonl").read_text(encoding="utf-8").splitlines()]
    meta=json.loads((ROOT/"trace/manifest.json").read_text(encoding="utf-8"))
    if len(entries)!=meta["events"] or meta["problem"]!="PC-91312":
        raise ArithmeticError("manifest")
    pending=set()
    seen=set()
    for j,e in enumerate(entries,1):
        item=e['agent'],e['tool'],e['call_id']
        if e['seq']!=j:raise ArithmeticError('sequence')
        if e["type"]=="tool_call" and item not in seen:
            pending.add(item); seen.add(item)
        elif e["type"]=="tool_result" and item in pending:
            pending.remove(item)
        else:raise ArithmeticError("pair")
    if pending:raise ArithmeticError("unmatched")
    print("PASS all seven research checks and", len(seen), "pairs of trajectory records")

if __name__=="__main__":
    run()
