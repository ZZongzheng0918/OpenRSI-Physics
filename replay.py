"""Offline end-to-end replay. Uses the unmodified upstream checker in reference/."""
import hashlib, subprocess, sys, json
from pathlib import Path
root=Path(__file__).resolve().parent

blobs={
    "check.py":"ef89855f919c176fc73920d6445bb99b5930b820",
    "record/record_4_3_K01.json":"f90581389f076633a201fbaabf234030a4429598",
    "record/record_5_4_K01.json":"74d1cc159115a1f0cf51108337b285757dfe32ea",
}
def sha(path):
    return hashlib.sha256((root/path).read_bytes()).hexdigest()
def run(*args):
    job=subprocess.run([sys.executable,"-I",*args],cwd=root,capture_output=True,
                       encoding="utf-8",errors="replace")
    data=job.stderr+job.stdout
    print("$ python -I",*args)
    print(data,end="")
    job.check_returncode()
    return data

def main():
    record="--record" in sys.argv
    exact=[]
    print("Python",sys.version.split()[0])
    for f,h in blobs.items():
        raw=(root/"reference"/f).read_bytes()
        if hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()!=h:
            raise ValueError("changed upstream blob: "+f)
        print("Upstream Git blob OK",f,h)
    names=["submission/pair43.json","submission/pair54.json"]
    before=list(map(sha,names))
    # Reconstruct in memory and compare the complete bytes before running the checks.
    sys.path.insert(0,str(root))
    import build
    for s,n in zip((4,5),names):
        raw=(json.dumps(build.reconstruct(s,48),default=str,indent=2)+"\n").encode()
        if (root/n).read_bytes()!=raw:
            raise ValueError("reconstruction mismatch: "+n)
    print("Both coefficient files reproduced byte for byte.")
    for file in ("verify.py","crosscheck.py","algebra.py","audit.py"):
        exact.append(run(file))
    checks=run("reference/check.py","--selftest")
    for file,target in zip(names,("0.283670","0.200086")):
        out=run("reference/check.py",file)
        verdict=json.loads(out.strip().splitlines()[-1])
        if (not verdict["valid"] or verdict["C_pinned"]!=target or verdict["new_record"]
                or verdict["submission_sha256"]!=sha(file)):
            raise ValueError("unexpected pinned result")
        checks+=out
    if before!=list(map(sha,names)):
        raise ValueError("witnesses changed")
    if record:
        (root/"check_output.txt").write_bytes(checks.encode())
        (root/"exact_output.txt").write_bytes("".join(exact).encode())
    print("REPLAY PASS")
if __name__=="__main__":
    sys.dont_write_bytecode=True
    main()
