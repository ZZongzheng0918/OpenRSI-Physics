"""Check the session index and recover the submitted files from recorded text.
No commands in the session are executed. Python 3.10+, standard library only.
"""
from pathlib import Path
from collections import Counter
from datetime import datetime
from hashlib import sha256
import json
import re

HERE = Path(__file__).resolve().parent


def verify(root):
    if not __debug__:
        raise RuntimeError("Run without -O")
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    rows = list(map(json.loads, (HERE / "session.jsonl").read_text(encoding="utf-8").splitlines()))
    times = (HERE / "timestamps.tsv").read_text(encoding="utf-8").splitlines()
    assert times[0] == "seq\tevent_utc" and len(times) == len(rows) + 1
    assert manifest["problem"] == "PC-91374" and manifest["complete"] is False
    assert len(rows) == manifest["events"] == manifest["events_with_time"] == 132
    assert manifest["started"] == rows[0]["t"] and manifest["ended"] == rows[-1]["t"]
    assert Counter(e["agent"] for e in rows) == {
        s["file"].removeprefix("redacted-"): s["events"] for s in manifest["sources"]}
    pending = {}
    seen = set()
    prev = datetime.min
    for i, e in enumerate(rows, 1):
        label, time = times[i].split("\t")
        assert label == str(i) and i == e["seq"]
        stamp = datetime.strptime(time, "%Y-%m-%dT%H:%M:%S.%fZ")
        assert stamp >= prev and e["t"] == time[:19] + "Z"
        prev = stamp
        if e["type"] == "message":
            assert e["role"] in ("user", "assistant")
            continue
        key = e["call_id"]
        pair = (e["agent"], e["tool"])
        if e["type"] == "tool_call":
            assert e["role"] == "assistant" and key not in seen
            pending[key] = pair
            seen.add(key)
        else:
            assert e["type"] == "tool_result" and e["role"] == "tool"
            assert pending.pop(key) == pair
    assert not pending and len(seen) == 60
    print("132 ordered events, 60 paired calls and results, 12 messages")

    def text(i):
        return rows[i - 1]["text"]

    def literals(i):
        assert rows[i - 1]["type"] == "tool_call"
        return re.findall(r"String\.raw\x60([^\x60]*)\x60", text(i))

    def compare(filename, s):
        expected = (root / filename).read_bytes().replace(b"\r\n", b"\n")
        assert s.encode("utf-8") == expected, filename
        print(filename, len(expected), sha256(expected).hexdigest())

    def patch(s, filename):
        # Event 119 used a JS template with escaped backslashes.
        block = text(119).split("/audit18/" + filename + "\n@@\n")[1].split("***")[0]
        lines = block.replace("\\\\", "\\").splitlines()
        old = "\n".join(line[1:] for line in lines if line.startswith("-"))
        new = "\n".join(line[1:] for line in lines if line.startswith("+"))
        assert old and new and s.count(old) == 1
        return s.replace(old, new)

    # The initial insert trims the template. Appending preserves a blank line.
    initial, = literals(72)
    anchor, continuation = literals(76)
    assert "A boundary window from one factor per arm" in initial
    assert initial.rstrip().endswith(anchor)
    draft = initial.strip() + "\n" + continuation.rstrip() + "\n"
    assert text(80).rstrip().endswith(draft.rstrip())
    first, second, add_first, add_second = literals(83)
    for old, extra in [(first, add_first), (second, add_second)]:
        assert draft.count(old) == 1
        draft = draft.replace(old, old + extra)
    assert text(124).rstrip().endswith(draft.rstrip())
    compare("phases18/solution.md", draft)
    compare("phases18/check.py", literals(87)[0].strip() + "\n")
    compare("audit18/circle.md", patch(literals(99)[0].strip() + "\n", "circle.md"))
    compare("audit18/check.py", patch(literals(110)[0].strip() + "\n", "check.py"))
    assert "chr(92)" in text(129) and "chr(36)" in text(129)
    review = literals(127)[0].strip().replace(r"\(", "$").replace(r"\)", "$")
    compare("audit18/review.md", review + "\n")
    print("OK. File correspondence only. This does not prove the theorem or authenticate a clock.")


if __name__ == "__main__":
    verify(HERE.parent)
