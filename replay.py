"""PC-90962. Run from the archive or a checkout with ordinary Python 3.12."""
from pathlib import Path
import sys,subprocess,hashlib,json
root=Path(__file__).resolve().parent
sub=root/'submission'
if not __debug__: raise RuntimeError("Assertions must be enabled")
def check(base):
    files=(base/'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    for x in files:
        digest,n=x.split('  ',1)
        f=(base/n).resolve()
        assert f.is_relative_to(base) and hashlib.sha256(f.read_bytes()).hexdigest()==digest,n
    print('PASS manifest',base.relative_to(root),flush=True)
def main():
    check(root)
    check(sub)
    manifest=json.loads((root/'trace/manifest.json').read_bytes())
    items=[json.loads(x) for x in (root/'trace/session.jsonl').read_text(encoding='utf-8').splitlines()]
    assert manifest['format']=='pc-trace/1' and manifest['problem']=='PC-90962'
    assert len(items)==manifest['events']==manifest['events_with_time']
    calls={i['call_id']:i['t'] for i in items if i['type']=='tool_call'}
    answers={i['call_id']:i['t'] for i in items if i['type']=='tool_result'}
    assert len(calls)*2==len(items) and calls.keys()==answers.keys()
    assert all(calls[k]<=answers[k] for k in calls)
    print('PASS trace pairing and timestamps',len(calls),'pairs',flush=True)
    cmd=[sys.executable,'-I','-B','-X','utf8','-u']
    if '--quick' not in sys.argv:
        subprocess.run(cmd+['replay.py'],cwd=sub,check=True)
    for stem in ('coverage4','scalars','kernel_audit4','reserves'):
        if '--quick' in sys.argv and stem in ('reserves','kernel_audit4'):continue
        result=subprocess.check_output(cmd+[stem+'.py'],cwd=sub,encoding='utf-8')
        recorded=(sub/(stem+'-output.txt')).read_text(encoding='utf-8')
        assert result.strip()==recorded.strip(),stem
        print(result.strip(),flush=True)
    print('PASS quick integrity, coverage and scalar checks' if '--quick' in sys.argv else 'PASS 27 replays and 4 supplementary checks')
if __name__=='__main__':main()
