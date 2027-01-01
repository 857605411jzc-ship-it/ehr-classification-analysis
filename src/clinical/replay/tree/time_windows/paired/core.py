"""Read-only reuse of hashed, blinded process/baseline extractors. No endpoint analysis."""
import os,sys,time,hashlib,traceback,json,subprocess
from pathlib import Path
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[1]
W=Path(os.environ.get('GRV_WORK',str(D.parent/'work'))).resolve()
A=W/'cohort'
P=D/'private'
P.mkdir(exist_ok=True)
LOCK='5102f33f266c820f4061bbcf2c82eb2aa8aee3472f641ec49a2765e3f77310e9'
def check():
    f=A/'scripts.sha256'
    digest=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
    assert digest(f)==LOCK
    entries=[s.split() for s in f.read_text().splitlines() if s.strip()]
    assert len(entries)==26
    for h,p in entries:assert digest(W/p)==h
    assert sum(p.endswith('.py') for h,p in entries)==25
    print('Manifest and 25 programs + mapping passed',flush=True)
def setup():
    os.environ['GRV_PRIVATE']=str(P)
    sys.path[:0]=[str(W/'sources/eicu/.deps'),str(W/'ruleset/.modules'),str(A/'process'),str(A/'base'),str(W/'sources/check')]
    import duckdb
    assert duckdb.__version__=='1.4.4'

if not __debug__:raise RuntimeError("Assertions required")
C=D/'checks'
DATA=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'/'icu'
import csv
def audit(name):
    check()
    target=Path(os.environ['GRV_SNAPSHOT'])/'core.sha256'
    assert hashlib.sha256(target.read_bytes()).hexdigest()==LOCK
    files={'scripts.sha256':LOCK}
    files.update({p:h for h,p in (s.split() for s in (A/'scripts.sha256').read_text().splitlines() if s.strip())})
    save(name,[dict(name=k,sha256=v) for k,v in files.items()]);print("Release sources matched",flush=True)
def save(name,rows):
    with (C/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def cols(f):
    with f.open(encoding='utf-8-sig',newline='') as h:yield from csv.DictReader(h)
def start():
    setup()
    import enroll
    enroll.TMP=P
    return enroll.database()
def base(arm):
    check();db=start()
    import enroll
    if arm=='sql':
        prev=enroll.src
        def src(n,mod='icu'):
            r=prev(n,mod)
            if n=='admissions':
                return "(select subject_id,hadm_id,least(dischtime::timestamp,deathtime::timestamp) dischtime,null::timestamp deathtime from "+r+")"
            return r
        enroll.src=src
    getattr(enroll,arm)()
    import labels
    getattr(labels,arm)()
    pin=json.loads((A/'process/reconciliation.json').read_text())['tables']
    for k in ['cohort','process']:
        assert hashlib.sha256((P/f'{k}_{arm}.csv').read_bytes()).hexdigest()==pin[k][arm+'_sha256']
    print(arm,"cohort + process SHA verified")
if __name__=='__main__':
    if sys.argv[1] in ('before','after'):audit(sys.argv[1])
    else:base(sys.argv[1])
