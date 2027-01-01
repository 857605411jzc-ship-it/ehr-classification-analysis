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
def run(step,arm):
    check();setup()
    start=time.perf_counter()
    if step in ['enroll','labels','charts','infusions']:
        import enroll
        enroll.TMP=P
        if step=='enroll' and arm=='sql':
            orig=enroll.src
            def projected(name,mod='icu'):
                raw=orig(name,mod)
                if name!='admissions':return raw
                return "(select subject_id,hadm_id,least(dischtime::timestamp,deathtime::timestamp) dischtime,null::timestamp deathtime from "+raw+")"
            enroll.src=projected
        getattr(__import__(step),arm)()
    elif arm=='sql':
        import sql_baseline as b
        b.prepare()
        getattr(b,step)()
    elif arm=='py':
        import stream_rest as m,stream_large as l
        getattr(l if step in ('charts','labs') else m,step)()
    print(arm,step,'ok',round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    try:
        step=sys.argv[1]
        if step=='check':check()
        elif step=='batch':
            arm=sys.argv[2]
            for s in (sys.argv[3:] or ['enroll','labels','charts','basecharts','labs','profile','therapy','infusions']):
                print(arm,s,'begin',flush=True)
                r=subprocess.run([sys.executable,'-B',__file__,s,arm])
                if r.returncode:sys.exit(1)
        elif step=='basecharts':
            check();setup()
            if sys.argv[2]=='sql':
                import sql_baseline as b
                b.prepare();b.charts()
            else:
                import stream_large as l
                l.charts()
        else:run(step,sys.argv[2])
    except Exception as exc:
        print(type(exc).__name__,[(Path(x.filename).name,x.lineno) for x in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
