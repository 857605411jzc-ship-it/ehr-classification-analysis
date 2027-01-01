"""Local eICU-CRD v2.0. In-memory projections, no patient rows in outputs."""
import sys, json, hashlib, csv
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'.deps'))
import duckdb
ROOT=Path(sys.argv[1])
db=duckdb.connect(':memory:',config={'threads':2,'memory_limit':'1450MB','max_temp_directory_size':'0B','preserve_insertion_order':False})
q=db.execute
q('SET enable_progress_bar=false')
sources={}
def src(table):
    assert table in ('patient','intakeOutput','treatment','medication','infusionDrug','nurseCare','nurseAssessment','nurseCharting')
    f=ROOT/(table+'.csv.gz')
    if table not in sources:
        expected={k.strip().lstrip('*'):v for v,k in (l.split(maxsplit=1) for l in (ROOT/'SHA256SUMS.txt').read_text().splitlines() if l.strip())}
        with f.open('rb') as h:
            if hashlib.file_digest(h,'sha256').hexdigest()!=expected.get(f.name):raise ValueError("checksum")
        sources[table]='verified'
    return "read_csv('"+f.as_posix().replace("'","''")+"', header=true, all_varchar=true, delim=',', quote='\"', escape='\"', sample_size=2048)"
def screen(x):
    return '<11' if isinstance(x,int) and 0<x<11 else x
def agg(sql):
    cur=q(sql)
    cols=[v[0] for v in cur.description]
    return [dict(zip(cols,map(screen,row))) for row in cur.fetchall()]
def one(sql):return agg(sql)[0]
def write_json(file,d):
    d.update({'duckdb':duckdb.__version__,'sha256_vs_manifest':sources,'small_counts':'<11 = 1 through 10. Counts only. Sites and stays are not interchangeable.','unit':'same ICU stay within [0, unitdischargeoffset). Patients counted once across stays that meet the same-stay criterion.'})
    (HERE/file).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def adults():
    q(f"""create temp table adult as select patientunitstayid::int s, uniquepid pid, hospitalid::int h, unitdischargeoffset::int u
        from {src('patient')} where try_cast(age as int)>=18 or trim(age)='> 89' """)
    if q('select count(*)-count(distinct s)+countif(pid is null or h is null) from adult').fetchone()[0]!=0: raise ValueError("ID check")
    q('create temp view a as select * from adult where u>0')
DISCARD="Tube Feeding Residual Discarded (mL)"
RESID=r'resid|\bgrvs?\b|gastric[ -]*(aspir|return|remainder|remnant|contents?|retention)|gastric.*(withdraw|discard)|stomach.*aspir|aspir.*(gastric|stomach|feed)|\b(re[ -]?(instill|infus|feed|fed)|regurgit)|\b(return(ed)?|discard(ed)?|aspirat(ed|e|ion))\b.*(feed|volume|tub[e]|gastr)|((tube|feed|volume).*(discard|return|aspir))'
def guard(fn):
    try:fn()
    except Exception as ex:
        print('Failed:',type(ex).__name__,flush=True)
        import traceback
        for frame in traceback.extract_tb(ex.__traceback__):print(Path(frame.filename).name, frame.lineno)
        sys.exit(1)
    finally:db.close()
