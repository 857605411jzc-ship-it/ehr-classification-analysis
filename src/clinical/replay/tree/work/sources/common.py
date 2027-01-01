"""In-memory audit only. DuckDB 1.4.4, Python 3.13. No row outputs."""
from pathlib import Path
import os,sys,json,re,hashlib,traceback,math,time,csv
import duckdb
H=Path(__file__).resolve().parent
root=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'
db=duckdb.connect(':memory:',config={'memory_limit':'1150MB','threads':2,'max_temp_directory_size':'0B','preserve_insertion_order':False})
def q(sql):return db.execute(sql)
q("set enable_progress_bar=false")
def src(t,mod='icu'):
 return "read_csv('"+(root/mod/(t+'.csv.gz')).as_posix().replace("'","''") + """',header=true,all_varchar=true,delim=',',quote='"',escape='"',sample_size=2048)"""
def one(sql):return q(sql).fetchone()[0]
def safe(x):
 if type(x)==int and 0<x<11:return '<11'
 if type(x)==float:return round(x,6)
 if type(x) in (list,tuple):return [safe(z)for z in x]
 if type(x)==dict:return {k:safe(v)for k,v in x.items()}
 return x
res={}
def agg(name,sql):
 r=q(sql); cols=[a[0] for a in r.description]
 assert not any(a in cols for a in ['s','pid','hadm','stay_id','subject_id','hadm_id','caregiver_id','linkorderid','orderid','t0','tt'])
 rows=r.fetchall()
 assert len(rows)<=200 and len(set(cols))==len(cols)
 res[name]=safe([dict(zip(cols,x))for x in rows])
def write(key):
 (H/(key+'.json')).write_text(json.dumps(res,ensure_ascii=False,indent=2),encoding='utf-8')
 print(key,'aggregated',len(res),flush=True)
def run(f):
 try:f()
 except BaseException as e:
  print(type(e).__name__,[(Path(a.filename).name,a.lineno) for a in traceback.extract_tb(e.__traceback__)])
  if isinstance(e,(duckdb.BinderException,duckdb.ParserException,duckdb.CatalogException)):print(str(e)[:450])
  sys.exit(1)
def begin():
 q(f"""create temp table pop as with t as (
 select i.subject_id::bigint pid,i.stay_id::bigint s,i.hadm_id::bigint hadm,intime::timestamp ti,outtime::timestamp tout,
 p.anchor_age::int+year(intime::timestamp)-p.anchor_year::int age0,
 row_number() over(partition by i.subject_id order by intime::timestamp,i.stay_id::bigint) seq,
 least(outtime::timestamp,dischtime::timestamp,deathtime::timestamp) horizon
 from {src('icustays')} i join (select subject_id,anchor_age,anchor_year from {src('patients','hosp')}) p using(subject_id)
 left join (select hadm_id,dischtime,deathtime from {src('admissions','hosp')}) a using(hadm_id))
 select * from t""")
 q(f"""create temp table products as select itemid,label, not regexp_matches(lower(label),'ensure|boost|enlive') core
 from {src('d_items')} where category='Nutrition - Enteral' and linksto='inputevents' and unitname='mL' """)
 q(f"""create temp table inputs as select stay_id::bigint s,itemid::int k, starttime::timestamp ts,endtime::timestamp te,
 storetime::timestamp ilog,try_cast(amount as double)*(case when amountuom='L' then 1000 else 1 end) v, amountuom,
 try_cast(rate as double) rr,rateuom ru,orderid oid,linkorderid lid,statusdescription st,
 try_cast(continueinnextdept as int) cont,core from {src('inputevents')} join products using(itemid)""")
 q("""create temp table ff as select *,coalesce(rr>0 and lower(ru) in ('ml/hour','ml/hr','ml/h') and te>ts and st<>'Bolus',false) good
 from inputs join pop using(s) where age0>=18 and tout>ti and horizon>ti and amountuom in ('mL','L') and v>0 and st!='Rewritten'""")
 for tbl,exclude in [('broad','true'),('co','core')]:
  q(f"""create temp table {tbl} as select pid,s,hadm,ti,tout,horizon,seq,ts t0 from ff
  where ts>=ti and ts<horizon and {exclude}
  qualify row_number() over(partition by pid order by ts,s,oid)=1""")
 print('cohort ready',flush=True)
R=[227510,227511];D=[226573,226575,226576,226630]
def codes():
 file=H/'outputevents_to_loinc.csv'
 assert hashlib.sha256(file.read_bytes()).hexdigest()=='e46a7b0e1ef4debcbd283d0c0fa8a698e761b36bd710eb69be3f1a1eed7ec103'
 with file.open(encoding='utf8') as f:
  out=sorted(int(a['itemid (omop_source_code)']) for a in csv.DictReader(f) if a['omop_vocabulary_id']=='LOINC' and a['omop_concept_code']=='9149-6' and a['omop_concept_id']=='3023454')
 assert len(out)==9 and set(D)<=set(out) and not set(R)&set(out)
 return out
C=codes()
def ids(a):return '('+','.join(map(str,a))+')'
def events():
 q(f"""create temp table oe as select stay_id::bigint s,charttime::timestamp tt,storetime::timestamp wt,caregiver_id g,
 itemid::int k,try_cast(value as double) x, itemid::int in {ids(R)} isr,itemid::int in {ids(D)} isd,itemid::int in {ids(C)} isc
 from {src('outputevents')} where itemid::int in {ids(C+R)} and valueuom='mL' and try_cast(value as double)>=0""")
 q("""create temp table ob as select * from oe join co using(s) where tt>=t0 and tt<least(horizon,t0+interval 72 hour)""")
 q("""create temp table ix as select s,min(tt) tx from ob where isr or isd group by s""")
 q("""create temp table ix2 as select s,min(tt) tx from ob where (isr or isd) and x>200 group by s""")
 print("observation ready",flush=True)
