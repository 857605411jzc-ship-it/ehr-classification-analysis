"""Local aggregate checks only. No outcomes, no network. Command outputs are status codes only."""
import os,sys,math,datetime,hashlib,csv,json,collections,itertools,statistics,re,gzip
from decimal import Decimal
from pathlib import Path
H=Path(__file__).resolve().parents[1]
A=H.parent/'baseline'
W=H.parent/'work'
V=H/'verification'; L=H/'private'
S=H/'supplement'
I=H/'inputs'
F=W/'cohort'
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
os.environ.update(TEMP=str(L),TMP=str(L),TMPDIR=str(L))
sys.dont_write_bytecode=True
sys.path[:0]=[str(W/'sources/eicu/.deps'),str(W/'ruleset/.modules')]
import duckdb
import numpy as np
assert duckdb.__version__=='1.4.4' and np.__version__=='2.2.6'
assert sys.version_info[:3]==(3,13,17)
def db():
 c=duckdb.connect(config={'threads':'1','preserve_insertion_order':'false','max_temp_directory_size':'0B','memory_limit':'3GB'})
 c.execute('set enable_progress_bar=false')
 return c
DATA=Path(os.environ['ICU_ROOT'])
R=W/'cohort/private'
def file(n,way,ending='csv'):
 assert n in ['outputs','feeds','profile','chart','labs','coverage','daily','states','cohort','process','broad','therapy','extra']
 assert way in ('sql','py')
 assert ending=='csv' or (ending=='parquet' and way=='sql' and n in ['outputs','feeds'])
 return R/(n+'_'+way+'.'+ending)
def src(n):
 assert n in ['icustays','d_items','inputevents','outputevents']
 return DATA/'MIMIC4_Data/icu'/(n+'.csv.gz')
def dicts(n,way='py'):
 with file(n,way).open(encoding='utf-8-sig',newline='')as f:yield from csv.DictReader(f)
def rc(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def write(p,rows,header=None):
 rows=list(rows)
 with p.open('w',encoding='utf-8-sig',newline='')as f:
  wr=csv.DictWriter(f,fieldnames=header or list(rows[0]),lineterminator='\n')
  wr.writeheader(); wr.writerows(rows)
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def J(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,obj):p.write_text(json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False)+'\n',encoding='utf-8')
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def view(c,n,way='sql'):
 c.execute(f"""create temp table {n} as select * from read_csv_auto('{file(n,way).as_posix()}',sample_size=-1)""")
def paircheck():
 b=J(F/'base/baseline.json')['validation']
 p=J(F/'process/reconciliation.json')['tables']
 checks=[]
 for name in ('cohort','broad','process','states','daily','coverage','extra','profile','chart','labs','therapy'):
  u,v=(sha(file(name,k))for k in ['sql','py'])
  if name in p:
   d=p[name];ok=d['different_rows']==0 and d['sql_sha256']==u and d['py_sha256']==v
   rows=d['rows']
  else:
   d=b[name];ok=d['failed_columns']==0 and sorted([u,v])==sorted(d['source_sha256']);rows=d['n']
  checks.append(dict(source=name,rows=rows,historical_both_match=bool(ok),byte_equal=u==v))
 return checks
if __name__=='__main__':
 print([(q['source'],q['historical_both_match'],q['byte_equal']) for q in paircheck()])
 c=db()
 print('eligibility outtime match',c.execute(f"select countif(outtime>intime)=94307,count(distinct subject_id)filter(outtime>intime)=65264 from read_csv_auto('{src('icustays').as_posix()}')").fetchone())
 print('fields',list(J(F/'base/baseline.json')['sets']['72']['thresholds']['0.1'].keys()))
