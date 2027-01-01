import sys,os,hashlib,json,csv,datetime as dt,time
from pathlib import Path
H=Path(__file__).resolve().parents[1];W=H.parent/'work'
Z=Path(os.environ['GRV_SNAPSHOT'])
G=W/'cohort';P=G/'private'
A=H/'verify'
O=H/'local'
T=H/'results'
T.mkdir(exist_ok=True)
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
sys.path[:0]=[str(W/'sources/eicu/.deps'),str(W/'ruleset/.modules'),str(G/'sim'),str(G/'base'),str(H/'independent')]
os.environ['GRV_PRIVATE']=str(P)
def now():return dt.datetime.now().astimezone().isoformat(timespec='microseconds')
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text('utf8'))
def dump(p,obj):
 t=p.with_suffix('.wip')
 t.write_text(json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False,default=lambda x:x.item()),encoding='utf8')
 t.replace(p)
def readcsv(p,sep=','):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def pins():
 assert __debug__ and sha(W/'cohort/scripts.sha256')=='5102f33f266c820f4061bbcf2c82eb2aa8aee3472f641ec49a2765e3f77310e9'
 for line in (W/'cohort/scripts.sha256').read_text().splitlines():
  d,k=line.split('  ')
  assert sha(W/k)==d
  if k!='sources/outputevents_to_loinc.csv':assert sha(Z/k)==d
pins()
import numpy as np,engine as e,duckdb,scipy
assert [sys.version.split()[0],np.__version__,scipy.__version__,duckdb.__version__]==['3.13.17','2.2.6','1.15.3','1.4.4']
def sethash(arr):return hashlib.sha256(''.join(str(int(k))+'\n' for k in arr).encode()).hexdigest()
from release_guard import matches_reference
