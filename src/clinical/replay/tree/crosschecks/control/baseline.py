"""Source-level baseline checks, with independent numeric ordering; no outcome tables."""
from commons import *
def verify():
 b=J(F/'base/baseline.json')
 hist=J(W/'ruleset/cov/cov_audit.json')['cohorts']
 ph=J(W/'ruleset/physio.json')
 assert all(t['historical_both_match']and t['byte_equal']for t in paircheck())
 cn=db();q=cn.execute
 p={}
 ns=['process','profile','chart','labs','therapy']
 for name in ns:
  view(cn,name)
  ids=set()
  for r in dicts(name):
   pid=int(r.pop('pid'))
   assert pid not in ids
   ids.add(pid)
   if name=='process':p[pid]={}
   p[pid].update(r)
  assert ids==p.keys()
 q('create table fullbase as select * from '+' join '.join(n+(' using(pid)' if j else'')for j,n in enumerate(ns)))
 assert q('select count(*) from fullbase').fetchone()[0]==len(p)
 fields=['age','icu_hours','mb','hr','cr','plt']
 rows=[]; confirm=[]
 def mark(field,stat,x,y,z,source,ref='',public=True):
  e=abs(x-y)
  assert e<=1e-8,(field,stat)
  diff=abs(z-x)if z is not None else None
  key=f'N4-{len(rows)+1:03}'
  rows.append(dict(id=key,pop=pop,basecode=bc,n=len(g),field=field,stat=stat,sql=x,python=y,lookup=z,abs_error=e,delta_old=diff,legacy=ref,source=source,public='eligible' if public else 'complementary suppression'))
 def gcode(i):return f'G{i+off:03}'
 def fquant(a,p):
  if not a:return None
  k,r=divmod((len(a)-1)*p,4)
  return float(a[k] if not r else (a[k]*(4-r)+a[k+1]*r)/Decimal(4))
 for off,pop,tag,bc in [(0,'start','all','G001'),(27,'24h','24','G003'),(54,'72h','72','G004')]:
  cond='true' if not off else 'land'+tag+'=1'
  g=[p[i]for i in sorted(p)if not off or p[i]['land'+tag]=='1']
  assert g
  for j,k in enumerate(fields):
   a=sorted(Decimal(row[k]) for row in g if row[k]!='')
   py=[fquant(a,i)for i in (1,2,3)]+[len(g)-len(a)]
   out=q(f'select quantile_cont({k}::double,[0.25,0.50,0.75]),count(*)-count({k}) from fullbase where '+cond).fetchone()
   sql=out[0]+[out[1]]
   origin='profile'if j<2 else'chart'if j<4 else'labs'
   src='1.1 '+origin+' | sql_baseline.py + '+('stream_large.py'if j>=2 else 'stream_rest.py')
   expected=hist[pop]['continuous'][k]['pct_1_25_50_75_99'][1:4]+[0]if j<2 else ph[tag][0][k][2:5]+[ph[tag][0][k+'_missing']]
   for r,stat in enumerate(('p25','median','p75','missing')):
    ref=gcode(20+(j-2)*2+(r==1))if j>=2 and r in (1,3)else''
    mark(k,stat,sql[r],py[r],expected[r],src,ref,r!=3 or k not in ('mb','hr'))
  for k in ('sex','era'):
   a=collections.Counter(r[k]for r in g)
   x=dict(q(f'select {k},count(*) from fullbase where {cond} group by 1').fetchall())
   z={t['category']:t['n'] for t in hist[pop]['categorical'][k]}
   assert x==a==z
   for value in sorted(a):
    mark(k,value,x[value],a[value],z[value],'1.1 profile | sql_baseline.py + stream_rest.py')
  def check(k,sql,pred):
   y=sum(pred(r)for r in g)
   v=q(f'select countif({sql}) from fullbase where {cond}').fetchone()[0]
   assert v==y,gcode(k)
   confirm.append(dict(id=gcode(k),pop=pop,expression=sql,passed=True))
  for idx in range(5):check(5+idx,'pre_u5='+str(idx+1),lambda r:r['pre_u5']==str(idx+1))
  for idx in range(4):check(28+idx,'histcat='+str(idx),lambda r:r['histcat']==str(idx))
  for idx,expr in {11:'device invasive',12:'device_obs vent_src',13:'pacu operated received',14:'pressor',15:'sedative',16:'opioid',17:'med_src'}.items():
   check(idx,' or '.join(k+'=1'for k in expr.split()),lambda r:any(r[k]=='1'for k in expr.split()))
  check(18,'coded_n>0',lambda r:int(r['coded_n'])>0)
  check(19,' and '.join(k+' is not null'for k in fields[2:]),lambda r:all(r[k]for k in fields[2:]))
 write(L/'baseline.csv',rows)
 for x in rows:
  x['history_match']=('exact' if x['delta_old']<=1e-8 else 'check previous aggregate precision')
  if x['public']!='eligible':
   for k in ('sql','python','lookup','delta_old'):x[k]='—'
 write(V/'baseline_checks.csv',rows)
 write(V/'categorical.csv',confirm)
 print('baseline two implementations passed',len(rows),len(confirm),'check historical',[(r['field'],r['stat'])for r in rows if r['history_match']!='exact'][:10])
if __name__=='__main__':verify()
