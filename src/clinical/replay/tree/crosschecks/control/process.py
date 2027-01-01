"""Deterministic cross-check. Main values never written to stdout."""
from design import *
import source_a,source_b,metrics_a,metrics_b,time,traceback
def check_record(A,B):
 count=0
 for key,x in A.items():
  y=B[key]
  assert set(x)==set(y[0]) and len(x['pid'])==len(y)
  for k in x:
   base=np.array([float(t[k])for t in y])
   if k=='prob':assert np.max(np.abs(x[k]-base))<1e-14
   else:assert np.array_equal(x[k],base),k
   count+=len(base)
 return count
def wilson(r,n):
 if not n:return '',''
 p=r/n; z=statistics.NormalDist().inv_cdf(.975);a=z*z
 x=(p+a/(2*n))/(1+a/n)
 gap=z*math.sqrt(p*(1-p)/n+a/4/n/n)/(1+a/n)
 return 100*max(0,x-gap),100*min(1,x+gap)
def run(tag):
 start=time.time()
 log={'opened':stamp(),'spec_hash':sha(H/'control/design.py'),'runs':[]}
 assert all(t['historical_both_match'] and t['byte_equal']for t in paircheck())
 A=source_a.load();B=source_b.load()
 log['individual_values']=check_record(A,B)
 print('Paired source agreement passed',flush=True)
 allrows=[];levels=[];linears=[];fail=[];direct=[]
 old=J(W/'sources/windows.json')
 for g,h in ((0,72),(0,24),(1,72)):
  pop=('main','broad')[g]
  n=len(B[g,h]); assert n==(10762,11074)[g]
  plan=[t for t in map_outputs(g)if (72 if t[3].startswith('72.') else 24)==h]
  m1={};m2={}
  for ht in ((24,72) if h==72 else (24,)):
   assert np.array_equal(A[g,ht]['pid'],A[g,h]['pid'])
   m1.update(metrics_a.stats_blocks(g,ht,A[g,ht]))
   m2.update(metrics_b.flags(g,ht,B[g,ht]))
  z1,s1=metrics_a.sample(m1,n,h)
  z2,s2=metrics_b.sum_rows(m2,n,h)
  assert s1==s2 and len(set(s1))==2000
  print('Done sample',g,h,flush=True)
  rates1,terms=metrics_a.rates(z1)
  rates2=metrics_b.all_summaries(z2)
  count=0
  for k,v in z2.items():
   if k.endswith('.prob'):continue
   if k in z1:
    assert np.array_equal(v,z1[k]),k
   elif k in rates1 and k.endswith(('.N','.median','.total')):assert np.array_equal(v,rates1[k])
   elif k in terms:assert np.array_equal(v,terms[k][0]),k
   elif k.endswith(('.sAB','.sBA','.mAB','.mBA','.leftRep','.rightRep','.refMatch','.refEither')):
    prefix,kind=k.rsplit('.',1)
    assert np.array_equal(v,z1[prefix+'.'+dict(sAB='n12',sBA='n21',mAB='n02',mBA='n20',leftRep='repL',rightRep='repR',refMatch='n11')[kind]]if kind!='refEither'else terms[prefix+'.referenceJ'][1]),k
   else:raise AssertionError(k)
   count+=len(v)
  X,a=metrics_a.extract(rates1,plan);Y,b=metrics_b.numbers(rates2,plan)
  assert np.array_equal(np.isnan(X),np.isnan(Y)) and np.array_equal(np.isnan(a),np.isnan(b))
  diff=np.nanmax(np.where(np.isfinite(X),np.abs(X-Y),0),axis=1)
  D=np.nanmax(np.where(np.isfinite(a),np.abs(a-b),0),axis=1)
  assert all(max(e,f)<=(1e-8 if x[-2]=='persons'else 1e-10)for x,e,f in zip(plan,diff,D))
  for unit in ('persons','pp'):
   ix=[j for j,x in enumerate(plan) if (x[-2]=='persons')==(unit=='persons')]
   if ix:log['runs'].append(dict(pop=pop,stream_h=h,n=n,sampling='identical 2000',unit_scale=unit,integer_cells=count,statistics=len(ix),reps_max=float(max(diff[ix])),bound_max=float(max(D[ix]))))
  for (i,params) in enumerate(plan):
   family,rule,what,u,v,unit,sign=params
   vals=X[i]; lo,hi=a[i]; bad=np.flatnonzero(~np.isfinite(vals[1:]))+1
   r=dict(id=f'P4-{len(allrows)+1:04}',population=pop,stream_hours=h,family=family,rule=rule,quantity=what,
    operand=u,subtract=v or '',unit=unit,sign=sign,n_resampled=n,point=vals[0],lower=lo,upper=hi,valid=2000-len(bad),max_abs_A_B=diff[i],max_endpoint_A_B=D[i],status='PASS'if not len(bad)else'NO INTERVAL')
   allrows.append(r)
   if len(bad):fail.append(dict(id=r['id'],reason='undefined denominator',indices=' '.join(map(str,bad))))
   if family=='window'and rule in ('RD','RC','DC')and what in ('J','S','F'):
    k=pop+'_change'+rule
    points=old[k]['j_pp'if what!='F'else'dis_pp']
    if what=='S':points=[-points[0],-points[2],-points[1]]
    assert abs(points[0]-r['point'])<=5.0001e-5
    def classify(v,w):return '+'if v>0 else'-'if w<0 else'crosses_zero'
    linears.append(dict(id=r['id'],pop=pop,pair=rule,measure=what,status='derived as minus J'if what=='S'else'direct',
      old_point=points[0],new_point=r['point'],old_l=points[1],old_u=points[2],new_l=lo,new_u=hi,low_change=lo-points[1],high_change=hi-points[2],zero_relation_changed=classify(lo,hi)!=classify(*points[1:]),source='windows.json#'+k))

  if h==72:
   for k in terms:
    if k.endswith('.prob'):continue
    r,c=terms[k]
    assert k in rates1
    if k.endswith(('.net','.coverageNet','.seenNet','.missingNet')):continue
    assert 0<=r[0]<=c[0]
    lo,hi=wilson(r[0],c[0])
    if k in rates2:assert np.allclose(rates1[k],rates2[k],rtol=0,atol=1e-10,equal_nan=True)
    levels.append(dict(id=f'W4-{len(levels)+1:04}',pop=pop,key=k,k=int(r[0]),N=int(c[0]),pct=rates1[k][0],low=lo,high=hi))
   for pair in ('RD','RC','DC'):
    for t in (24,72):
     xx=old[f'{pop}{t}{pair}']
     for j,l in itertools.product(range(3),repeat=2):assert xx['mat'][j][l]==z1[f'{t}.{pair}.n{j}{l}'][0]
    x0=m1[f'24.{pair}.n02']|m1[f'24.{pair}.n20']|m1[f'24.{pair}.n12']|m1[f'24.{pair}.n21']
    x1=m1[f'72.{pair}.n02']|m1[f'72.{pair}.n20']|m1[f'72.{pair}.n12']|m1[f'72.{pair}.n21']
    z0=m2[f'24.{pair}.F'];z1a=m2[f'72.{pair}.F']
    assert np.array_equal(x0,z0)and np.array_equal(x1,z1a)
    for key,tally in [('gained',sum((~x0 & x1).tolist())),('resolved',sum((x0 & ~x1).tolist()))]:
     assert tally==old[pop+'_change'+pair][key]
     direct.append(dict(pop=pop,pair=pair,direction=key,n=tally))
  del z1,z2,m1,m2
 assert len(linears)==18
 target=L/('results_'+tag);target.mkdir(exist_ok=True)
 write(target/'pairs.csv',allrows);write(target/'levels.csv',levels)
 write(target/'normal_vs_boot.csv',linears)
 write(target/'movement.csv',direct)
 write(target/'no_interval.csv',fail,['id','reason','indices'])
 log.update(closed=stamp(),seconds=round(time.time()-start,2),rows=len(allrows),incomplete_intervals=len(fail),same_definition_checks=len(linears))
 log['hashes']={f.name:sha(f) for f in target.glob('*.csv')}
 dump(target/'check.json',log)
 print('Checks complete. Undefined contrasts (log):',len(fail),'seconds',log['seconds'])
if __name__=='__main__':
 start=stamp()
 try:run(sys.argv[1])
 except Exception:
  (L/'diag.log').write_text(traceback.format_exc(),'utf8')
  print('Stopped on check',traceback.extract_tb(sys.exc_info()[2])[-1].lineno);sys.exit(1)
