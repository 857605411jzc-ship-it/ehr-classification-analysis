from common import *
from combine import combine
from recalc import recalc
from collections import Counter
def main():
 rows=[json.loads(s) for s in (O/'attempts.jsonl').read_text().splitlines()]
 assert len(rows)==len(set((p['h'],p['mode'],p['b']) for p in rows))
 rep={};cross=[];fails=[];diag=[];diffs=[]
 keys=read(T/'order.json')
 for h in (72,24):
  data={k:{p['b']:p for p in rows if p['mode']==k and p['h']==h}for k in ['primary','renew','long']}
  u=data['primary'];assert sorted(u)==list(range(1,len(u)+1)) and len(u)<=2100
  saved=sorted(b for b,r in u.items() if 'fail' not in r)
  outside=sum(not u[b]['di'][-1] for b in saved)
  for k,series in data.items():
   for b,p in sorted(series.items()):
    if 'fail'in p:fails.append([h,k,b,p['fail']]);continue
    a,d,ok=p['di']
    diag.append([h,k,b,p['cycles'],*a,*d,int(ok),p['seconds']])
  a=np.array([u[b]['value']for b in saved])
  n=len(saved);fail=len(u)-n
  base=read(T/f'reference_{h}.json')
  allchecks={0:base['errors'],**{b:u[b]['check'] for b in saved if u[b]['check'] is not None}}
  for b,err in sorted(allchecks.items()):
   for i,v in enumerate(err,1):cross.append([h,b,i,max(v),*v,*(['']*(len(keys)-len(v)))])
  ext=max(max(max(v)for v in vv)for vv in allchecks.values())
  assert (set(allchecks)==({0,*range(1,21),2000}&{0,*saved}))and ext<=1e-6
  res=rep[h]=dict(n=n,attempts=len(u),fail=fail,outside=outside,check_max=ext,checked_b=sorted(allchecks),checked_completions=sum(map(len,allchecks.values())),metrics={},pressure={})
  if n!=2000 or fail/len(u)>.05:
   res['stop']='FAILURE_RATE';continue
  e.failure(fail,len(u),True)
  ref=recalc(a.tolist())
  B=n;S=2*a.mean(1).var(axis=0,ddof=1);W=a.var(1,ddof=1).mean(0)
  values=a.mean((0,1));ok=S>W
  pooled=combine(a[:,:,ok]) if ok.all() else None
  vs=combine(a) if ok.all() else None
  errs=[]
  for j,row in enumerate(ref):
   r=dict(mean=values[j],S=S[j],W=W[j],reference=base['mean'][j])
   if not ok[j]:assert row['df'] is None;r['stop']='S<=W'
   else:
    m,l,q,se,df,ratio=vs[j] if vs is not None else combine(a[:,:,j:j+1])[0]
    r.update(mean=m,low=l,high=q,se=se,df=df)
    if j in (3,7):r['OR']=np.exp([m,l,q]).tolist()
   errs.extend(abs(row[t]-r[t])for t in row if row[t] is not None)
   res['metrics'][keys[j]]=r
  assert max(errs)<=1e-6
  res['scalar_max_error']=max(errs)
  for mode in ('renew','long'):
   series=data[mode];assert sorted(series)==list(range(1,101))
   delta=[]
   for b,r in sorted(series.items()):
    if b not in saved or 'fail'in r:continue
    dif=np.abs(np.mean(r['value'],0)-np.mean(u[b]['value'],0))
    v=dif[[8,10,11,12] if h==72 else [8]]
    diffs.append([h,mode,b,*v,*(['']*(4-len(v)))])
    delta.append(v)
   summ=dict(success=len(delta),reliable=len(delta)>=95)
   if delta:summ.update(median=np.median(delta,axis=0).tolist(),maximum=np.max(delta,axis=0).tolist())
   res['pressure'][mode]=summ
 r=rep[72]['metrics'].get('psi',{})
 if 'low' not in r:flag='STOP'
 else:
  l=r['low'];u=r['high']
  flag='A' if u< -2 or l>2 else 'B' if l>=-2 and u<=2 else 'C'
 rep['decision']=flag
 dump(T/'combined.json',rep)
 for key,header,body in [('independent',['h','b','m','max_abs',*keys],cross),('failures',['h','mode','b','reason'],fails),('chains',['h','mode','b','cycles',*['Rhat_'+c for c in ['mb','hr','cr','plt']],*['drift_'+c for c in ['mb','hr','cr','plt']],'within','seconds'],diag),('pressure',['h','mode','b','abs_psi','abs_late','abs_early','abs_diff'],diffs)]:
  with (T/(key+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
   z=csv.writer(f);z.writerow(header);z.writerows(body)
 print(now(),flag,r,Counter((x[0],x[1],x[3])for x in fails))
if __name__=='__main__':main()
