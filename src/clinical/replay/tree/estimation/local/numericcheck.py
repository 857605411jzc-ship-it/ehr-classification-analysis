"""Numerical coding audit of exactly the pre-specified fits. No new estimand or patient linkage."""
from fit import *
from types import FunctionType,SimpleNamespace
import sens
def bind(fn,**kw):
 return FunctionType(fn.__code__,dict(fn.__globals__,**kw),fn.__name__,fn.__defaults__,fn.__closure__)
def standard(A,y):
 m=A.mean(0);s=A.std(0);m[0]=0;s[0]=1
 assert np.all(s>1.e-10)
 C=(A-m)/s
 beta=e.regression(C,y)
 b=beta/s
 b[0]-=m@b
 return b
second=bind(e.estimates,regression=standard)
rerun=bind(e.run,estimates=second)
def task(items):
 checks=[]
 for v in items:
  h,b,mode=[v[k]for k in ('h','b','mode')]
  try:
   new,_,_,_=rerun(get(h),h,b,M=(2 if b else 50),cycles=(40 if mode=='long'else 20),refit=(mode=='renew'))
   assert 'fail' not in v
   err=np.max(abs(new-v['value']))
   checks.append([h,b,mode,len(new),'pass' if err<=1e-6 else 'numerical_review',float(err)])
  except e.Stop as why:
   checks.append([h,b,mode,0,'same_stop' if v.get('fail')==str(why)else 'review_'+str(why),0])
 return checks
if __name__=='__main__':
 start=now()
 assert not (O/'coding.csv').exists()
 vs=[dict(h=h,b=0,mode='primary',value=np.load(P/f'original_{h}.npy')) for h in (72,24)]
 vs.extend(json.loads(s)for s in (O/'attempts.jsonl').read_text().splitlines())
 p=SimpleNamespace(**dict(vars(e),estimates=second))
 an=bind(sens.analyze,e=p)
 prior=read(T/'sensitivity.json')['arms']
 conflict=np.load(P/'outcome.npz')['mismatch'][np.load(P/'design_72.npz')['mask']]
 extra={}
 with cf.ProcessPoolExecutor(max_workers=5)as pool, (O/'coding.csv').open('x',newline='')as f:
  wr=csv.writer(f);wr.writerow(['h','b','mode','M','status','max_abs'])
  jobs=[pool.submit(task,vs[i:i+10]) for i in range(0,len(vs),10)]
  for name in sens.ARMS:
   a=dict(diagnostics=[])
   an(name,get(72),conflict,a)
   assert prior[name]['status']==a['status']=='ok'
   extra[name]=float(np.max(abs(np.array(a['mean'])-prior[name]['mean'])))
  for job_ in cf.as_completed(jobs):
   wr.writerows(job_.result());f.flush()
 z=readcsv(O/'coding.csv')
 report=dict(start=start,end=now(),n=len(z),same_stop=sum(r['status']=='same_stop'for r in z),failed=sum(r['status']not in ('pass','same_stop')for r in z),max_abs=max(float(r['max_abs'])for r in z),completions=sum(int(r['M'])for r in z),sensitivity=extra)
 dump(T/'coding_check.json',report)
 print(report)
 assert report['failed']==0 and max(extra.values())<=1.e-6
