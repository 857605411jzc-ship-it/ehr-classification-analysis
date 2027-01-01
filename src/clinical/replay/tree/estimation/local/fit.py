from common import *
from independent import refit
from functools import lru_cache
import concurrent.futures as cf
keys='muR2 muR1 deltaR logOR_R muD2 muD1 deltaD logOR_D psi diff_logOR psi72_in72 psi24_in72 diff_joint'.split()
@lru_cache(None)
def get(h):
 assert read(A/'bridge.json')['pass']
 z=np.load(P/f'design_{h}.npz');y=np.load(P/'outcome.npz')['y'][z['mask']]
 return (*(z[k] for k in ['f','x','V','L']),y,z['X'],list(z['targets']),z['lim'],[],z['alt'],z['strict'])
def gates(h):
 f,x,V,L,y,X,targets,lim,*_=get(h)
 e.budget(V)
 out={}
 for i,t in enumerate(targets):
  e.checkcells(L[:,:2*i+2],y,t)
  for nm,s in zip((['R72','D72','R24','D24'] if h==72 else ['R24','D24']),L[:,:2*i+2].T):
   for val in [1,2]:
    a=y[(s==val)&t];out[('joint_'if i else 'primary_')+nm+'_'+str(val)]=[len(a),int(a.sum()),int(len(a)-a.sum())]
 if h==72:
  cv=np.load(P/'design_72.npz')['cv']
  r,d=L[:,:2].T
  g=[(r==2)&(d==2),(r==2)&(d!=2),(r!=2)&(d==2),(r!=2)&(d!=2)]
  g+=[g[-1]&((r==1)|(d==1)),(r==0)&(d==0)]
  prof=e.profile(L[:,:2],y)
  if None in prof[:4]:prof=[None]*6
  table=[]
  for j,m in enumerate(g):
   if j>3 and not prof[j]:continue
   n=int(m.sum());k=int(y[m].sum())
   result=dict(name=['both','R_only','D_only','neither','any_measured','neither_measured'][j],n=n)
   if prof[j]:
    p=k/n;z=1.959964
    w=np.array([p+z*z/2/n+a*z*np.sqrt(p*(1-p)/n+z*z/(4*n*n)) for a in [-1,1]])/(1+z*z/n)
    assert min(k,n-k)>=20 and max(abs(w-np.array(prof[j][-2:])))<1e-7
    result.update(events=k,nonevents=n-k,risk=p,wilson=w.tolist())
   if j<4:
    q=cv[m];mis=int(np.isnan(q).sum())
    result.update(coverage=np.nanquantile(q,[.25,.5,.75]).tolist(),coverage_missing=mis if mis==0 or mis>=11 else 'masked')
   if j in (1,2):
    a=int(((d if j==1 else r)[m]==1).sum())
    if min(a,n-a)>=20:result['other_observed']=a
   table.append(result)
  dump(T/'profile.json',table)
 return out
def verified(h,b,M):
 f,x,V,L,y,X,targets,lim,*_=get(h)
 n=len(y);ii=e.rng(h,2,b).integers(0,n,n) if b else np.arange(n)
 X,V,L,y=[a[ii] for a in [X,V,L,y]];targets=[a[ii]for a in targets]
 di={}
 for c in ([20,40] if not b else [20]):
  vs,tr=e.chains(X,V,L,y,h,b,M,c);di[c]=e.diagnostics(tr,V)
  if b:break
  np.save(P/f'mean_{h}_{c}.npy',tr)
  a=tr[:,-10:].reshape(-1,5,4)
  assert (a.var(1).mean(0)>0).all()
  dump(T/f'mixing_{h}.json',di)
  if di[c][-1]:break
 if not b:e.guard(di[c][-1],'MICE')
 out=[];errs=[]
 for u in vs:
  a,_=e.estimates(X,u,L,y,targets,lim)
  z=np.array([refit(X,u,p,y,targets,lim)for p in L.T]).reshape(L.shape[1],len(targets),4)
  r,d=z[:2,0];val=[*r,*d,r[2]-d[2],r[3]-d[3]]
  if h==72:
   late=z[0,1,2]-z[1,1,2];early=z[2,1,2]-z[3,1,2]
   val.extend([late,early,late-early])
  err=np.abs(a-val)
  assert err.max()<=1e-6
  errs.append(err.tolist());out.append(a)
 return np.array(out),errs,di[c],c
def original():
 dump(T/'order.json',keys)
 dump(T/'cells.json',{h:gates(h)for h in [72,24]})
 for h in [72,24]:
  a,err,d,c=verified(h,0,50)
  dump(T/f'reference_{h}.json',dict(mean=a.mean(0).tolist(),errors=err,cycles=c))
  np.save(P/f'original_{h}.npy',a)
  print('reference PASS',h,'cycles',c,'errors',np.max(err),flush=True)

def job(args):
 h,mode,b0,b1=args;res=[]
 for b in range(b0,b1):
  st=time.perf_counter()
  rec=dict(h=h,b=b,mode=mode)
  try:
   if mode=='primary' and (b<=20 or b==2000):a,err,d,c=verified(h,b,2)
   else:a,err,d,c=e.run(get(h),h,b,cycles=40 if mode=='long' else 20,refit=(mode=='renew'))
   assert np.isfinite(a).all()
   rec.update(value=a.tolist(),di=d,cycles=c,check=err if isinstance(err,list) else None)
  except (e.Stop,np.linalg.LinAlgError) as why:
   rec.update(fail=str(why))
  rec['seconds']=round(time.perf_counter()-st,5);res.append(rec)
 return res
def boot():
 for h in (72,24):assert (T/f'reference_{h}.json').exists()
 fpath=O/'attempts.jsonl'
 old={} if not fpath.exists() else {(r['mode'],r['h'],r['b']):r for s in fpath.read_text().splitlines() for r in [json.loads(s)]}
 def submit(pool,log,tasks):
  for fut in cf.as_completed([pool.submit(job,args) for args in tasks]):
   for r in fut.result():
    k=(r['mode'],r['h'],r['b'])
    assert k not in old
    old[k]=r
    print(json.dumps(r,separators=(',',':'),allow_nan=False),file=log)
   log.flush()
   if len(old)%200==0:print(now(),len(old),flush=True)
 with fpath.open('a') as log,cf.ProcessPoolExecutor(max_workers=6)as pool:
  for modes,n in [(['primary'],2000),(['renew','long'],100)]:
   jobs=[]
   for i in range(1,n+1,10):
    for h in (72,24):
     for m in modes:
      jobs.extend([(h,m,i,i+10)] if not any((m,h,j)in old for j in range(i,i+10)) else [(h,m,j,j+1) for j in range(i,i+10) if (m,h,j)not in old])
   submit(pool,log,jobs)
   if n==2000:
    for h in (72,24):
     while True:
      z=[r for (k,hh,b),r in old.items()if k=='primary' and hh==h]
      c=len(z);bad=sum('fail' in r for r in z)
      need=2000-c+bad
      if not need or c>=2100 or bad>100:break
      submit(pool,log,[(h,'primary',i,i+1) for i in range(c+1,min(2100,c+need)+1)])
 print(now(),'done',flush=True)
if __name__=='__main__':
 if 'boot' not in sys.argv:original()
 if 'reference' not in sys.argv:boot()
