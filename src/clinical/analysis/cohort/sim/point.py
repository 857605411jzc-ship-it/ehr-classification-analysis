"""Acceptance tests on generated arrays. Pin process to one logical CPU on Windows."""
import ctypes,os
if os.name=='nt':
 k=ctypes.windll.kernel32
 handle=ctypes.c_void_p(-1);mask=ctypes.c_size_t();sy=ctypes.c_size_t()
 assert k.GetProcessAffinityMask(handle,ctypes.byref(mask),ctypes.byref(sy))
 single=mask.value & -mask.value
 assert k.SetProcessAffinityMask(handle,ctypes.c_size_t(single))
 print('single CPU mask',single,flush=True)
from engine import *
import json,platform
from pathlib import Path
here=Path(__file__).parent
def timed(f):
 s=time.perf_counter();c=time.process_time();obj=f()
 return obj,[time.perf_counter()-s,time.process_time()-c]
def binary_support(A,labs):
 parts=[];ratios=[]
 for y in labs.T:
  obs=(y==2).astype(float)
  def fn(b):
   eta=A@b;res=expit(eta)-obs;grad=A.T@res;grad[1:]+=b[1:]
   return np.logaddexp(0,eta).sum()-obs@eta+.5*b[1:]@b[1:],grad
  fit=minimize(fn,np.zeros(A.shape[1]),method='L-BFGS-B',jac=True,options={'ftol':1e-12,'gtol':1e-7,'maxiter':1000})
  guard(fit.success,'SUPPORT_FIT')
  p=expit(A@fit.x)
  for k,pr in ((1,1-p),(2,p)):
   group=y==k;parts.append((group,pr));ratios.append(pr/group.mean())
 O=np.min(np.array(ratios),axis=0)>=.10
 return O,gates(O,[1/p[g&O]for g,p in parts])
def test():
 res={}
 def trigger(name,f):
  try:f()
  except Stop as ex:assert str(ex)==name,(ex,name);res[name]='PASS';return
  raise RuntimeError(name)
 trigger('FORBIDDEN_INPUT',lambda:input_check([227510,227075]))
 V=np.zeros((100,4));V[:31,2]=np.nan;trigger('MISSING',lambda:budget(V))
 V[30,2]=0;budget(V)
 T=np.ones(240,dtype=bool);y=np.tile([0.,1.],120)
 trigger('SEPARATION',lambda:regression(np.column_stack((np.ones(240),y)),y))
 trigger('FAILURE_RATE',lambda:failure(111,2100,True))
 trigger('ESS',lambda:gates(T,[np.ones(99)]))
 trigger('SHARE',lambda:gates(T,[np.r_[np.ones(219),12.]]))
 trigger('RETENTION',lambda:gates(np.arange(240)<167,[np.ones(120)]))
 trigger('SPARSE',lambda:checkcells((1+y.astype(int))[:,None],y,T))
 gates(T,[np.ones(100)])
 state=lambda t,u,x:0 if t<0 or t>=72 or u>=72 else int(x>200)+1
 assert [state(0,1,200),state(72,70,230),state(1,72,202),state(71,71,201)]==[1,0,0,2]
 assert [H>72 for H in (71.99,72,72.01)]==[False,False,True]
 res['edges']='PASS'
 return res
def main():
 sol={'guards':test(),'versions':[platform.python_version(),np.__version__,__import__('scipy').__version__]}
 for h in [72,24]:
  d=design(h);f,x,V,L,y,X,T,lim,stats,alt,strict=d
  z=sol[h]={'N':len(y),'event':int(sum(y)),'missing':np.isnan(V).sum(0).tolist(),'counts':[np.bincount(k).tolist()for k in L.T],'profile':profile(L[:,:2],y),'support':stats}
  print(h,'TESTS',sol['guards'],flush=True)
  bench={}
  for m in [2,5,10]:
   jobs=[timed(lambda:run(d,h,j,m)) for j in range(1,4)]
   bench[m]=[t for a,t in jobs]
  z['bench']=bench
  print(h,bench,flush=True)
  (a,e,di,c),t=timed(lambda:run(d,h,0,50,verify=True))
  z.update(check50err=e,diag=di,cycles=c,m50=a.mean(0).tolist(),pointtime=t)
  print(h,e,di,c,t,flush=True)
  if h==72:
   sens={}
   for name in ['chart','strict','q05','q20','raw','complete','mismatch_proxy','binary']:
    ok=np.ones(len(y),bool)
    if name=='complete':ok=np.isfinite(V).all(1)
    if name=='mismatch_proxy':ok[0]=False
    l=L[ok].copy()
    if name=='chart':l[:,:2]=alt[ok]
    if name=='strict':l[:,:2]=strict[ok]
    binary=name=='binary'
    if binary:l[l==0]=1
    labs=l[:,:2]
    xv=V[ok];fix=static(f[ok],x[ok])[0]
    O,s=binary_support(sx(f[ok],x[ok],xv),labs) if binary else support(sx(f[ok],x[ok],xv),labs,{'q05':.05,'q20':.2}.get(name,.1))
    checkcells(labs,y[ok],O)
    lim2=np.nanquantile(xv,[.01,.99],axis=0) if name!='raw' else [-np.inf,np.inf]
    comp=[xv] if name=='complete' else chains(fix,xv,l,y[ok],h,0,50,c)[0]
    vals=[estimates(fix,u,labs,y[ok],[O],lim2,binary=binary)[0][8] for u in comp]
    sens[name]=[s,float(np.mean(vals))]
    print(name,s,flush=True)
   z['sens']=sens
  (here/'test.json').write_text(json.dumps(sol,indent=2))
if __name__=='__main__':main()
