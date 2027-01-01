"""Synthetic-only acceptance harness. No data loader. Time in seconds."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import numpy as np, time, math, sys
from scipy.special import expit
from scipy.optimize import minimize
from scipy.linalg import solve_triangular
from scipy.stats import norm
def rng(h,t,b=0,m=0):
 return np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261220,h,t,b,m])))
class Stop(ValueError):pass
def guard(ok,err):
 if not ok:raise Stop(err)
def input_check(items):
 guard(227075 not in items,'FORBIDDEN_INPUT')
 guard(set(items)<=set([227510,227511,226630,*range(226569,226577)]),'UNKNOWN_OUTPUT')
def synthetic():
 g=rng(0,4); n=9845; a=g.normal(size=n);z=g.normal(size=n)
 age=np.clip(65+15*g.normal(size=n),18,97); lag=np.log1p(g.lognormal(3.8,.89,n))
 phys=np.column_stack([63-3*a+11*g.normal(size=n),102+6*a+18*g.normal(size=n),np.exp(.4*a+.69*g.normal(size=n)),np.exp(5.1-.16*a+.5*g.normal(size=n))])
 phys[:,:2]=np.maximum(phys[:,:2],[15,40])
 u=g.random(n); v=g.random(n)
 phys[u<.04,3]=np.nan;phys[(u<.035),2]=np.nan;phys[v<.0045,0]=np.nan;phys[v<.0042,1]=np.nan
 def cat(p):return np.eye(len(p))[g.choice(len(p),n,p=p),1:]
 unit=cat([.33,.09,.32,.11,.15]);era=cat([.31,.21,.21,.19,.08]);cci=cat([.62,.06,.09,.23])
 proc=g.random(n)<.24;ventobs=g.random(n)>.016;medobs=g.random(n)>.026
 def flag(b):return g.random(n)<expit(b+.43*a)
 fixed=np.column_stack([g.random(n)<.57,unit,era,cci,proc,flag(1.6)&ventobs,flag(-.19)&medobs,flag(1.1)&medobs,flag(.85)&medobs,ventobs,medobs])
 assert fixed.shape[1]==19
 def stream(b,d):
  q=g.random(n);vv=g.random(n)
  hi=expit(b+.66*a+.43*z+d);obs=expit((.45 if b>-2.6 else -2)+.33*a-.38*unit[:,0])
  x=np.stack([np.where(q<hi*k,2,(vv<obs*j).astype(int)) for k,j in [(.46,.83),(1.,1.)]],axis=1)
  return x
 r=stream(-2.19,0.); d=stream(-2.86,.5*proc)
 lab=np.stack([r,d],axis=2)
 alt=lab[:,1,:].copy()
 for j in range(2):
  missing=g.random(n)<.02;alt[missing,j]=np.maximum(alt[missing,j],g.choice(3,sum(missing)))
 strict=lab[:,1,:].copy();strict[g.random(strict.shape)<.028]=0
 y=(g.random(n)<expit(-1.32+.53*a+.28*proc+.024*(age-65)+.14*(r[:,1]==2)+.15*(d[:,1]==2))).astype(float)
 return fixed,np.column_stack([age,lag]),phys,lab,alt,strict,y
def spline(x,kn):
 a,b,c=kn;guard(a<b<c,'KNOTS')
 return (np.maximum(0,x-a)**3-((c-a)*np.maximum(0,x-b)**3-(b-a)*np.maximum(0,x-c)**3)/(c-b))/(c-a)**2
def static(f,x,kn=None):
 if kn is None:kn=np.quantile(x,[.1,.5,.9],axis=0).T
 return np.column_stack([np.ones(len(x)),f,x,*[spline(a,k) for a,k in zip(x.T,kn)]]),kn
def sx(f,x,V):
 mis=~np.isfinite(V);v=V.copy();v[:,2:]=np.log(v[:,2:]);v=np.where(mis,np.nanmedian(v,axis=0),v)
 base=np.column_stack([x,v]);kn=np.quantile(base,[.1,.5,.9],axis=0).T
 a=np.column_stack([base,*[spline(t,k)for t,k in zip(base.T,kn)],f,mis])
 sd=a.std(0);a=(a[:,sd>1e-7]-a.mean(0)[sd>1e-7])/sd[sd>1e-7]
 return np.column_stack([np.ones(len(x)),a])
def support(X,L,cut=.10,require=True):
 parts=[];cond=[]
 for y in L.T:
  Y=np.eye(3)[y][:,1:];pi=Y.mean(0);guard(pi.min()>0,'ABSENT')
  def fn(b):
   a=b.reshape(-1,2);eta=X@a;p=np.exp(eta);den=1+p[:,0]+p[:,1]
   g=X.T@(p/den[:,None]-Y);g[1:]+=a[1:]
   return np.log(den).sum()-(eta*Y).sum()+.5*b[2:]@b[2:],g.ravel()
  fit=minimize(fn,np.zeros(2*X.shape[1]),method='L-BFGS-B',jac=True,options={'ftol':1e-12,'gtol':1e-7,'maxiter':1000})
  guard(fit.success,'SUPPORT_FIT')
  p=np.exp(X@fit.x.reshape(-1,2));p/=1+p.sum(1,keepdims=True)
  parts.append(p);cond.append(p/pi)
 O=np.column_stack(cond).min(1)>=cut;w=[]
 for g,p in zip(L.T,parts):
  for j in (1,2):w.append(1/p[O&(g==j),j-1])
 return O,gates(O,w,require)
def gates(O,w,require=True):
 guard(all(len(a) for a in w),'EMPTY')
 ess=min(a.sum()**2/(a@a)for a in w);share=max(a.max()/a.sum() for a in w)
 if require:
  guard(O.mean()>=.70,'RETENTION');guard(ess>=100,'ESS');guard(share<=.05,'SHARE')
 return [int(O.sum()),float(ess),float(share)]
def budget(V):
 guard((np.isnan(V).mean(0)<=.30).all(),'MISSING')
 guard((np.isfinite(V).sum(0)>=5).all(),'DONORS')
def scale(a):
 sd=a.std(0);good=sd>1e-10;good[0]=False
 return np.column_stack((np.ones(len(a)),(a[:,good]-a.mean(0)[good])/sd[good]))
def chains(X,V,L,y,h,b,M,cycles=20):
 """PMM type 1. Cache fixed sums for complete rows. Tied donor ranks randomized by permutation."""
 budget(V);A=scale(np.column_stack((X,y,*[np.eye(3)[t][:,1:]for t in L.T])))
 p=A.shape[1];bad=np.isnan(V);rows=np.any(bad,1);W=V[rows];miss=bad[rows];M0=A[rows]
 base=np.column_stack((A[~rows],V[~rows]));B=base.T@base
 setup=[]
 for j in range(4):
  idx=np.where(miss[:,j])[0];q=np.where(~miss[:,j])[0];cols=np.delete(np.arange(p+4),p+j)
  setup.append((idx,q,cols,V[~bad[:,j],j]))
 results=[]; traces=np.zeros((M,cycles,4))
 for m in range(M):
  g=rng(h,3,b,m+1);C=np.column_stack((M0,W));C=C.copy(order='C')
  for j,(i,q,k,v) in enumerate(setup):C[i,p+j]=g.choice(v,len(i))
  for t in range(cycles):
   for j,(i,q,k,v) in enumerate(setup):
    if not len(i):continue
    T=C[q];S=B+T.T@T;ix=p+j
    D=S[np.ix_(k,k)];xy=S[k,ix]
    D.flat[::len(k)+1]+=1.e-5*np.diag(D)
    R=np.linalg.cholesky(D);z=g.standard_normal(len(k))
    beta=np.linalg.solve(D,xy)
    sse=S[ix,ix]-2*beta@xy+beta@S[np.ix_(k,k)]@beta
    draw=beta+np.linalg.solve(R.T,z)*math.sqrt(max(0.,sse)/g.chisquare(len(v)-len(k)))
    cf=np.insert(beta,ix,0.);pred=np.concatenate((base@cf,T@cf))
    recipient=C[i][:,k]@draw
    key=g.permutation(len(pred));order=key[np.argsort(pred[key])];fit=pred[order]
    pos=np.searchsorted(fit,recipient);local=np.clip(pos[:,None]+np.arange(-5,5),0,len(fit)-1)
    dist=abs(fit[local]-recipient[:,None])
    dist[(pos[:,None]+np.arange(-5,5)<0)|(pos[:,None]+np.arange(-5,5)>=len(fit))]=np.inf
    ind=np.argpartition(dist,4,axis=1)[:,:5];row=np.arange(len(i))
    pick=order[local[row,ind[row,g.integers(0,5,len(i))]]]
    pool=np.r_[base[:,ix],T[:,ix]];C[i,ix]=pool[pick];traces[m,t,j]=C[i,ix].mean()
  out=V.copy();out[rows]=C[:,p:]
  guard(np.isfinite(out).all(),'PMM');results.append(out)
 return results,traces
def diagnostics(t,V):
 a=t[:,-10:,:];z=a.reshape(-1,5,4);W=z.var(1,ddof=1).mean(0);B=z.mean(1).var(0,ddof=1)*5
 r=np.sqrt(.8+np.divide(B,5*W,out=np.ones(4)*.2,where=W>0))
 diff=abs(a[:,:5].mean((0,1))-a[:,5:].mean((0,1)))/np.nanstd(V,0,ddof=1)
 return [r.tolist(),diff.tolist(),bool((r<=1.05).all()and(diff<=.1).all())]


def checkcells(L,y,O):
 for a in L.T:
  for k in (1,2):
   z=y[(a==k)&O]
   guard(min(z.sum(),len(z)-z.sum())>=20,'SPARSE')
def profile(L,y):
 r,d=L.T
 groups=np.where((r==2)&(d==2),0,np.where(r==2,1,np.where(d==2,2,np.where((r==0)&(d==0),4,3))))
 def calc(mask):
  n=int(mask.sum());k=int(y[mask].sum())
  if min(k,n-k)<20:return None
  p=k/n;z=norm.ppf(.975);a=(p+z*z/(2*n))/(1+z*z/n);b=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
  return [n,k,p,a-b,a+b]
 return [calc(groups==j) for j in range(3)]+[calc(groups>=3)]+([calc(groups==3),calc(groups==4)]if all(calc(groups==j) for j in [3,4]) else [None,None])
def regression(A,y):
 b=np.zeros(A.shape[1]);b[0]=-1.
 for j in range(200):
  p=expit(A@b);u=A.T@(y-p)
  guard(np.all(np.abs(b)<45),'SEPARATION')
  if np.max(np.abs(u))<1e-6:break
  H=A.T@(A*(p*(1-p))[:,None])
  try:b+=np.linalg.solve(H,u)
  except np.linalg.LinAlgError:raise Stop('SINGULAR')
 else:raise Stop('ITERATION')
 guard(not np.all((A@b)*(2*y-1)>0),'SEPARATION')
 guard(np.max(np.abs(A@b))<19.0,'SEPARATION')
 H=A.T@(A*(p*(1-p))[:,None])
 guard(np.isfinite(b).all() and np.linalg.cond(H)<1e12,'SINGULAR')
 return b
def estimates(X,v,L,y,targets,lim,verify=False,binary=False):
 a=np.clip(v,*lim);a[:,2:]=np.log(a[:,2:]);F=scale(np.column_stack([X,a]))
 guard(F.shape[1]==28,'DESIGN')
 out=[];err=0.
 for t,pair in enumerate(L.T):
  G=np.column_stack([F,pair==0,pair==2]) if not binary else np.column_stack([F,pair==2])
  b=regression(G,y);eta=F@b[:28];lo=expit(eta);hi=expit(eta+b[-1])
  for O in targets:out.extend([hi[O].mean(),lo[O].mean(),100*(hi[O]-lo[O]).mean(),b[-1]])
  if verify:
   from independent import refit
   ref=refit(X,v,pair,y,targets,lim)
   err=max(err,float(np.max(abs(np.array(ref)-out[-len(ref):]))))
   guard(err<=1e-6,'VERIFY')
 p=np.array(out).reshape(-1,len(targets),4)
 d=np.stack([p[j,:,2]-p[j+1,:,2] for j in range(0,len(p),2)])
 vals=[*p[0,0],*p[1,0],d[0,0],p[0,0,3]-p[1,0,3]]
 if len(p)>2:vals.extend([d[0,1],d[1,1],d[0,1]-d[1,1]])
 return np.array(vals),err
def design(h):
 f,x,V,l,alt,strict,y=synthetic()
 n=7628 if h==72 else 9845
 f,x,V,l,alt,strict,y=[a[:n] for a in [f,x,V,l,alt,strict,y]]
 L=np.column_stack([l[:,1],l[:,0]]) if h==72 else l[:,0]
 X,kn=static(f,x);P=sx(f,x,V)
 O,stats=support(P,L[:,:2]);targets=[O];arr=[stats]
 if h==72:
  O2,s2=support(P,L);targets.append(O2);arr.append(s2)
 return (f,x,V,L,y,X,targets,np.nanquantile(V,[.01,.99],axis=0),arr,alt,strict)
def run(D,h,b,M=2,cycles=20,refit=False,verify=False):
 f,x,V,L,y,X,targets,lim,stats,*_=D
 n=len(y);idx=rng(h,2,b).integers(0,n,n) if b else np.arange(n)
 X,V,L,y=[a[idx] for a in [X,V,L,y]]
 if refit:
  X,_=static(f[idx],x[idx]);lim=np.nanquantile(V,[.01,.99],axis=0);P=sx(f[idx],x[idx],V)
  targets=[support(P,L[:,:k])[0] for k in range(2,L.shape[1]+1,2)]
 else:targets=[O[idx] for O in targets]
 if b==0:
  for i,O in enumerate(targets):checkcells(L[:,:2*i+2],y,O)
 comp,tr=chains(X,V,L,y,h,b,M,cycles);di=diagnostics(tr,V)
 if b==0 and M==50 and not di[-1]:
  cycles=40;comp,tr=chains(X,V,L,y,h,b,M,cycles);di=diagnostics(tr,V)
  guard(di[-1],'MICE')
 out=[];e=0.
 for u in comp:
  est,delta=estimates(X,u,L,y,targets,lim,verify);out.append(est);e=max(e,delta)
 return np.array(out),e,di,cycles
def failure(nbad,nattempt,final=False):
 if final:guard(nbad/nattempt<=.05 and nattempt-nbad>=2000,'FAILURE_RATE')
 else:guard(nattempt<=2100 and nbad<=100,'FAILURE_RATE')
