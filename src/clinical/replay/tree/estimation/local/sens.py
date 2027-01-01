"""Eight original-sample sensitivity estimates, no resampling.
Run only after authorized linkage, budget and main reference gates pass.
Input is the sealed design and single-link result. No source database is queried.
"""
from common import *
from fit import get
from types import FunctionType
from scipy.special import expit
from scipy.optimize import minimize

guard, gates = e.guard, e.gates
ARMS = ('chart','strict','q05','q20','raw','complete','mismatch','binary')
COLS = ('mu_R2','mu_R1','delta_R','log_OR_R','mu_D2','mu_D1','delta_D',
        'log_OR_D','psi','log_OR_R_minus_D')
VARS = ('map','hr','cr','plt')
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

def support_for(A,labs,binary,cut,log):
    for label in labs.T:
        guard(all((label==k).any() for k in (1,2)), 'ABSENT')
    def recorded_gate(O,w,require=True):
        log.update(n=int(O.sum()),retained=float(O.mean()))
        guard(len(w)==4 and all(len(x) for x in w),'EMPTY')
        guard(all(np.isfinite(x).all() and (x>0).all() for x in w),'NONFINITE_SUPPORT')
        ess=[float(x.sum()**2/(x@x)) for x in w]
        share=[float(x.max()/x.sum()) for x in w]
        guard(np.isfinite(ess+share).all(),'NONFINITE_SUPPORT')
        log.update(ess=ess,max_share=share,min_ess=min(ess),max_weight_share=max(share))
        return e.gates(O,w,require)
    fn=binary_support if binary else e.support
    trace=FunctionType(fn.__code__,dict(fn.__globals__,gates=recorded_gate),
                       fn.__name__,fn.__defaults__,fn.__closure__)
    return (trace(A,labs) if binary else trace(A,labs,cut))[0]

def diag(t,V,cycles):
    report=dict(cycles=cycles,variables={})
    ok=True
    for j,name in enumerate(VARS):
        obs=V[np.isfinite(V[:,j]),j]
        if len(obs)==len(V):
            report['variables'][name]={'status':'no_missing'}
            continue
        a=t[:,-10:,j]
        guard(a.shape==(50,10) and np.isfinite(a).all(),'TRACE')
        z=a.reshape(-1,5)
        w=z.var(1,ddof=1).mean()
        b=z.mean(1).var(ddof=1)*5
        sd=obs.std(ddof=1)
        if np.ptp(a)==0:
            report['variables'][name]=dict(status='constant_trace',donor_pool=int(len(obs)),
                donor_values=int(len(np.unique(obs))),rhat=None,drift=0.0)
            continue
        guard(w>0 and np.any(np.ptp(z,axis=1)>0),'CHAIN_WITHOUT_WITHIN_VARIATION')
        guard(sd>0,'UNDEFINED_SCALE')
        rhat=float(np.sqrt(.8+b/(5*w)))
        drift=float(abs(a[:,:5].mean()-a[:,5:].mean())/sd)
        guard(np.isfinite([rhat,drift]).all(),'NONFINITE_DIAGNOSTIC')
        valid=rhat<=1.05 and drift<=.10
        report['variables'][name]=dict(status='ok' if valid else 'threshold',rhat=rhat,drift=drift)
        ok=ok and valid
    report['pass']=bool(ok)
    return report

def analyze(name,D,conflict,row):
    f,x,V,L,y,X,targets,lim,stats,alt,strict=D
    rows=np.ones(len(y),dtype=bool)
    if name=='complete': rows=np.isfinite(V).all(axis=1)
    if name=='mismatch': rows=~conflict
    guard(rows.any(),'EMPTY_SAMPLE')
    l=L[rows].copy()
    if name=='chart': l[:,:2]=alt[rows]
    if name=='strict': l[:,:2]=strict[rows]
    binary=name=='binary'
    if binary: l[l==0]=1
    labs=l[:,:2]
    cut={'q05':.05,'q20':.20}.get(name,.10)
    F,A,U,Y=f[rows],x[rows],V[rows],y[rows]
    row.update(n=len(Y),cut=cut,binary=binary,stage='support',support={})
    e.budget(U)
    fix=e.static(F,A)[0]
    O72=support_for(e.sx(F,A,U),labs,binary,cut,row['support'])
    if name=='raw': guard(np.array_equal(O72,targets[0]),'SUPPORT_REPLAY')
    row['stage']='observed_cells'
    e.checkcells(labs,Y,O72)
    row['event_gate']='pass'
    cap=np.nanquantile(U,[.01,.99],axis=0) if name!='raw' else [-np.inf,np.inf]
    row['stage']='imputation'
    if name=='complete':
        comp=[U]
        row.update(M=1,cycles=0)
    else:
        for cycles in [20,40]:
            row.update(M=50,cycles=cycles)
            comp,t=e.chains(fix,U,l,Y,72,0,50,cycles)
            d=diag(t,U,cycles)
            row['diagnostics'].append(d)
            if d['pass']: break
        guard(d['pass'],'MICE')
    row['stage']='fit'
    vals=[]
    for j,u in enumerate(comp,1):
        row['completion']=j
        value=e.estimates(fix,u,labs,Y,[O72],cap,binary=binary)[0]
        guard(value.shape==(10,) and np.isfinite(value).all(),'NONFINITE_ESTIMATE')
        vals.append(value)
    avg=np.asarray(vals).mean(axis=0)
    guard(np.isfinite(avg).all(),'NONFINITE_ESTIMATE')
    row.update(status='ok',stage='done',mean=avg.tolist(),psi=float(avg[8]),
               OR_R=float(np.exp(avg[3])),OR_D=float(np.exp(avg[7])))

def main():
    dest=T/'sensitivity.json'
    if dest.exists():
        raise FileExistsError("Sensitivity archive already exists")
    D=get(72)
    f,x,V,L,y,X,targets,lim,stats,alt,strict=D
    with np.load(P/'design_72.npz',allow_pickle=False) as z:
        mask=z['mask']
    with np.load(P/'outcome.npz',allow_pickle=False) as z:
        mismatch=z['mismatch']
    guard(mask.dtype.kind=='b' and mask.ndim==1 and mask.shape==mismatch.shape,'KEY_ALIGNMENT')
    guard(np.isin(mismatch,[0,1]).all() and matches_reference(int(mismatch.sum())),'CONFLICT_AUDIT')
    conflict=mismatch[mask].astype(bool,copy=False)
    n=len(y)
    guard(n==7628 and mask.sum()==n and y.shape==(n,) and np.isin(y,[0,1]).all(),'DESIGN')
    guard(L.shape==(n,4) and alt.shape==strict.shape==(n,2),'LABEL_SHAPE')
    guard(all(np.isin(a,[0,1,2]).all() for a in [L,alt,strict]),'LABEL_CODE')
    guard(len(targets[0])==n and np.sum(targets[0])==7356,'SUPPORT_REPLAY')
    result=dict(started=now(),script_sha256=sha(Path(__file__)),
        columns=list(COLS),state_order=['R1','R2','D1','D2'],
        threshold=dict(min_retained=.70,min_ess=100,max_share=.05,min_events_each=20,
            min_nonevents_each=20,max_missing=.30,min_donors=5,max_rhat=1.05,max_drift=.10),
        scale='mu: probability; delta,psi: percentage points; logs: natural',
        note='72h original-sample point checks. 50 completions except observed complete cases. No bootstrap interval.',
        withheld=['q05:24_in_72:weight_share','q05:intersection:weight_share'],
        event_output='Gate only. No raw event cells, identifiers or conflict labels.',
        arms={})
    for name in ARMS:
        start=time.perf_counter()
        row=dict(status='pending',stage='setup',event_gate='not_evaluated',diagnostics=[],mean=None,psi=None)
        result['arms'][name]=row
        try:
            analyze(name,D,conflict,row)
        except e.Stop as exc:
            row.update(status='stop',reason=str(exc))
            if row['stage']=='observed_cells':row['event_gate']='withheld'
            if str(exc) in ('SUPPORT_REPLAY','VERIFY'):
                result['halted']=name
                raise
        except (np.linalg.LinAlgError,ArithmeticError) as exc:
            row.update(status='stop',reason=type(exc).__name__)
        except Exception as exc:
            row.update(status='abort',reason=type(exc).__name__)
            result['halted']=name
            raise
        finally:
            row.update(seconds=round(time.perf_counter()-start,4))
            dump(dest,result)
    result['finished']=now()
    result['stops']=[name for name in ARMS if result['arms'][name]['status']!='ok']
    dump(dest,result)
    print('Sensitivity checks complete.')

if __name__=='__main__':main()
