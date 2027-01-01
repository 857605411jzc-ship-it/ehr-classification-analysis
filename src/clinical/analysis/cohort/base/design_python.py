"""Independent Python arm. Stream-derived data, explicit spline and type-7 calculation."""
from stream_large import csv,P,math
import numpy as np
from scipy.optimize import fmin_l_bfgs_b
def source_rows():
    z={}
    for key in ['process','profile','therapy','chart','labs']:
        with (P/(key+'_py.csv')).open(encoding='utf8',newline='') as f:
            num=0
            for r in csv.DictReader(f):
                pid=int(r.pop('pid'))
                prev=z.setdefault(pid,{})
                assert not prev.keys() & r.keys()
                prev.update(r)
                num+=1
        assert num==len(z)==10762
    return sorted(z.items())
def q7(arr,p):
    a=sorted(x for x in arr if x is not None)
    point=p*(len(a)-1)
    j=int(point)
    frac=point-j
    return (1-frac)*a[j]+frac*a[min(j+1,len(a)-1)]
def spline(x,knots):
    a,b,c=knots
    return x,(max(x-a,0)**3 - (c-a)/(c-b)*max(x-b,0)**3 + (b-a)/(c-b)*max(x-c,0)**3)/(c-a)**2
def design(data,h,ward='u5'):
    cohort=[(i,d)for i,d in data if d['land'+str(h)]=='1']
    raw=[]
    vals=[]
    labels=[]
    binary=[]
    for i,row in cohort:
        fields=[float(row[k]) if row[k] else None for k in ('mb','hr','cr','plt')]
        raw.append(fields)
        vals.append([float(row['age']),math.log(1+float(row['icu_hours']))]+fields[:2]+[math.log(v) if v else None for v in fields[2:]])
        flags=lambda *s:int(any(row[k]=='1' for k in s))
        cat=[int(row['sex']=='M')]
        cat.extend(int(int(row[ward])==u)for u in (2,3,4,5))
        cat.extend(int(int(row['era'][:4])==u)for u in (2011,2014,2017,2020))
        cat.extend(int(int(row['histcat'])==c)for c in (1,2,3))
        cat.extend([flags('received','operated','pacu'),flags('device','invasive'),flags('pressor'),flags('sedative'),
                  flags('opioid'),flags('vent_src','device_obs'),flags('med_src')])
        binary.append(cat)
        labels.append([int(row[k]) for k in ('r24','d24','r72','d72')])
    bounds=[(q7(v,.01),q7(v,.99))for v in zip(*raw)]
    med=[q7(v,.5) for v in zip(*vals)]
    filled=[[v if v is not None else m for v,m in zip(vs,med)]for vs in vals]
    knots=[[q7(v,p)for p in (.1,.5,.9)]for v in zip(*filled)]
    cuts=[];basis=[];base=[]
    for observed,values,categories in zip(raw,filled,binary):
        clip=[max(lo,min(hi,x))if x is not None else float('nan')for x,(lo,hi)in zip(observed,bounds)]
        cuts.append(clip)
        s=[t for x,k in zip(values,knots)for t in spline(x,k)]
        basis.append(s+categories+[int(v is None)for v in observed])
        base.append(s[:4]+[clip[0]/10,clip[1]/10,math.log(clip[2]),math.log(clip[3])]+categories)
    z=np.array(basis)
    centered=z-np.add.reduce(z,axis=0)/len(z)
    scaled=centered/np.sqrt(np.add.reduce(centered**2,axis=0)/len(z))
    return dict(pid=np.array([i for i,row in cohort],dtype='int64'),Z=z,X=np.column_stack([np.ones(len(cohort)),scaled]),
                y=np.array(labels),base=np.array(base),bounds=np.array(bounds),cuts=np.array(cuts),med=np.array(med),knots=np.array(knots))
def fit(X,state):
    ref=np.arange(len(X))
    def probs(w):
        out=np.zeros((len(X),3))
        out[:,1:]=X@w.reshape(-1,2)
        out-=np.max(out,axis=1,keepdims=True)
        np.exp(out,out=out)
        out/=np.sum(out,axis=1,keepdims=True)
        return out
    def objective(w):
        p=probs(w)
        loss=-np.log(p[ref,state]).sum()+.5*np.sum(w[2:]*w[2:])
        p[ref,state]-=1
        grad=(X.T@p[:,1:]).reshape(-1)
        grad[2:]+=w[2:]
        return loss,grad
    b,loss,detail=fmin_l_bfgs_b(objective,np.zeros(2*X.shape[1]),
                  factr=1e-12/np.finfo(float).eps,pgtol=1e-7,maxiter=1000)
    assert detail['warnflag']==0 and math.isfinite(loss)
    return probs(b),int(detail['nit'])
def support(design,cols):
    ps=[]; ratios=[];class_rows=[];iterations=[]
    for j in cols:
        y=design['y'][:,j]
        mat,n=fit(design['X'],y)
        iterations.append(n)
        for state in [1,2]:
            members=np.flatnonzero(y==state)
            ps.append(mat[:,state])
            class_rows.append(members)
            ratios.append([p/(len(members)/len(y)) for p in mat[:,state]])
    q=[min(person)for person in zip(*ratios)]
    stats={}
    for t in [.05,.10,.20]:
        weights=[[1.0/pr[i]for i in ix if q[i]>=t]for pr,ix in zip(ps,class_rows)]
        n=sum(int(v>=t)for v in q)
        stats[t]=dict(n=n,excluded=len(q)-n,counts=list(map(len,weights)),
            ess=[float(math.fsum(w)**2/math.fsum(v*v for v in w))for w in weights],
            max_share=[float(max(w)/math.fsum(w))for w in weights])
    return dict(p=np.column_stack(ps),low=np.array(q),iterations=iterations,stats=stats)
