"""Primary arm. DuckDB joins + support design projected from SQL, NumPy/SciPy optimizer."""
from sql_baseline import q,source,P
import numpy as np
from scipy.optimize import minimize
from scipy.special import softmax
def prepare_data(ward='u5'):
    assert ward in ('u5','pre_u5')
    for f in ('profile','chart','labs','therapy','process'):
        q(f"create or replace temp table base_{f} as select * from {source(P/(f+'_sql.csv'))}")
    t=','.join(f"{k}::double {k}" for k in ('age','icu_hours','mb','hr','cr','plt'))
    groups=','.join(f"{k}::int {k}" for k in ('land24','land72','r24','d24','r72','d72','pressor','sedative','opioid','med_src','histcat'))+f',{ward}::int u5'
    q(f"""create or replace temp table full_source as select pid::bigint pid,{t},sex,era,{groups},
           greatest(pacu::int,operated::int,received::int) postop,
           greatest(invasive::int,device::int) vent,
           greatest(device_obs::int,vent_src::int) vent_obs
           from base_profile join base_chart using(pid) join base_labs using(pid)
                        join base_therapy using(pid) join base_process using(pid)""")
    assert q('select count(*)=count(distinct pid) and count(*)=10762 from full_source').fetchone()[0]
def design(h):
    q(f"""create or replace temp table sub as select *,ln(1+icu_hours) logh,ln(cr) lcr,ln(plt) lplt
        from full_source where land{h}=1""")
    def agg(expr):return q("select "+expr+" from sub").fetchone()
    raw=['mb','hr','cr','plt']
    src=['age','logh','mb','hr','lcr','lplt']
    bounds=[agg(f"quantile_cont({k},0.01), quantile_cont({k},0.99)") for k in raw]
    limit=[f"case when {k} is not null then least({b},greatest({a},{k})) end" for k,(a,b) in zip(raw,bounds)]
    med=agg(','.join('median('+a+')' for a in src))
    keys=[f'coalesce({a},{x:.17e})' for a,x in zip(src,med)]
    knots=[]
    terms=[]
    for col in keys:
        a,b,c=agg(f"quantile_cont({col},[.1,.5,.9])")[0]
        knots.append([a,b,c])
        assert a<b<c
        terms.extend([col,f"""(power(greatest({col}-{a:.17e},0),3) - {(c-a)/(c-b):.17e}*power(greatest({col}-{b:.17e},0),3)
                 + {(b-a)/(c-b):.17e}*power(greatest({col}-{c:.17e},0),3))/{(c-a)**2:.17e}""".replace('--','- -')])
    cats=["(sex='M')::int"]+[f'(u5={k})::int' for k in range(2,6)]
    cats+=["(era='"+str(k)+" - "+str(k+2)+"')::int" for k in range(2011,2021,3)]
    cats+=[f'(histcat={k})::int' for k in (1,2,3)]
    cats+=['postop','vent','pressor','sedative','opioid','vent_obs','med_src']
    extras=['('+k+' is null)::int' for k in raw]
    labels=['r24','d24','r72','d72']
    ar=np.asarray(q("select "+','.join(['pid']+terms+cats+extras+limit+labels)+" from sub order by pid").fetchall(),dtype=float)
    assert ar.shape[1]==44
    unscaled=ar[:,1:36].copy()
    X=(unscaled-unscaled.mean(axis=0))/unscaled.std(axis=0)
    cuts=ar[:,36:40]
    vals=np.column_stack((cuts[:,:2]/10,np.log(cuts[:,2:])))
    base=np.column_stack((unscaled[:,:4],vals,unscaled[:,12:31]))
    y=ar[:,40:44].astype(int)
    return dict(pid=ar[:,0].astype('int64'),cuts=cuts,bounds=np.asarray(bounds),knots=np.asarray(knots),
                med=np.asarray(med),Z=unscaled,X=np.column_stack((np.ones(len(X)),X)),y=y,base=base)
def fit(X,y):
    expected=np.eye(3)[y]
    def obj(v):
        b=v.reshape((-1,2))
        prob=softmax(np.column_stack((np.zeros(len(y)),X@b)),axis=1)
        nll=-np.log(prob[np.arange(len(y)),y]).sum()+.5*np.sum(b[1:]**2)
        g=X.T@(prob-expected)[:,1:]
        g[1:]+=b[1:]
        return nll,g.ravel()
    opt=minimize(obj,np.zeros(X.shape[1]*2),method='L-BFGS-B',jac=True,
            options={'maxiter':1000,'gtol':1e-7,'ftol':1e-12})
    assert opt.success and np.isfinite(opt.fun)
    return softmax(np.column_stack((np.zeros(len(y)),X@opt.x.reshape((-1,2)))),axis=1),int(opt.nit)
def support(design,cols):
    X,y=design['X'],design['y']
    prob=[]; flag=[];its=[]
    for j in cols:
        p,i=fit(X,y[:,j])
        its.append(i)
        for k in (1,2):
            prob.append(p[:,k]);flag.append(y[:,j]==k)
    p=np.array(prob).T
    f=np.array(flag).T
    low=np.min(p/f.mean(axis=0),axis=1)
    stats={}
    for cut in (.05,.10,.20):
        ok=low>=cut
        counts=[];ess=[];share=[]
        for hit,b in zip(flag,prob):
            w=1/b[hit&ok]
            counts.append(int(len(w)))
            ess.append(float(w.sum()**2/(w@w)))
            share.append(float(w.max()/w.sum()))
        stats[cut]=dict(n=int(ok.sum()),excluded=int((~ok).sum()),counts=counts,ess=ess,max_share=share)
    return dict(p=p,low=low,iterations=its,stats=stats)
