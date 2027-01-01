from spec import *
from labels import people,dt,R,D
from records import rawpy
from collections import namedtuple

def sql():
    db=load_db(True)
    q=db.execute
    q("""create temp table rd as select pid,t,max(1+(x>200)::int)filter(where ir) r,
          max(1+(x>200)::int)filter(where idr) d from oe where (ir or idr) and x is not null group by pid,t""")
    q("""create temp table gg as select * from gi where st in ('F','D','K','X')""")
    q("""create temp table hit as select a.pid,a.t,r,d,g.t gt,st,k,g.w wt,
         (g.t>=a.t-43200 and g.w>=g.t and g.w<a.t-3600) eligible
         from rd a left join gg g on a.pid=g.pid and g.t>=a.t-86400 and g.t<a.t""")
    q("""create temp table summary as with z as (
        select *,max(gt)filter(where eligible)over(partition by pid,t) lt,
           max(gt)filter(where wt>=gt and wt<t-3600)over(partition by pid,t) lt24
        from hit)
        select pid,t,r,d,lt,
          countif(eligible and gt=lt and st='F')>0 fed,countif(eligible and gt=lt and st='D')>0 dr,
          countif(eligible and gt=lt and st='K')>0 cl,count(distinct k)filter(where eligible and gt=lt) slots,
          countif(gt>=t-21600 and st='D')>0 raw6,
          countif(gt>=t-21600 and gt<t-3600 and gt<=wt and wt<t and st='D')>0 any6,
          countif(gt>=t-43200 and gt<t-3600 and gt<=wt and wt<t and st='D')>0 any12,
          countif(eligible and st='D')>0 a_strict,lt24,countif(lt24=gt and wt>=gt and wt<t-3600 and st='D')>0 d24,
          coalesce(countif(eligible and st='F')>0 and countif(eligible and st<>'F')=0,false) pure,
          coalesce(countif(eligible and st='F')>0 and countif(eligible and st not in ('F','K'))=0,false) relaxed
        from z group by pid,t,r,d,lt,lt24""")
    q("""create temp table axis as select pid,h from c cross join (values(24),(72))b(h)""")
    sqlout(q,'context',CONTEXT,"""with a as (select pid,h,t,lt,coalesce(fed,false) f,coalesce(dr,false) d,
        coalesce(cl,false) k,coalesce(slots,0) ns,coalesce(raw6,false) z1,coalesce(any6,false) z2,
        coalesce(any12,false) z3,coalesce(a_strict,false) z4,lt24,coalesce(d24,false) z5
        from axis x left join summary g using(pid) where t<h*3600 and (g.r=2 or g.d=2)
        qualify row_number()over(partition by pid,h order by t)=1)
        select pid,h,t,lt,coalesce(f::int,0),coalesce(d::int,0),coalesce(k::int,0),coalesce((f and d)::int,0),
         coalesce(ns,0),(lt is not null)::int,coalesce(z1::int,0),coalesce(z2::int,0),coalesce(z3::int,0),
         coalesce(z4::int,0),lt24,coalesce(z5::int,0)
        from axis left join a using(pid,h) order by pid,h""")
    q("""create temp table assess as with occ as (select pid,min(t) st from gg where st='D' group by pid)
        select pid,h,t,r,d,pure,relaxed,st,max(t)over(partition by pid,h) mt
        from axis join summary using(pid) left join occ using(pid) where t<h*3600""")
    sqlout(q,'pure',PURE,"""with a as (select pid,h,count(*) n,
        countif(pure and (st is null or st>=mt)) eligible,
        (bool_and(pure) and (st is null or st>=mt)) every_good,
        (st is null or st>=mt) clean,
        (bool_or(pure) and (st is null or st>mt)) tie_pass,
        (bool_or(relaxed) and (st is null or st>=mt)) allow_clamp,
        max(r)filter(where pure and (st is null or st>=mt)) r,
        max(d)filter(where pure and (st is null or st>=mt)) d
        from assess group by pid,h,st,mt),
        b as (select * from assess where pure and (st is null or st>=mt)),
        paired as (select pid,h,x.r pr,y.d pd,abs(x.t-y.t) delta from b x join b y using(pid,h)
           where x.r is not null and y.d is not null qualify row_number()over(partition by pid,h order by
            abs(x.t-y.t),greatest(x.t,y.t),x.t)=1)
        select pid,h,coalesce(n,0),coalesce(eligible,0),coalesce(every_good::int,0),coalesce(clean::int,0),
        coalesce(tie_pass::int,0),coalesce(allow_clamp::int,0),coalesce(r,0),coalesce(d,0),
        coalesce(pr,0),coalesce(pd,0),delta
        from axis left join a using(pid,h) left join paired using(pid,h) order by pid,h""")

Status=namedtuple('Status','t w k st')
def readstatus(patients):
    gi=defaultdict(list)
    with (TMP/'charts_py.csv').open() as f:
        rows=csv.reader(f);next(rows)
        for s,t,w,k,x in rows:
            t0=patients[int(s)][4]
            gi[int(s)].append(Status(int((dt(t)-t0).total_seconds()),int((dt(w)-t0).total_seconds()) if w else None,int(k),x))
    return gi
def py():
    pts={p[1]:p for p in people()}
    data=rawpy(pts); gi=readstatus(pts)
    ctx=[]; pur=[]
    for s,(pid,*_) in pts.items():
        states=[a for a in gi[s] if a.st in ('F','D','K','X')]
        first_d=min((a.t for a in states if a.st=='D'),default=10**9)
        obs=defaultdict(lambda:[0,0])
        for t,_,k,x in data[s]:
            if x is None or k not in R|D:continue
            i=int(k in D);obs[t][i]=max(obs[t][i],1+int(x>200))
        def prior(t,cap):
            return [z for z in states if t-cap*H<=z.t and z.w is not None and z.t<=z.w<t-H]
        feed={t:{x.st for x in prior(t,12)} for t in obs}
        for h in (24,72):
            ts=sorted(t for t in obs if t<h*H)
            T=next((t for t in ts if max(obs[t])==2),None)
            if T is None:ctx.append([pid,h,None,None,0,0,0,0,0,0,0,0,0,0,None,0])
            else:
                elig=prior(T,12)
                recent=max((z.t for z in elig),default=None)
                newest=[z for z in elig if z.t==recent]
                seen={z.st for z in newest}
                drain=[z for z in states if z.st=='D']
                x1=any(T-6*H<=z.t<T for z in drain)
                x2,x3=(any(T-cap*H<=z.t<T-H and z.w is not None and z.t<=z.w<T for z in drain) for cap in (6,12))
                older=prior(T,24)
                r24=max((z.t for z in older),default=None)
                ctx.append([pid,h,T,recent,int('F'in seen),int('D'in seen),int('K'in seen),int({'F','D'}<=seen),
                         len({z.k for z in newest}),int(bool(elig)),int(x1),int(x2),int(x3),int('D'in feed[T]),r24,
                         int(any(z.t==r24 and z.st=='D' for z in older))])
            clean=bool(ts) and first_d>=ts[-1]
            ok=[t for t in ts if clean and feed[t]=={'F'}]
            allow=clean and any('F'in feed[t] and feed[t]<={'F','K'} for t in ts)
            r=[t for t in ok if obs[t][0]];d=[t for t in ok if obs[t][1]]
            pair=min(((abs(a-b),max(a,b),a,b)for a in r for b in d),default=None)
            pur.append([pid,h,len(ts),len(ok),int(clean and len(ts)==len(ok)),int(clean),
                       int(bool(ok) and first_d>ts[-1]),int(allow),max((obs[t][0] for t in ok),default=0),
                       max((obs[t][1] for t in ok),default=0),obs[pair[2]][0] if pair else 0,
                       obs[pair[3]][1] if pair else 0,pair[0] if pair else None])
    out('context_py',CONTEXT,ctx)
    out('pure_py',PURE,pur)
if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
