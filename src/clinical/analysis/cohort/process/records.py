from spec import *
from labels import people,dt,R,D,C
from decimal import Decimal

def sql():
    db=load_db()
    q=db.execute
    q("""create temp table obs as select pid,t,w,k,x,ir,idr,ic,
          case when x>200 then 2 else 1 end lev from oe where x is not null and (ic or ir)""")
    sqlout(q,'states',WINDOWS,"""with a as (select * from (values(24),(72))span(h) cross join (values(0),(1),(2))rules(m)),
    z as (select c.pid,h,m,
        coalesce(max(lev)filter(where ir),0) r,coalesce(max(lev)filter(where idr),0) d,
        coalesce(max(lev)filter(where ic),0) cc,
        count(distinct t)filter(where ir) nr,count(distinct t)filter(where idr) nd,count(distinct t)filter(where ic) nc,
        min(t)filter(where ir and x>200) fr,min(t)filter(where idr and x>200) fd,min(t)filter(where ic and x>200) fc,
        coalesce(max(lev)filter(where ic and k<>226571),0) cn,
        coalesce(max((k=226571 and x>0)::int),0) em,coalesce(max((k=226571 and x>200)::int),0) eh,
        min(t)filter(where k=226571 and x>0) fe,min(t)filter(where k=226571 and x>200) feh,
        min(t)filter(where k=227510 and x>200) firsta,
        countif(k=227510) ra,countif(k=227511) rb,
        countif(ir and x>250)>0 r250,countif(idr and x>250)>0 d250,
        countif(ir and x>500)>0 r500,countif(idr and x>500)>0 d500,
        countif(idr and x>200 and k<>226630)>0 dd
        from c cross join a left join obs o on c.pid=o.pid and t<h*3600 and (m=0 or w<h*3600)
         and (m<2 or w>=t) group by c.pid,h,m)
    select pid,h,m,r,d,cc,nr,nd,nc,fr,fd,fc,least(fr,fd),coalesce((fr=fd)::int,0),
        cn,em,eh,(cc=2 and cn<>2)::int,((cc=2 or em=1)=(cn=2 or em=1))::int,fe,
        coalesce((feh=fc)::int,0),coalesce((fe=fc)::int,0),firsta,coalesce(ra,0),coalesce(rb,0),coalesce(r250::int,0),coalesce(d250::int,0),
        coalesce(r500::int,0),coalesce(d500::int,0),coalesce(dd::int,0)
    from z order by pid,h,m""")
    sqlout(q,'daily',DAYS,"""with a as (
       select pid,t//86400 j,t,count(*) n,max(x::decimal(24,9))filter(where ir) r,
       sum(x::decimal(24,9))filter(where ir) rawval from oe group by pid,j,t),
       z as (select c.pid,v.j,coalesce(sum(n),0)::bigint n,count(r) m,countif(r>200) nh,sum(r) rs,
       sum(rawval) rawval,first(r order by t)filter(where r is not null) fst,max(r) mx
       from c cross join (values(0),(1),(2))v(j) left join a on c.pid=a.pid and v.j=a.j group by c.pid,v.j)
       select pid,j,n,m,coalesce(nh,0),rs,rawval,fst,(n>0 and m=0)::int,(n=0)::int,
       (rs>200)::int,(rs>300)::int,(rs>=300)::int,(mx>300)::int from z order by pid,j""")

def rawpy(patients):
    output=defaultdict(list)
    with (TMP/'outputs_py.csv').open() as f:
        r=csv.reader(f);next(r)
        for s,ct,wt,k,x in r:
            t0=patients[int(s)][4]
            t=int((dt(ct)-t0).total_seconds());w=int((dt(wt)-t0).total_seconds()) if wt else None
            output[int(s)].append((t,w,int(k),Decimal(x) if x else None))
    return output

def py():
    patients={p[1]:p for p in people()}
    output=rawpy(patients)
    states=[]; daily=[]
    smallest=lambda xs:min(xs,default=None)
    stamp=lambda n:f'{n:.9f}' if n is not None else None
    for s,(pid,*_) in patients.items():
        obs=output[s]
        for j in range(3):
            day=[row for row in obs if row[0]//86400==j]
            vals=[(t,x) for t,w,k,x in day if k in R and x is not None]
            bytime={}
            for t,x in vals:bytime[t]=max(x,bytime.get(t,x))
            rs=sum(bytime.values()) if vals else None
            raw=sum(x for _,x in vals) if vals else None
            fst=bytime[min(bytime)] if vals else None
            daily.append([pid,j,len(day),len(bytime),sum(v>200 for v in bytime.values()),stamp(rs),stamp(raw),stamp(fst),
                        int(bool(day) and not vals),int(not day)]+([int(rs>200),int(rs>300),int(rs>=300),int(max(bytime.values())>300)] if vals else [None]*4))
        valid=[row for row in obs if row[2] in R|C and row[3] is not None]
        for h in (24,72):
            for m in (0,1,2):
                keep=[(t,k,x) for t,w,k,x in valid if t<h*H and (not m or (w is not None and w<h*H and (m==1 or w>=t)))]
                def first(ids,cut):return smallest(t for t,k,x in keep if k in ids and x>cut)
                def lev(ids):return max((1+int(x>200) for t,k,x in keep if k in ids),default=0)
                pools=[R,D,C]
                r,d,c=map(lev,pools)
                ns=[len({t for t,k,x in keep if k in ids}) for ids in pools]
                fr,fd,fc=(first(z,200) for z in pools)
                fh=first(R|D,200)
                fe=first({226571},0);feh=first({226571},200)
                cn=lev(C-{226571})
                e=fe is not None
                flags=[int(first(j,v)is not None) for v in (250,500)for j in (R,D)]
                states.append([pid,h,m,r,d,c,*ns,fr,fd,fc,fh,int(fr is not None and fr==fd),cn,int(e),int(feh is not None),
                 int(c==2 and cn!=2),int((c==2 or e)==(cn==2 or e)),fe,int(fc is not None and fc==feh),int(fc is not None and fc==fe),
                 first({227510},200),sum(k==227510 for _,k,_ in keep),sum(k==227511 for _,k,_ in keep),*flags,int(first(D-{226630},200)is not None)])
    out('states_py',WINDOWS,states)
    out('daily_py',DAYS,daily)

if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
