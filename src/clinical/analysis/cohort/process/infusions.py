from spec import *
from labels import people,dt,R,D
from records import rawpy
from context import readstatus
from collections import namedtuple,Counter
Seg=namedtuple('Seg','b e oid lk paused core good')

def sql():
    db=load_db(True)
    q=db.execute
    q('create temp table z as select * from seg')
    q("""create temp table anchors as with a as (
       select o.pid,m,case when m<2 then t else greatest(t,w) end a_t,w,k
       from oe o join c using(pid) cross join range(4) r(m)
       where x is not null and (ir or idr) and (m%2=0 or x>200)
       and (m<2 or (w is not null and w<259200 and wt<horizon)))
       select pid,m,a_t t,w from a qualify row_number()over(partition by pid,m order by a_t,w nulls last,k)=1""")
    q("""create temp table chain as with a as (
       select pid,m,t,w,stop_s,countif(good and b<=t and e>t) n,
       max(lk)filter(where good and b<=t and e>t) active_link,
       countif(b=t or e=t or (b<=t and t<e and not good)) noisy
       from anchors join z using(pid) where core group by pid,m,t,w,stop_s)
       select *,n=1 sole,n=1 and noisy=0 stricter from a""")
    q("""create temp table pauses as with a as (
       select a.pid,m,j, e p,z.lk,z.lk=a.active_link same_link from chain a join z using(pid)
       cross join (values (0),(1),(2))r(j)
       where sole and core and good and st='Paused' and e<z.stop_s and
        ((j=0 and t<e and e<=t+21600) or (j=1 and greatest(t-21600,0)<=e and e<t) or
         (j=2 and t<e and e<=t+43200))
       qualify row_number()over(partition by a.pid,m,j order by e,b,oid)=1)
       select * from a""")
    q("""create temp table dispositions as
       select pid,m,j,p,same_link,z.stop_s,
        countif(b<=p+3600 and e>p and b<z.stop_s) n1,
        countif(b<=p+7200 and e>p and b<z.stop_s) n2,
        countif(b<=p+14400 and e>p and b<z.stop_s) n4,
        countif(b<=p+7200 and e>p and b<z.stop_s and core and good) g
       from pauses a join z using(pid) group by pid,m,j,p,same_link,z.stop_s""")
    sqlout(q,'anchors',ANCHORS,"""with a as (select * from dispositions where j=0),
       b as (select * from dispositions where j=1),d as (select * from dispositions where j=2)
       select pid,m,t,w,sole::int,stricter::int,(t>=21600 and c.stop_s>=t+28800)::int,
       a.p,coalesce(a.same_link::int,0),coalesce((a.g>0)::int,0),coalesce((a.g=0 and a.n2>0)::int,0),
       coalesce((a.n2=0 and c.stop_s<=a.p+7200)::int,0),
       coalesce((a.same_link and a.n2=0 and c.stop_s>a.p+7200)::int,0),
       b.p,coalesce((b.same_link and b.n2=0 and c.stop_s>b.p+7200)::int,0),
       sign(w-a.p),coalesce((w+3600<a.p)::int,0),coalesce((w>t)::int,0),
       coalesce((a.same_link and a.n1=0 and c.stop_s>a.p+3600)::int,0),
       coalesce((a.same_link and a.n4=0 and c.stop_s>a.p+14400)::int,0),
       coalesce((d.same_link and d.n2=0 and c.stop_s>d.p+7200)::int,0)
       from chain c left join a using(pid,m) left join b using(pid,m) left join d using(pid,m)
       order by pid,m""")
    sqlout(q,'coverage',COVER,f"""with f as (
       select distinct pid,j,greatest(0,b) u,least(259200,e) v from z cross join (values(0),(1)) l(j)
       where core and (good or j=1) and stop_s>259200 and e>b and b<259200 and e>0),
       a as (select *,max(v)over(partition by pid,j order by u,v rows between unbounded preceding and 1 preceding) prev from f),
       dur as (select pid,j,sum(greatest(0,v-greatest(u,prev)))::bigint dur from a group by pid,j),
       crossers as (select distinct pid from z join c using(pid) where core and ts<ti and te>ti),
       priors as (select * from read_parquet('{(TMP/'prior_sql.parquet').as_posix()}')),
       dist as (select distinct pid from gi where st='P')
       select c.pid,a.dur,b.dur,(x.pid is not null)::int,(y.pid is not null)::int,(p.pid is not null)::int
       from c left join dur a on c.pid=a.pid and a.j=0 left join dur b on c.pid=b.pid and b.j=1
       left join crossers x on c.pid=x.pid left join priors y on c.pid=y.pid left join dist p on p.pid=c.pid order by c.pid""")

def endpoint(segs,relaxed):
    delta=Counter()
    for a in segs:
        if not a.core or not(a.good or relaxed) or a.e is None:continue
        b=max(0,a.b); e=min(72*H,a.e)
        if b<e:delta[b]+=1;delta[e]-=1
    before=active=total=0
    for point in sorted(delta):
        if active:total+=point-before
        before=point
        active+=delta[point]
        assert active>=0
    assert active==0 and 0<=total<=72*H
    return total or None

def check_anchor(vals,segs,stop,tag):
    moving=tag>=2
    options=[]
    for t,w,k,x in vals:
        if x is None or k not in R|D or (tag%2 and x<=200):continue
        if moving:
            if w is None:continue
            t=max(t,w)
            if t>=min(stop,72*H):continue
        options.append((t,w if w is not None else 10**10,k,w))
    if not options:return
    t,_,_,w=min(options)
    active=[a for a in segs if a.core and a.good and a.b<=t<a.e]
    sole=len(active)==1
    strict=sole and not any(a.core and (a.b==t or a.e==t or (not a.good and a.e is not None and a.b<=t<a.e)) for a in segs)
    pp=[a for a in segs if sole and a.core and a.good and a.paused and a.e<stop]
    def test(duration,gap,before=False):
        candidates=[a for a in pp if (max(t-duration,0)<=a.e<t if before else t<a.e<=t+duration)]
        if not candidates:return None,0,0,0,0,0
        first=min(candidates,key=lambda a:(a.e,a.b,a.oid))
        p=first.e
        link=first.lk is not None and first.lk==active[0].lk
        more=[b for b in segs if b.e is not None and b.e>p and b.b<=p+gap and b.b<stop]
        back=any(b.core and b.good for b in more)
        return p,int(link),int(back),int(bool(more) and not back),int(not more and stop<=p+gap),int(not more and link and stop>p+gap)
    post=test(6*H,2*H)
    pre=test(6*H,2*H,True)
    p=post[0]
    rel=(int(w>p)-int(w<p)) if p is not None and w is not None else None
    return [tag,t,w,int(sole),int(strict),int(t>=6*H and stop>=t+8*H),*post,pre[0],pre[-1],rel,
            int(rel is not None and w+H<p),int(w is not None and w>t),
            test(6*H,H)[-1],test(6*H,4*H)[-1],test(12*H,2*H)[-1]]

def py():
    pts={p[1]:p for p in people()}
    read=rawpy(pts)
    chart=readstatus(pts)
    mapping={};t0s={p[0]:p[4] for p in pts.values()}
    with gzip.open(ROOT/'icu/icustays.csv.gz','rt',newline='') as f:
        for y in csv.DictReader(f):mapping[int(y['stay_id'])]=int(y['subject_id'])
    prior=set(); segs=defaultdict(list)
    with (TMP/'feeds_py.csv').open() as f:
        rows=csv.reader(f);next(rows)
        for s,b,e,o,l,status,core,good in rows:
            s=int(s)
            if s not in pts:
                p=mapping[s]
                if p in t0s and core=='1' and dt(b)<t0s[p]:prior.add(p)
                continue
            t0=pts[s][4]
            off=lambda text:int((dt(text)-t0).total_seconds()) if text else None
            segs[s].append(Seg(off(b),off(e),int(o),int(l) if l else None,status=='Paused',core=='1',good=='1'))
    anchors=[];coverage=[]
    for s,(p,_,_,ti,t0,stop) in pts.items():
        f=segs[s]
        duration=int((stop-t0).total_seconds())
        for tag in range(4):
            row=check_anchor(read[s],f,duration,tag)
            if row:anchors.append([p,*row])
        cross=any(a.core and a.e is not None and a.b<(ti-t0).total_seconds()<a.e for a in f)
        distal=any(v.st=='P' for v in chart[s])
        dur=[endpoint(f,r) if duration>72*H else None for r in (False,True)]
        coverage.append([p,*dur,int(cross),int(p in prior),int(distal)])
    out('anchors_py',ANCHORS,anchors)
    out('coverage_py',COVER,coverage)
if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
