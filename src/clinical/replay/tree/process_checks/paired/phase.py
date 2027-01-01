"""Vary only the phase of the 6-hour bin grid; retain partial first/last bins."""
from phen import *
from collections import Counter
import summarize as summ
def run():
    db=connect()
    q=db.execute
    root=P.as_posix()
    q(f"""create temp table r as select pid,epoch(ct-t0)::bigint t,max(x::decimal(24,9)) v
         from read_parquet('{root}/outputs_sql.parquet') join read_csv_auto('{root}/cohort_sql.csv') using(s)
         where x is not null and k in (227510,227511) group by pid,ct,t0""")
    q("""create temp table j as with blocks as
      (select pid,b,(t+21600-3600*b)//21600 bin_id,sum(v) val from r cross join range(6) h(b) group by pid,b,bin_id)
      select pid,b,max(val)>500 as hit from blocks group by pid,b""")
    ids={x['s']:(int(x['pid']),dtm(x['t0'])) for x in csvrows('cohort_py')}
    source=defaultdict(dict)
    for x in csvrows('outputs_py'):
        if x['x'] and x['k'] in ('227510','227511'):
            pid,t0=ids[x['s']];t=diff(x['ct'],t0)
            source[pid][t]=max(source[pid].get(t,0),Dec(x['x']))
    a={i:set() for i in range(6)}
    for pid,v in source.items():
        for k in a:
            sums=defaultdict(Dec)
            for t,x in v.items():sums[(t-k*3600)//21600]+=x
            if max(sums.values())>500:a[k].add(pid)
    b=defaultdict(set)
    for p,k in q('select pid,b from j where hit').fetchall():b[k].add(p)
    assert a==b
    r=[]
    for k in a:
        e=[len(a[k]),len(a[k]&a[0]),len(a[k]-a[0]),len(a[0]-a[k])]
        m=q(f"""select countif(v.hit),countif(v.hit and t.hit),countif(v.hit and not t.hit),countif(t.hit and not v.hit)
                 from j v join j t using(pid) where t.b=0 and v.b={k}""").fetchone()
        assert list(m)==e
        r.append(dict(shift_hours=k,n=e[0],both=e[1],joiners=e[2],leavers=e[3]))
    summ.dump('phase',r)
    times=Counter(pid for mask in a.values() for pid in mask)
    h=Counter(times.values())
    hist=dict(q('select n,count(*) from (select pid,countif(hit) n from j group by pid) where n>0 group by n').fetchall())
    assert dict(h)==hist
    u=set(times)
    w={int(x['pid']) for x in csvrows('phen_py') if x['peakrol'] and Dec(x['peakrol'])>500}
    assert u<=w
    d=q(f"""select countif(p.peakrol>500 and a.n is null) from read_csv_auto('{root}/phen_sql.csv') p
      left join (select pid,countif(hit) n from j group by pid having countif(hit)>0) a using(pid)""").fetchone()[0]
    assert d==len(w-u)
    z=[dict(bins=k,n=h[k] if k else d) for k in range(7)]
    summ.dump('phase_hist',z);print(r,z)
if __name__=='__main__':check();run()
