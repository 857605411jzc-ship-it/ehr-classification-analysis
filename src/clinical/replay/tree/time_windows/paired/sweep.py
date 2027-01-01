"""Post-hoc robustness. Integrate each person's switch over all phase offsets, to the recorded second."""
from core import *
from decimal import Decimal as Dec
from collections import Counter,defaultdict
from datetime import datetime
import statistics
def run():
    check();db=start();q=db.execute;root=P.as_posix()
    q(f"""create temp table r as select s,date_diff('second',t0,ct) t,max(x::varchar::decimal(26,14)) vol from
      read_parquet('{root}/outputs_sql.parquet') join read_csv_auto('{root}/cohort_sql.csv') using(s)
      where k in (227510,227511) and x is not null group by all""")
    starts={x['s']:datetime.fromisoformat(x['t0']) for x in cols(P/'cohort_py.csv')}
    src=defaultdict(dict)
    for x in cols(P/'outputs_py.csv'):
        if x['k'] in ('227510','227511') and x['x']:
            a=datetime.fromisoformat(x['ct']);assert not a.microsecond
            t=int((a-starts[x['s']]).total_seconds())
            b=src[int(x['s'])];b[t]=max(b.get(t,0),Dec(x['x']))
    agg=[];trace=[]
    for label,L,th in [('six',21600,500),('day',86400,300)]:
        q(f"""create or replace temp table hits as
          with a as (select distinct s,(t+1)%{L} off1 from r union select s,0 from r),
          f as (select s,off1,lead(off1,1,{L})over(partition by s order by off1) off2 from a),
          b as (select s,off1,off2,(t+{L}-off1)//{L} k,sum(vol) amt from f join r using(s) group by all)
          select s,off1,off2 from b group by all having max(amt)>{th}""")
        sql={s:int(x) for s,x in q("select s,sum(off2-off1) from hits group by s").fetchall()}
        active=[0]*(L+1);out={};single=set()
        for s,vals in src.items():
            a=sorted(vals.items());spans=[]
            if max(vals.values())>th:
                spans=[(0,L)];single.add(s)
            else:
                for i,(t2,v) in enumerate(a):
                    total=v
                    for j in range(i-1,-1,-1):
                        t1,b=a[j]
                        if t2-t1>=L:break
                        total+=b
                        if total>th:
                            lo=(t2+1)%L;hi=t1%L+1
                            if hi>lo:spans.append((lo,hi))
                            else:spans.extend([(0,hi),(lo,L)])
                            break
            total=end=0
            for v,w in sorted(spans):
                k=max(end,v)
                if k<w:active[k]+=1;active[w]-=1;total+=w-k
                end=max(w,end)
            if total:out[s]=total
        assert sql==out
        sol=q(f"""with dl as (select off1 k,1 j from hits union all select off2 k,-1 j from hits),
              z as (select k,sum(j) c from dl group by k)
              select i,sum(coalesce(c,0))over(order by i) from range({L}) b(i) left join z on k=i order by i""").fetchall()
        freq=[];n=0
        for i,x in sol:
            n+=active[i];assert n==x;freq.append(n)
        q(f"""create or replace temp table hits2 as select s,sum(off2-off1) n from hits group by s""")
        stats=[len(single),len(out),sum(x==L for x in out.values()),sum(0<x<L for x in out.values()),sum(x<=3600 for x in out.values()),statistics.median([x for x in out.values() if x<L])]
        res=q(f"""select (select count(distinct s) from r where vol>{th}),count(*),countif(n={L}),countif(n<{L}),countif(n<=3600),median(n)filter(where n<{L}) from hits2""").fetchone()
        assert list(res)==stats
        agg.append(dict(label=label,seconds=L,min_n=min(freq),max_n=max(freq),**dict(zip('single any always vary le1h vary_med_seconds'.split(),stats))))
        for i in range(0,L,3600):trace.append(dict(label=label,hour=i//3600,n=freq[i]))
    save('sweep',agg);save('hourly_offsets',trace);print('All phases matched',agg)
if __name__=='__main__':run()
