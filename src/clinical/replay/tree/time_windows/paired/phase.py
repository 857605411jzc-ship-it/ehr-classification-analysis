"""Two independent clocks applied to identical, prespecified 72-hour data."""
from core import *
from collections import defaultdict,Counter
from datetime import datetime
from itertools import combinations
from decimal import Decimal as Dec
def run():
    check();db=start();q=db.execute
    root=P.as_posix()
    q(f"""create temp table r as
     select s,ct,ti,t0,max(x::varchar::decimal(26,14)) vol
       from read_parquet('{root}/outputs_sql.parquet') join read_csv_auto('{root}/cohort_sql.csv') using(s)
       where k in (227510,227511) and x is not null group by all""")
    q("""create temp table g as
     with six as (select s,b rid,(date_diff('second',t0,ct)+21600-3600*b)//21600 bucket,sum(vol) v
       from r cross join range(6) phase(b) group by all),
     days as (select s,b rid,case b when 6 then date_diff('second',t0,ct)//86400
         when 7 then date_diff('second',ti,ct)//86400 else date_diff('day',t0,ct) end bucket,sum(vol) v
       from r cross join range(6,9) dayz(b) group by all),
     roll as (select s,9 as rid,0 as bucket,sum(vol)over(partition by s order by ct range between interval '21599 seconds' preceding and current row) v from r)
     select s,rid,max(v) mx from (from six union all from days union all from roll) group by all""")
    sql={(s,b):v for s,b,v in q('select * from g').fetchall()}
    dt=datetime.fromisoformat
    T={int(z['s']):(dt(z['ti']),dt(z['t0'])) for z in cols(P/'cohort_py.csv')}
    src=defaultdict(dict)
    for x in cols(P/'outputs_py.csv'):
        if x['k'] in ['227510','227511'] and x['x']:
            s=int(x['s']);t=dt(x['ct']);assert not t.microsecond
            src[s][t]=max(Dec(x['x']),src[s].get(t,0))
    py={}
    for s,seq in src.items():
        ti,t0=T[s];r=sorted(seq.items())
        a=[defaultdict(Dec) for _ in range(9)]
        best=0
        for t,v in r:
            for i in range(6):
                a[i][int(((t-t0).total_seconds()/3600-i)//6)]+=v
            a[6][(t-t0).days]+=v;a[7][(t-ti).days]+=v;a[8][t.date()]+=v
            best=max(best,sum(y for t2,y in r if 0<=(t-t2).total_seconds()<21600))
        py[s,9]=best
        for i in range(9):py[s,i]=max(a[i].values())
    assert py==sql
    assert set(T)=={s for s, in q(f"select s from read_csv_auto('{root}/cohort_sql.csv')").fetchall()}
    sets=[{s for (s,v),m in py.items() if v==k and m>(300 if k in (6,7,8) else 500)} for k in range(10)]
    q("""create temp table hit as select s,rid from g where mx>if(rid in (6,7,8),300,500)""")
    assert all({s for s, in q(f'select s from hit where rid={k}').fetchall()}==a for k,a in enumerate(sets))
    name=['H'+str(i) for i in range(6)]+['D_EN','D_ICU','D_midnight','rolling']
    save('phase_totals',[dict(rule=name[k],n=len(x),den=len(T),pct=100*len(x)/len(T),sha=hashlib.sha256(str(sorted(x)).encode()).hexdigest()) for k,x in enumerate(sets)])
    pairs=[];hists=[];patterns=[];unions=[]
    for key,ix in [('H',range(6)),('D',range(6,9))]:
        for i,j in combinations(ix,2):
            a,b=sets[i],sets[j];v=[len(a&b),len(a-b),len(b-a),len(a|b),len(a^b)]
            cnt=q(f"""select countif(a and b),countif(a and not b),countif(b and not a),count(*),countif(a!=b) from
               (select s,bool_or(rid={i}) a,bool_or(rid={j}) b from hit where rid in ({i},{j}) group by s)""").fetchone()
            assert list(cnt)==v
            pairs.append(dict(a=name[i],b=name[j],both=v[0],out=v[1],entered=v[2],union=v[3],changed=v[4],net=len(b)-len(a),pct_discord=100*v[4]/v[3]))
        pat=Counter(sum(2**j for j,k in enumerate(ix) if s in sets[k]) for s in T)
        z=q(f"""select coalesce(b,0),count(*) from read_csv_auto('{root}/cohort_sql.csv') left join
             (select s,sum(1::bigint << (rid-{ix.start})) b from hit where rid between {ix.start} and {ix.stop-1} group by s) using(s) group by 1""").fetchall()
        assert dict(z)==dict(pat)
        for mask,n in sorted(pat.items()):
            patterns.append(dict(family=key,bits_in_order='m'+format(mask,'0'+str(len(ix))+'b')[::-1],n=n))
        for j in range(len(ix)+1):
            hists.append(dict(family=key,hits=j,n=sum(v for k,v in pat.items() if k.bit_count()==j)))
        u=set.union(*(sets[i] for i in ix));a=set.intersection(*(sets[i] for i in ix))
        if key=='H':assert u<=sets[9]
        unions.append(dict(family=key,ever=len(u),always=len(a),variable=len(u-a),never=len(T)-len(u),vary_pct=100*len(u-a)/len(u),rolling_only=len(sets[9]-u) if key=='H' else ''))
    assert [len(s) for s in sets[:2]]==[352,354] and len(sets[6])==1482
    save('phase_pairs',pairs);save('phase_summary',unions);save('phase_hist',hists);save('phase_patterns',patterns)
    print('Phase complete. Maxima, sets, pairwise changes and masks matched.',len(py))
if __name__=='__main__':run()
