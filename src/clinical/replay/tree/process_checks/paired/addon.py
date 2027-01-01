"""A one-field ablation of a public dictionary. No downstream diagnosis, rate or model."""
from phen import *
def run():
    db=connect()
    sql=db.execute(f"""with eligible as
      (select s,k,x::varchar::decimal(32,16) v from read_parquet('{(P/'outputs_sql.parquet').as_posix()}')
       where k in (226557,226558,226559,226560,226561,226563,226564,226565,226566,226567,226584,227510)
       and x between 0 and 2000), sums as (
       select s,count(*) filter(where k=227510) n,countif(k=227510 and v>0) p,coalesce(sum(v)filter(where k=227510),0) incr,
        coalesce(sum(v)filter(where k!=227510),0) refvol,countif(k!=227510) refn,coalesce(max(v)filter(where k=227510),0) mx
        from eligible group by s)
        select pid,coalesce(n,0),coalesce(p,0),coalesce(incr,0),coalesce(refvol,0),coalesce(refn,0),coalesce(mx,0)
        from read_csv_auto('{(P/'cohort_sql.csv').as_posix()}') left join sums using(s) order by pid""").fetchall()
    d={a['s']:[int(a['pid']),0,0,Dec(0),Dec(0),0,Dec(0)] for a in csvrows('cohort_py')}
    other=set('226557 226558 226559 226560 226561 226563 226564 226565 226566 226567 226584'.split())
    for x in csvrows('outputs_py'):
        if not x['x']:continue
        v=Dec(x['x']);t=d[x['s']]
        if not 0<=v<=2000:continue
        if x['k']=='227510':
            t[1]+=1;t[2]+=int(v>0);t[3]+=v;t[6]=max(t[6],v)
        if x['k'] in other:t[4]+=v;t[5]+=1
    py=sorted(map(tuple,d.values()))
    assert py==sql and len(sql)==10762
    db.execute('create temp table data(pid bigint,n1 int,p int,inc decimal(32,16),refvol decimal(32,16),refn int,mx decimal(32,16))')
    db.executemany('insert into data values(?,?,?,?,?,?,?)',sql)
    q=db.execute("""select sum(n1),sum(p),countif(n1>0),countif(p>0),countif(inc>0 and refvol>0),
        countif(inc>0 and refvol>0 and 10*inc>=refvol),countif(inc>=500),countif(mx>200),median(nullif(inc,0)::double),
        countif(refvol>0),countif(inc>0 and refn=0) from data""").fetchone()
    b=list(zip(*py))
    pos=[t for t in py if t[3]>0]
    refpos=[t for t in pos if t[4]>0]
    u=[sum(b[1]),sum(b[2]),sum(t>0 for t in b[1]),len(pos),len(refpos),sum(t[3]*10>=t[4] for t in refpos),sum(t[3]>=500 for t in pos),
       sum(t>200 for t in b[6]),float(stat.median(t[3] for t in pos)),sum(t>0 for t in b[4]),sum(t[5]==0 for t in pos)]
    assert all(x==y for x,y in zip(q,u))
    r=dict(zip('rows positive_rows any positive both increase10pct inc500 max200 median_added any_ref_positive no_ref_rows'.split(),u))
    r['sha256']=hashlib.sha256((''.join(','.join(map(str,[int(z) if int(z)==z else z.normalize() for z in row]))+'\n' for row in py)).encode()).hexdigest()
    (D/'checks'/'source_test.json').write_text(json.dumps(r,indent=1));print(r)
if __name__=='__main__':check();run()
