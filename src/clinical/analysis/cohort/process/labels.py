from enroll import *
R={227510,227511}
D={226573,226575,226576,226630}
C=set(range(226569,226577))|{226630}
FIELDS=HEAD+' eq24 land24 r24 d24 c24 eq72 land72 r72 d72 c72'
dt=datetime.fromisoformat
def people(name='py'):
    with (TMP/f'cohort_{name}.csv').open(newline='') as f:
        for z in list(csv.reader(f))[1:]:
            yield tuple(map(int,z[:3]))+tuple(map(dt,z[3:]))
def sql():
    db=database()
    q=db.execute
    q(f"""create temp table c as select * from read_csv_auto('{(TMP/'cohort_sql.csv').as_posix()}')""")
    path=TMP/'outputs_sql.parquet'
    q(f"""copy (with y as (select stay_id::bigint s,charttime::timestamp ct,storetime::timestamp wt,itemid::integer k,
     case when valueuom='mL' and try_cast(value as double)>=0 then try_cast(value as double) end x from {src('outputevents')})
     select s,ct,wt,k,x from y join c using(s)
     where ct>=t0 and ct<least(horizon,t0+interval 72 hours))
     to '{path.as_posix()}' (format parquet)""")
    q(f"""create temp table z as select * from read_parquet('{path.as_posix()}')""")
    assert q('select count(*) from z where k=227075').fetchone()[0]==0
    terms=[]
    for h in [24,72]:
        lim=f't0+interval {h} hour'
        terms += [f'(horizon={lim})::int',f'(horizon>{lim})::int']
        for ids in [(227510,227511),(226573,226575,226576,226630),(226569,226570,226571,226572,226573,226574,226575,226576,226630)]:
            terms.append(f'coalesce(max(1+(x>200)::int) filter(where ct<{lim} and wt<{lim} and k in {ids}),0)')
    rows=q(f"""select pid,s,hadm,ti,t0,horizon,{','.join(terms)} from c left join z using(s) group by all order by pid""").fetchall()
    out('process_sql',FIELDS,rows)

def py():
    subjects={c[1]:c for c in people()}
    bounds={str(s):(t0,min(stop,t0+timedelta(days=3)),t0+timedelta(days=1),t0+timedelta(days=3))
            for s,(_,_,_,_,t0,stop) in subjects.items()}
    levels=defaultdict(lambda:[0]*6)
    import math
    with gzip.open(ROOT/'icu/outputevents.csv.gz','rt',newline='',encoding='utf8') as stream,(TMP/'outputs_py.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['s','ct','wt','k','x'])
        r=csv.reader(stream);idx=next(r).index
        i,t,l,k,v,u=map(idx,'stay_id charttime storetime itemid value valueuom'.split())
        for z in r:
            if z[i] not in bounds:continue
            t0,end,L1,L3=bounds[z[i]]
            ct=dt(z[t])
            if not t0<=ct<end:continue
            item=int(z[k])
            assert item!=227075
            try:x=float(z[v])
            except ValueError:x=-1
            ok=math.isfinite(x) and x>=0 and z[u]=='mL'
            w.writerow([z[i],z[t],z[l],item,z[v] if ok else ''])
            if not ok or not z[l] or (item not in R and item not in C):continue
            ix=levels[int(z[i])]
            b=dt(z[l])
            for offset,L in [(0,L1),(3,L3)]:
                if max(b,ct)>=L:continue
                for j,ids in enumerate([R,D,C]):
                    if item in ids:ix[offset+j]=max(ix[offset+j],1+int(x>200))
    result=[]
    for s,row in subjects.items():
        _,_,_,_,t0,H=row
        x=list(row)
        for i in range(2):
            L=t0+timedelta(days=1+2*i)
            x+=[int(H==L),int(H>L)]+levels[s][3*i:3*i+3]
        result.append(x)
    out('process_py',FIELDS,result)
if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
