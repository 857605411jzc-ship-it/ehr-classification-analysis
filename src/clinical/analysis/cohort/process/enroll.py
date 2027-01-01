"""Local-only, split cohort construction. All private outputs are transient."""
from pathlib import Path
import csv, json, os, sys, traceback, hashlib
HERE=Path(__file__).resolve().parent
TMP=HERE.parent/'private'
TMP.mkdir(exist_ok=True)
PREV=HERE.parents[1]/'sources'
sys.path[:0]=[str(PREV/'check'),str(PREV/'eicu'/'.deps')]
from datetime import datetime, timedelta
from collections import defaultdict
import gzip
ROOT=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'

def guarded(func):
    try:func()
    except BaseException as e:
        print(type(e).__name__,[(Path(x.filename).name,x.lineno) for x in traceback.extract_tb(e.__traceback__)])
        if type(e).__name__ in ['BinderException','ParserException','CatalogException']:
            print(str(e)[:380])
        sys.exit(1)

def src(name,mod='icu'):
    return "read_csv('"+(ROOT/mod/(name+'.csv.gz')).as_posix()+"',header=true,all_varchar=true,sample_size=2048,delim=',',quote='\"',escape='\"')"
def database():
    import duckdb
    db=duckdb.connect(':memory:',config={'threads':2,'memory_limit':'1160MB','max_temp_directory_size':'0B','preserve_insertion_order':False})
    db.execute('set enable_progress_bar=false')
    return db
def out(name,head,rows):
    target=TMP/(name+'.csv')
    temp=target.with_suffix('.partial')
    with temp.open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split() if isinstance(head,str) else head)
        w.writerows(rows)
    temp.replace(target)
    print('Ready',name,flush=True)
HEAD='pid s hadm ti t0 horizon'
def sql():
    q=database().execute
    q(f"""create temp table p as select i.subject_id::bigint pid,i.stay_id::bigint s,
          i.hadm_id::bigint hadm,intime::timestamp ti,
          least(outtime::timestamp,dischtime::timestamp,deathtime::timestamp) horizon
          from {src('icustays')} i join (select subject_id,anchor_year,anchor_age from {src('patients','hosp')}) p using(subject_id)
          left join (select subject_id,hadm_id,dischtime,deathtime from {src('admissions','hosp')}) a using(subject_id,hadm_id)
          where outtime::timestamp>intime::timestamp and anchor_age::integer+year(intime::timestamp)-anchor_year::integer>=18""")
    q(f"""create temp table menu as select itemid,not regexp_matches(lower(label),'ensure|boost|enlive') core
          from {src('d_items')} where category='Nutrition - Enteral' and linksto='inputevents' and unitname='mL' """)
    assert q("select count(*),countif(core) from menu").fetchone()==(111,94)
    q(f"""create temp table feeds as with x as (
          select subject_id::bigint pid,stay_id::bigint s,hadm_id::bigint hadm,
            starttime::timestamp ts,endtime::timestamp te,orderid::bigint oid,linkorderid::bigint lk,
            statusdescription st,core,coalesce(endtime::timestamp>starttime::timestamp
            and try_cast(rate as double)>0 and lower(rateuom) in ('ml/hour','ml/hr','ml/h') and statusdescription<>'Bolus',false) good
            from {src('inputevents')} join menu using(itemid)
            where try_cast(amount as double)>0 and amountuom in ('mL','L') and statusdescription<>'Rewritten' and statusdescription<>'')
          select * from x join p using(pid,s,hadm) where horizon>ti""")
    for name,cond,n in [('cohort','core',10762),('broad','true',11074)]:
        rows=q(f"""select pid,s,hadm,ti,ts,horizon from feeds where {cond} and ts>=ti and ts<horizon
        qualify row_number()over(partition by pid order by ts,s,oid)=1 order by pid""").fetchall()
        assert len(rows)==n
        out(name+'_sql',HEAD,rows)
    q(f"""copy (select f.s,ts,te,oid,lk,st,core,good from feeds f join read_csv_auto('{(TMP/'cohort_sql.csv').as_posix()}') using(s))
        to '{(TMP/'feeds_sql.parquet').as_posix()}' (format parquet)""")
    q(f"""copy (select distinct c.pid from feeds f join read_csv_auto('{(TMP/'cohort_sql.csv').as_posix()}') c using(pid)
           where f.s<>c.s and f.ts<c.t0 and f.core)
           to '{(TMP/'prior_sql.parquet').as_posix()}' (format parquet)""")

def py():
    import independent as x
    x.BASE=ROOT
    stays=x.adult_stays(x.observation_limits())
    main,wide=x.formula_sets()
    assert len(main)==94 and len(wide)==111
    indexes=[{},{}]
    with gzip.open(ROOT/'icu/inputevents.csv.gz','rt',encoding='utf8',newline='') as stream,(TMP/'feeds_py.csv').open('w',encoding='utf8',newline='') as sink:
        w=csv.writer(sink,lineterminator='\n')
        w.writerow('s ts te oid lk st core good'.split())
        r=csv.reader(stream)
        idx=next(r).index
        p,a,s,b,e,k,v,u,rt,ru,o,l,st=map(idx,'subject_id hadm_id stay_id starttime endtime itemid amount amountuom rate rateuom orderid linkorderid statusdescription'.split())
        for y in r:
            if y[k] not in wide or y[s] not in stays:continue
            if y[st] in ('','Rewritten') or y[u] not in ('mL','L') or x.numeric(y[v])<=0:continue
            pid,hadm,ti,stop,_=stays[y[s]]
            if y[p]!=pid or y[a]!=hadm or stop<=ti:continue
            core=y[k] in main
            good=bool(y[e] and y[e]>y[b] and x.numeric(y[rt])>0 and y[ru].lower() in ('ml/hour','ml/hr','ml/h') and y[st]!='Bolus')
            w.writerow([y[s],y[b],y[e],y[o],y[l],y[st],int(core),int(good)])
            t=x.dt(y[b])
            if ti<=t<stop:
                entry=(t,int(y[s]),int(y[o]),hadm,ti,stop)
                for i in range(2 if core else 1):
                    if pid not in indexes[i] or indexes[i][pid]>entry:indexes[i][pid]=entry
    for i,name,n in [(1,'cohort',10762),(0,'broad',11074)]:
        assert len(indexes[i])==n
        rows=((p,s,h,ti,b,end) for p in sorted(indexes[i],key=int) for b,s,_,h,ti,end in [indexes[i][p]])
        out(name+'_py',HEAD,rows)

if __name__=='__main__':
    guarded(sql if sys.argv[1]=='sql' else py)
