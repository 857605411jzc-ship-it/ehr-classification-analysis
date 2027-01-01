"""All process outcomes in this module are sums, measurements or workflow records."""
from prepare import P,W,D,check,setup,A
from pathlib import Path
import csv,sys,datetime as dt,gzip,hashlib,json,math,statistics as stat
from decimal import Decimal as Dec
from collections import defaultdict
def csvrows(fn):
    with (P/(fn+'.csv')).open(encoding='utf-8-sig',newline='') as fp:yield from csv.DictReader(fp)
def dtm(x):return dt.datetime.fromisoformat(x)
def diff(x,b):return int((dtm(x)-b).total_seconds())
def connect():
    setup()
    import duckdb
    c=duckdb.connect(':memory:',config={'threads':2,'memory_limit':'760MB','max_temp_directory_size':'0B','preserve_insertion_order':False})
    c.execute('set enable_progress_bar=false')
    return c
def patients():
    import os
    return Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'/'hosp'/'patients.csv.gz'
def sq():
    db=connect();q=db.execute
    root=P.as_posix()
    q(f"""create temp table c as select pid,s,t0,epoch(horizon-t0)::bigint stop_s,land72::int land,
       r72::int lr,d72::int ld,year(t0)-anchor_year::int shift_y
       from read_csv_auto('{root}/process_sql.csv') join
       (select subject_id::bigint pid,anchor_year from read_csv_auto('{patients().as_posix()}')) using(pid)""")
    q(f"""create temp table o as select pid,epoch(ct-t0)::bigint t, k,x::decimal(24,9) v
        from read_parquet('{root}/outputs_sql.parquet') join c using(s)""")
    q("""create temp table rr as select pid,t,t//86400 j,t//21600 h,max(v) v
        from o where k in (227510,227511) and v is not null group by all""")
    q("""create temp table b as select *,sum(v) over(partition by pid,j order by t rows unbounded preceding) accum,
         sum(v) over(partition by pid order by t range between 21599 preceding and current row) roll,
         sum(v) over(partition by pid order by t range between 21600 preceding and current row) incl,
         count(*) over(partition by pid order by t range between 21599 preceding and current row) n6,sum(v) over(partition by pid,h) block6 from rr""")
    q("""create temp table m as select pid,max(v) peak,max(accum) daily,max(roll) peakrol,max(incl) peakinc,max(block6) peakblk,
         max(roll)filter(where t>=21600) rollfull,max(roll)filter(where n6>=2) rollmulti,max(roll)filter(where t>=21600 and n6>=2) rollboth,min(t)filter(where accum>300) trg,min(t)filter(where v>300) peak_t,
         min(t)filter(where v>200) rf,count(*) r_n,
         countif(t<86400) d0,countif(j=1) d1,countif(j=2) d2,
         countif(v between 60 and 150) mid_n from b group by pid""")
    q("""create temp table day1 as select pid, count(*) nd, max(v) dmax,median(v::double) dmed,
         countif(v between 60 and 150) sm,countif(v>0) pos,countif(t<=trg) ntr,
         sum(v)filter(where t<=trg) atr,max(v)filter(where t<=trg) ptr,
         first(v order by t) fst,last(v order by t)filter(where t<=trg) atx,
         trg-min(t) spansec from b join m using(pid) where j=trg//86400 group by pid,trg""")
    q("""create temp table z as select pid, min(t)filter(where vv>200) df,
        (count(vv)>0)::int+(countif(vv>200)>0)::int d, max((k=226571 and coalesce(v,0)>0)::int) em,
        countif(k=227510 and v between 0 and 2000) voln,countif(k=227510 and v>0 and v<=2000) volp,coalesce(sum(v)filter(where k=227510 and v between 0 and 2000),0) volsum,count(*) anyrows from (select *,case when k in (226573,226575,226576,226630) then v end vv from o) group by pid""")
    q(f"""create temp table g as select c.pid,k,st,epoch(ct-t0)::bigint t,epoch(wt-t0)::bigint w
            from read_parquet('{root}/charts_sql.parquet') join c using(s)""")
    q("""create temp table idx as select c.pid,rf,df,trg,least(rf,df) fr,
       case when rf=df then 3 when df is null and rf is null then 0 when df is null or rf<df then 1 else 2 end typ
         from c left join m using(pid) left join z using(pid)""")
    q("""create temp table anchors as with a as (select pid,0 n,fr ix from idx union all select pid,1 n,trg ix from idx),
       valid as (select pid,n,st,t,max(t) over(partition by pid,n) last_t from a join g using(pid)
          where st in ('D','F','K','X') and t>=ix-43200 and w>=t and w<ix-3600),
       lastrec as (select pid,n,t,max((st='F')::int) feed,max((st='D')::int) drain,
            max((st='K')::int) clamp,max((st!='F')::int) otherstat from valid where t=last_t group by pid,n,t)
       select pid,n,t,feed,drain,clamp,(1-otherstat) onlyfeed from lastrec""")
    q(f"""create temp table dur as with cuts as
      (select distinct pid, greatest(0,epoch(ts-t0)::bigint) b,least(stop_s,259200,epoch(te-t0)::bigint) e
        from read_parquet('{root}/feeds_sql.parquet') join c using(s) where core and good and te>t0 and ts<t0+least(259200,stop_s)*interval 1 second),
       tagged as (select *,max(e)over(partition by pid order by b,e rows between unbounded preceding and 1 preceding) upto from cuts)
      select pid,sum(greatest(0,e-greatest(b,upto)))::bigint sec from tagged group by pid""")
    q(f"""copy (select c.pid,land,lr,ld,shift_y,least(stop_s,259200) dursec,coalesce(sec,0) feedsec,
           (peak is not null)::int+coalesce((peak>200)::int,0) r,coalesce(d,0) d,
           ((peak is null) and coalesce(anyrows,0)>0)::int fake,coalesce(em,0) em,
           (e.pid is not null)::int app,peak,daily,peakrol,peakinc,peakblk,rollfull,rollmulti,rollboth,coalesce(voln,0) voln,coalesce(volp,0) volp,coalesce(volsum,0) volsum,m.trg,peak_t,coalesce(r_n,0) r_n,
           coalesce(d0,0) d0,coalesce(d1,0) d1,coalesce(d2,0) d2,coalesce(mid_n,0) mid_n,
           nd,dmax,dmed,sm,pos,ntr,atr,ptr,fst,atx,spansec,typ,fr,idx.rf,idx.df,
           a.t tx,a.feed tf,a.drain td,a.clamp tk,a.onlyfeed tu,
           l.t hx,l.feed hf,l.drain hd,l.clamp hk,l.onlyfeed hu
       from c left join m using(pid) left join day1 using(pid) left join z using(pid) left join idx using(pid)
       left join (select distinct pid from g where st='A') e using(pid)
       left join (select * from anchors where n=1) a using(pid) left join (select * from anchors where n=0) l using(pid)
       left join dur using(pid) order by pid) to '{root}/phen_sql.csv' (header)""")
    db.close()
def stream():
    people={}
    for x in csvrows('process_py'):
        t0=dtm(x['t0'])
        people[x['s']]={'pid':int(x['pid']),'t0':t0,'land':int(x['land72']),'lr':int(x['r72']),'ld':int(x['d72']),'dursec':min(259200,diff(x['horizon'],t0))}
    assert len(people)==10762
    idmap={str(p['pid']):p for p in people.values()}
    with gzip.open(patients(),'rb') as f:
        k=f.readline().split(b',').index(b'anchor_year')
        for row in f:
            u=row.split(b',',k+1)
            p=idmap.get(u[0].decode())
            if p:p['shift_y']=p['t0'].year-int(u[k])
    reading=defaultdict(dict);gr=defaultdict(list);status=defaultdict(list);segs=defaultdict(list)
    observed=set();em=set();app=set();rc=defaultdict(list)
    for row in csvrows('outputs_py'):
        s=row['s'];observed.add(s)
        if row['x']=='' or row['k'] not in ('227510','227511','226573','226575','226576','226630','226571'):continue
        t=diff(row['ct'],people[s]['t0']);v=Dec(row['x'])
        if row['k']=='226571':
            if v>0:em.add(s)
        elif row['k'] in ('227510','227511'):
            reading[s][t]=max(reading[s].get(t,Dec('0')),v)
            if row['k']=='227510' and v<=2000:rc[s].append(v)
        else:gr[s].append((t,v))
    for x in csvrows('charts_py'):
        s=x['s'];b=people[s]['t0']
        if x['st']=='A':app.add(s)
        if x['st'] in ('F','D','K','X') and x['wt'] and x['wt']>=x['ct']:
            status[s].append((diff(x['ct'],b),diff(x['wt'],b),x['st']))
    for f in csvrows('feeds_py'):
        s=f['s']
        if s in people and f['core']==f['good']=='1':
            p=people[s];a=max(0,diff(f['ts'],p['t0']));b=min(p['dursec'],diff(f['te'],p['t0']))
            if a<b:segs[s].append((a,1));segs[s].append((b,-1))
    def find(rows,when):
        if when is not None:
            v=[(t,i) for t,w,i in rows if t+43200>=when and w+3600<when]
            if v:
                last=max(v)[0]; st={i for t,i in v if t==last}
                return [last,int('F' in st),int('D' in st),int('K' in st),int(st=={'F'})]
        return [None]*5
    def full():
        for s,pt in sorted(people.items(),key=lambda x:x[1]['pid']):
            o=pt.copy();del o['t0']
            a=sorted(reading[s].items())
            fr=min((t for t,v in a if v>200),default=None)
            fd=min((t for t,v in gr[s] if v>200),default=None)
            first=min((t for t in [fr,fd] if t is not None),default=None)
            typ=0 if first is None else (int(fr==first)+2*int(fd==first))
            o.update(r=int(bool(a))+int(fr is not None),d=int(bool(gr[s]))+int(fd is not None),rf=fr,df=fd,fr=first,typ=typ,
                     app=int(s in app),em=int(s in em),fake=int(s in observed and not a),r_n=len(a),voln=len(rc[s]),volp=sum(t>0 for t in rc[s]),volsum=sum(rc[s]))
            z=total=past=0
            for t,flag in sorted(segs[s]):
                if z:total+=t-past
                z+=flag;past=t
            assert z==0
            o.update(feedsec=total,peak=max((v for _,v in a),default=None),mid_n=sum(60<=v<=150 for _,v in a),
                     peak_t=next((t for t,v in a if v>300),None))
            dl=[[],[],[]];bl=defaultdict(list);rs=[];ic=[];tot=[0,0,0];trg=None
            for t,v in a:
                j=t//86400;dl[j].append((t,v));tot[j]+=v
                if tot[j]>300 and trg is None:trg=t
                bl[t//21600].append(v)
                vals=[y for x,y in a if t-21600<x<=t]
                rs.append((t,len(vals),sum(vals)))
                ic.append(sum(y for x,y in a if 0<=t-x<=21600))
            o.update(trg=trg,peakrol=max((v for _,_,v in rs),default=None),peakblk=max(map(sum,bl.values()),default=None),
                     peakinc=max(ic,default=None),rollfull=max((v for t,i,v in rs if t>=21600),default=None),
                     rollmulti=max((v for t,i,v in rs if i>=2),default=None),rollboth=max((v for t,i,v in rs if i>=2 and t>=21600),default=None),
                     daily=max(tot) if a else None)
            for j in range(3):o['d'+str(j)]=len(dl[j])
            if trg is not None:
                day=dl[trg//86400];lv=[v for t,v in day];tv=[v for t,v in day if t<=trg]
                o.update(nd=len(day),dmax=max(lv),dmed=stat.median(lv),sm=sum(60<=v<=150 for v in lv),pos=sum(v>0 for v in lv),
                         ntr=len(tv),atr=sum(tv),ptr=max(tv),fst=lv[0],atx=tv[-1],spansec=trg-day[0][0])
            else:o.update(dict.fromkeys('nd dmax dmed sm pos ntr atr ptr fst atx spansec'.split()))
            for tag,t in [('t',trg),('h',first)]:o.update(zip([tag+x for x in 'xfdku'],find(status[s],t)))
            yield o
    with (P/'phen_py.csv').open('w',newline='') as output:
        wr=None
        for row in full():
            if not wr:wr=csv.DictWriter(output,list(row),lineterminator='\n');wr.writeheader()
            wr.writerow(row)
if __name__=='__main__':
    check()
    try:{'sql':sq,'py':stream}[sys.argv[1]]()
    except Exception as err:
        import traceback
        print(type(err).__name__,[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(err.__traceback__)])
        sys.exit(1)
