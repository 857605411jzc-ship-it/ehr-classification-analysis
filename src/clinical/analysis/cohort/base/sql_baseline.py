"""DuckDB arm. Independent projections of the MIMIC-IV v3.1 sources."""
from pathlib import Path
import os,sys,traceback,re,hashlib
H=Path(__file__).resolve().parent
P=Path(os.environ.get('GRV_PRIVATE',H.parent/'private'))
M=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'
sys.path.insert(0,str(H.parent.parent/'sources/eicu/.deps'))
import duckdb
db=duckdb.connect(':memory:',config={'memory_limit':'1200MB','threads':1,'max_temp_directory_size':'0B','preserve_insertion_order':False})
q=db.execute
q('SET enable_progress_bar=false')
code=Path(os.environ['MIMIC_DUCKDB_CONCEPTS'])
def official(name,expected):
    f=(code/name).read_bytes()
    assert hashlib.sha256(f).hexdigest()==expected
    return f.decode('utf8').replace('\r\n','\n')
def quote(p):return "'"+p.as_posix().replace("'","''")+"'"
def source(file):
    return f"""read_csv({quote(file)},header=true,all_varchar=true,delim=',',quote='"',escape='"',sample_size=2048)"""
def raw(name):return source(M/(name+'.csv.gz'))
def save(tag,sql):
    q(f"copy ({sql} order by pid) to {quote(P/(tag+'_sql.csv'))} (header,delimiter ',')")
    print('SQL',tag,'complete',flush=True)
def prepare():
    q(f"""create temp table c as select pid::bigint pid, s::bigint s,hadm::bigint hadm,ti::timestamp ti,
           t0::timestamp t0,greatest(ti::timestamp,t0::timestamp-interval 24 hour) t1
           from {source(P/'cohort_sql.csv')}""")
    assert q('select count(*)=10762 and count(distinct pid)=10762 from c').fetchone()[0]
def charts():
    print('SQL chart',flush=True)
    v=official('treatment/ventilation.sql','4171114e000030a542ea860413c2576e5937e3da278608fe7fb81e21c1fe1ba9')
    mode=re.search(r'OR ventilator_mode IN (\([^\n]+\))\s+OR ventilator_mode_hamilton IN (\([^\n]+\))',v)
    q(f"""create temp table ca as with a as (
       select stay_id::bigint s,charttime::timestamp ct,storetime::timestamp wt,itemid::int k,
         case when itemid in ('226732','223849','229314') then value end v,try_cast(valuenum as double) z
       from {raw('icu/chartevents')} where itemid in ('220052','220181','225312','220045','226732','223849','229314'))
       select pid,ct,wt>=ct nn,k,z,
            coalesce(trim(v)<>'',false) obs,
            coalesce(k=226732 and v='Endotracheal tube' or k=223849 and v in {mode[1]} or k=229314 and v in {mode[2]},false) inv,
            coalesce(k=226732 and v in ('Tracheostomy tube','Trach mask '),false) trach
       from a join c using(s) where ct>=t1 and ct<t0 and wt<t0""")
    col=[]
    for suff,filt in (('','true'),('_nn','nn')):
        q(f"""create temp table d{suff} as with stamps as (
            select pid,ct,bool_or(obs) observed,bool_or(inv) and not bool_or(trach) hit,
             avg(z) filter(where k in (220052,220181,225312) and z>0 and z<300) pressure,
             avg(z) filter(where k=220045 and z>0 and z<300) pulse
            from ca where {filt} group by pid,ct)
            select pid,bool_or(observed) device_obs{suff},bool_or(hit) device{suff},min(pressure) mb{suff},max(pulse) hr{suff}
            from stamps group by pid""")
        col.extend([f'coalesce({a}{suff},false)::int {a}{suff}' for a in ('device_obs','device')]+['mb'+suff,'hr'+suff])
    save('chart',f"select pid,{','.join(col)} from c left join d using(pid) left join d_nn using(pid)")
    q('drop table ca')
def labs():
    print('SQL lab',flush=True)
    save('labs',f"""with y as (select hadm_id::bigint hadm,charttime::timestamp ct,storetime::timestamp wt,
       itemid k,try_cast(valuenum as double) z,lower(trim(valueuom)) u
       from {raw('hosp/labevents')} where itemid in ('50912','51265')),
     t as (select pid,wt>=ct nn,case when k='50912' and u='mg/dl' and z>0 and z<=150 then z end cr,
          case when k='51265' and u='k/ul' and z>0 and z<=10000 then z end plt
          from c join y using(hadm) where ct>=t1 and ct<t0 and wt<t0)
     select pid,max(cr) cr,max(cr) filter(where nn) cr_nn,min(plt) plt,min(plt) filter(where nn) plt_nn
     from c left join t using(pid) group by pid""")
def profile():
    print('SQL history and wards',flush=True)
    text=official('comorbidity/charlson.sql','ea5e68978bbf47b0798916486723baa4659562950d18515c2101340e83dd4f53')
    diseases=text.split('ad.hadm_id,\n',1)[1].split('  FROM mimiciv_hosp.admissions',1)[0]
    weights=text.split('age_score + ',1)[1].split(' AS charlson_comorbidity_index',1)[0]
    flags=re.findall(r'\) AS ([a-z_]+)',diseases)
    assert len(flags)==17
    mask='+'.join(f'{1<<i}*{f}' for i,f in enumerate(flags))
    q(f"""create temp table ad as select subject_id::bigint pid,hadm_id::bigint h,admittime::timestamp t,dischtime::timestamp te
              from {raw('hosp/admissions')}""")
    q("""create temp table hh as select c.pid,old.h, current_ad.t-old.te<=interval 365 day recent
         from c join ad current_ad on current_ad.h=c.hadm and c.pid=current_ad.pid
          join ad old on c.pid=old.pid and old.h<>c.hadm and old.te<current_ad.t and old.te<c.t0""")
    assert q('select count(*) from c join hh using(pid) where hadm=h').fetchone()[0]==0
    q(f"""create temp table flags as with d as (
          select subject_id::bigint pid,hadm_id::bigint h,icd_version v,icd_code code from {raw('hosp/diagnoses_icd')}),
         y as (select pid,h,recent,if(v='9',code,null) icd9_code,if(v='10',code,null) icd10_code from d join hh using(pid,h)
            where v in ('9','10') and trim(code)<>''),
         cond as (select pid,limited,count(distinct h) coded_n,{diseases} from y cross join (values (0),(1)) w(limited)
                 where limited=0 or recent group by pid,limited)
         select pid,limited,coded_n,{mask} mask17,({weights})::int cci from cond""")
    q("""create temp table cc as select pid,hist_n,coalesce(coded_n,0) coded_n,mask17,cci,cci365
         from (select pid,count(distinct h) hist_n from hh group by pid)
         left join (select pid,coded_n,mask17,cci from flags where limited=0) using(pid)
         left join (select pid,cci cci365 from flags where limited=1) using(pid)""")
    q("""create temp macro unit5(v) as (case when v is null then null
              when v like 'Medical Intensive Care Unit%' or v like 'Coronary Care Unit%' then 1
              when v like 'Cardiac Vascular Intensive Care Unit%' then 2
              when v like 'Surgical Intensive Care Unit%' or v like 'Trauma SICU%' then 3
              when v like 'Neuro%' then 4 else 5 end)""")
    q(f"""create temp table tr as with src as (select hadm_id::bigint hadm,transfer_id::bigint tr_id,
                 careunit loc,intime::timestamp arrival,outtime::timestamp depart from {raw('hosp/transfers')})
          select pid,ti,t0,loc,tr_id,arrival,depart from src join c using(hadm) where arrival<t0 and loc is not null""")
    q(f"""create temp table icu_map as select stay_id::bigint s,first_careunit from {raw('icu/icustays')}""")
    q("""create temp table ward as with u as (
            select tr.*,first_careunit inu,arrival<=ti at_ti,(depart is null or depart>=t0) at_t0 from tr
            join (select pid,s from c) c using(pid) join icu_map using(s)
            where depart is null or (depart>ti and depart>arrival)), w as (
            select *,at_ti and arrival=max(arrival) filter(where at_ti) over(partition by pid) tie_i,
                   at_t0 and arrival=max(arrival) filter(where at_t0) over(partition by pid) tie_0 from u)
          select pid,if(count(distinct loc) filter(where tie_i)=1,max(loc) filter(where tie_i),null) from_unit,
               if(count(distinct loc) filter(where tie_0)=1,max(loc) filter(where tie_0),null) pre_unit,
               countif(tie_i) entry_latest_n,(count(distinct loc) filter(where tie_i)>1)::int entry_conflict,
               countif(tie_0) pre_latest_n,(count(distinct loc) filter(where tie_0)>1)::int pre_conflict,
               first(loc order by arrival desc,tr_id desc) last_seen,
               countif(at_ti) on_entry,countif(at_t0) at_start,count(*) ward_n,countif(arrival=ti) exact_entry,
               bool_or(inu=loc)::int first_seen,bool_or(unit5(inu)=unit5(loc))::int first_class_seen,
               (count(distinct loc)>1)::int any_change,(count(distinct unit5(loc))>1)::int any_class_change
          from w group by pid""")
    q(f"""create temp table svc as with f as (
         select hadm_id::bigint hadm,transfertime::timestamp tt,curr_service sv from {raw('hosp/services')}),
        g as (select pid,contains(lower(sv),'surg') or sv='ORTHO' surg from f join c using(hadm)
         where tt<t0 and sv is not null qualify dense_rank() over (partition by pid order by tt desc)=1)
         select pid,if(count(distinct surg)=1,max(surg)::int,null) surg_service from g group by pid""")
    save('profile',f"""with d as (
          select subject_id::bigint pid,gender sex,anchor_age::int aa,anchor_year::int yr,anchor_year_group era from {raw('hosp/patients')}),
          y as (select stay_id::bigint s,first_careunit icu from {raw('icu/icustays')}),
          a as (select pid,bool_or(loc='PACU' and depart between ti-interval 24 hour and ti and depart<t0) pacu from tr group by pid)
          select pid,aa+year(ti)-yr age,sex,era,epoch(t0-ti)/3600.0 icu_hours,icu,unit5(icu) u5,
          coalesce(hist_n,0) hist_n,coalesce(coded_n,0) coded_n,mask17,cci,cci365,
          case when cci is null then 0 when cci=0 then 1 when cci<=2 then 2 else 3 end histcat,
          coalesce(pacu,false)::int pacu,surg_service,from_unit,pre_unit,coalesce(unit5(pre_unit),5) pre_u5,last_seen,
          coalesce(on_entry,0) on_entry,coalesce(at_start,0) at_start,coalesce(ward_n,0) ward_n,
          coalesce(unit5(from_unit),5) from_u5,coalesce(exact_entry,0) exact_entry,
          coalesce(entry_latest_n,0) entry_latest_n,coalesce(entry_conflict,0) entry_conflict,
          coalesce(pre_latest_n,0) pre_latest_n,coalesce(pre_conflict,0) pre_conflict,coalesce(first_seen,0) first_seen,
          coalesce(first_class_seen,0) first_class_seen,coalesce(from_unit=pre_unit,false)::int start_matches_entry,
          coalesce(any_change,0) any_change,coalesce(any_class_change,0) any_class_change
          from c left join d using(pid) left join y using(s) left join cc using(pid)
              left join ward using(pid) left join a using(pid) left join svc using(pid)""")
def therapy():
    print('SQL procedures and medications',flush=True)
    for tab,cols,fr in (
      ('a',dict(received='k=225469',operated='k=225478 and ed<=t0',invasive='k=225792 and ed>t1',
              vent_src='k in (225792,225794) and ed>t1'),
       "from ("+"select stay_id::bigint s,starttime::timestamp ts,endtime::timestamp ed,storetime::timestamp wt,itemid::int k "+
       f"from {raw('icu/procedureevents')} where statusdescription<>'Rewritten' and itemid in ('225792','225794','225469','225478')) "+
       "join c using(s) where ed>ts and ts<t0 and wt<t0 and ed>ti"),
      ('b',dict(pressor='k in (221906,221289,221749,221662,222315,229617,229630,229631,229632,229709,229764) and inf',
                sedative='k in (222168,225150,229420,221668,221385)',opioid='k in (221744,225942,225972,221833,225154,225973)',med_src='true'),
        f"""from (select stay_id::bigint s,starttime::timestamp ts,endtime::timestamp ed,storetime::timestamp wt,itemid::int k,
           try_cast(rate as double)>0 and statusdescription!='Bolus' inf,try_cast(amount as double)>0 dose
           from {raw('icu/inputevents')} where statusdescription!='Rewritten' and itemid in (
            select itemid from {raw('icu/d_items')} where category='Medications' and linksto='inputevents'))
           join c using(s) where ed>ts and ts<t0 and wt<t0 and ed>t1 and (dose or inf)""")):
        expressions=','.join(f'bool_or(({v}) and {clause}) {k}{suf}' for k,v in cols.items() for suf,clause in [('', 'true'),('_nn','wt>=ts')])
        q(f"create temp table {tab} as select pid,{expressions} {fr} group by pid")
    both=['received','operated','invasive','vent_src','pressor','sedative','opioid','med_src']
    project=','.join(f'coalesce({k}{s},false)::int {k}{s}' for s in ('','_nn') for k in both)
    save('therapy',f"select pid,{project} from c left join a using(pid) left join b using(pid)")
def guard(fn):
    try:fn()
    except Exception as ex:
        print(type(ex).__name__,[(Path(t.filename).name,t.lineno)for t in traceback.extract_tb(ex.__traceback__)],flush=True)
        if isinstance(ex,(duckdb.BinderException,duckdb.ParserException)):print(str(ex)[:220])
        sys.exit(1)
if __name__=='__main__':
    def main():
        prepare()
        for arg in sys.argv[1:]:globals()[arg]()
    guard(main)
