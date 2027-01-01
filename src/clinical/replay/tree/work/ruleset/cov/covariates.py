"""MIMIC-IV v3.1. No outcomes. Import after common.begin(), then call build_cov().

Everything patient-level stays in the existing in-memory DuckDB connection.
The result cov has one row per co.s. Absence of recorded exposure is not absence of therapy.
"""
from pathlib import Path
import os, sys, re, hashlib
HERE=Path(__file__).resolve().parent
G25=Path(os.environ.get('GRV_SOURCES',str(HERE.parent.parent/'sources')))
sys.path[:0]=[str(G25),str(G25/'eicu'/'.deps')]
from common import q,one,src,ids,root
CODE=Path(os.environ['MIMIC_DUCKDB_CONCEPTS'])
HASHES={'comorbidity/charlson.sql':'ea5e68978bbf47b0798916486723baa4659562950d18515c2101340e83dd4f53',
        'treatment/ventilation.sql':'4171114e000030a542ea860413c2576e5937e3da278608fe7fb81e21c1fe1ba9'}
def official(rel):
    b=(CODE/rel).read_bytes()
    assert hashlib.sha256(b).hexdigest()==HASHES[rel]
    return b.decode('utf8').replace('\r\n','\n')
MED={'pressor':[221906,221289,221749,221662,222315,229617,229630,229631,229632,229709,229764],
     'sedative':[222168,225150,229420,221668,221385],
     'opioid':[221744,225942,225972,221833,225154,225973]}
RESP=[226732,223849,229314]
PROC=[225792,225794,225469,225470,225478,229585]

def chart_cov(chart_table=None):
    text=official('treatment/ventilation.sql')
    modes=re.search(r'OR ventilator_mode IN (\([^\n]+\))\s+OR ventilator_mode_hamilton IN (\([^\n]+\))',text)
    assert modes
    if chart_table is None:
        chart_table=f"""(select stay_id::bigint s,charttime::timestamp ct, storetime::timestamp wt,
            itemid::int k,value val from {src('chartevents')} where itemid in ('226732','223849','229314'))"""
    else:
        assert re.fullmatch('[A-Za-z_][A-Za-z0-9_]*',chart_table)
    print('Reading recent device and ventilator settings',flush=True)
    q(f"""create or replace temp table cv_device as with r as (
            select c.s,ct,coalesce(wt<c.t0,false) timely,
             k=226732 and val in ('Tracheostomy tube','Trach mask ') trach,
             k=226732 and val='Endotracheal tube' ett,
             (k=223849 and val in {modes[1]}) or (k=229314 and val in {modes[2]}) imode
            from {chart_table} ch join co c using(s)
            where k in {ids(RESP)} and ct>=greatest(c.ti,c.t0-interval 24 hour) and ct<c.t0 and nullif(trim(val),'') is not null
         ), d as (
           select s,ct,bool_or(timely) timely,bool_or(trach) trach_any,bool_or(ett or imode) signal_any,
              bool_or(trach and timely) trach_now,bool_or((ett or imode) and timely) signal_now,
              bool_or(ett and timely) ett_now,bool_or(imode and timely) imode_now
           from r group by s,ct)
        select s,bool_or(timely) device_obs,true device_obs_chart,
           bool_or(trach_now) trach_24,bool_or(ett_now) ett_24,bool_or(imode_now) mode_24,
           bool_or(signal_now and not trach_now) device_24,bool_or(signal_any and not trach_any) device_24_chart,
           bool_or(signal_now and not trach_now and ct>=t0-interval 6 hour) device_6
        from d join co using(s) group by s""")
    print('Device evidence ready',flush=True)

def demography():
    q(f"""create or replace temp table cv_identity as
           with x as (select subject_id::bigint pid,gender sex,anchor_year_group era,anchor_year::int yy,anchor_age::int aa
                     from {src('patients','hosp')}),
           y as (select stay_id::bigint s,first_careunit icu from {src('icustays')}),
           a as (select hadm_id::bigint hadm,admittime::timestamp adm from {src('admissions','hosp')})
           select s,aa+year(ti)-yy age,sex,era,icu,epoch(t0-ti)/3600.0 icu_hours,adm
           from co left join x using(pid) left join y using(s) left join a using(hadm)""")
    q(f"""create or replace temp table cv_svc as
      with x as (select hadm_id::bigint hadm,transfertime::timestamp tr,curr_service sv
              from {src('services','hosp')}), y as (
             select c.s,x.tr,x.sv,coalesce(contains(lower(x.sv),'surg') or x.sv='ORTHO',false) sx,
               dense_rank() over(partition by c.s order by tr desc) rk
             from co c join x using(hadm) where tr<t0 and sv is not null)
      select s,case when count(distinct sx)=1 then bool_or(sx) end surg_service,
             count(distinct sv)>1 svc_tie from y where rk=1 group by s""")
    q(f"""create or replace temp table cv_pacu as
           with t as (select hadm_id::bigint hadm,careunit loc,intime::timestamp startloc,
                     outtime::timestamp endloc from {src('transfers','hosp')})
           select c.s,coalesce(bool_or(loc='PACU' and endloc>=ti-interval 24 hour and endloc<=ti and endloc<t0),false) pacu_icu,
             bool_or(loc is not null) transfer_obs
           from co c join t using(hadm) where startloc<t0 group by s""")

def historical_cci():
    text=official('comorbidity/charlson.sql')
    flags=text.split('ad.hadm_id,\n',1)[1].split('  FROM mimiciv_hosp.admissions',1)[0]
    weights=text.split('age_score + ',1)[1].split(' AS charlson_comorbidity_index',1)[0]
    assert flags.count('MAX(')==17 and 'age_score' not in weights and '6 * aids' in weights
    q(f"""create or replace temp table cv_hist as
        with z as (select subject_id::bigint pid,hadm_id::bigint hist, dischtime::timestamp tt
                  from {src('admissions','hosp')})
        select c.s,c.pid,z.hist,adm-z.tt<=interval 365 days recent
        from co c join cv_identity using(s) join z using(pid)
        where hist<>c.hadm and z.tt<adm and z.tt<t0""")
    assert one("select count(*) from cv_hist join co using(s) where hist=hadm")==0
    q(f"""create or replace temp table cv_coded as with x as (
             select subject_id::bigint pid,hadm_id::bigint hist,icd_version vv,icd_code cd
             from {src('diagnoses_icd','hosp')})
           select s,hist,recent,case when vv='9' then cd end icd9_code,
                  case when vv='10' then cd end icd10_code
           from cv_hist join x using(pid,hist) where vv in ('9','10') and nullif(trim(cd),'') is not null""")
    q(f"""create or replace temp table cv_cci as with y as (
          select s, count(distinct hist) coded_n, {flags} from cv_coded group by s)
          select s,coded_n,({weights})::int cci from y""")
    q(f"""create or replace temp table cv_recent as with y as (
          select s, {flags} from cv_coded where recent group by s)
          select s,({weights})::int cci_365 from y""")
    q('drop table cv_coded')
    q("""create or replace temp table cv_history as
          select s,count(distinct hist) prior_n, count(distinct hist) filter(where recent) prior_365_n
          from cv_hist group by s""")
    q('drop table cv_hist')

def procedures():
    q(f"""create or replace temp table cv_proc as
       with x as (select stay_id::bigint s,starttime::timestamp ts,endtime::timestamp te,
         storetime::timestamp wt,itemid::int k from {src('procedureevents')} where statusdescription!='Rewritten'),
       y as (select c.s,k,coalesce(wt<t0,false) ok,te>t0 active,te>greatest(ti,t0-interval 24 hour) recent,
                 te<=t0 finished from co c join x using(s) where ts<t0 and te>ti and te>ts)
       select s,bool_or(ok) procedure_any,bool_or(ok and recent) procedure_obs,
              bool_or(ok and recent and k in (225792,225794)) vent_proc_obs,
              bool_or(ok and active and k=225792) vent,bool_or(active and k=225792) vent_chart,
              bool_or(ok and recent and k=225792) vent_proc_24,bool_or(recent and k=225792) vent_proc_24_chart,
              bool_or(ok and k=225469) or_received,bool_or(k=225469) or_received_chart,
              bool_or(ok and k=225470) or_sent,bool_or(ok and k=225478 and finished) operation_done,
              bool_or(ok and k=229585 and finished) bedside_surgery
       from y group by s""")

def medications():
    extract=[]
    for role,keys in MED.items():
        hit=f'k in {ids(keys)} and (inf or dose)' if role!='pressor' else f'k in {ids(keys)} and inf'
        for suf,pred in [('', 'inf and te>t0 and ok'),('_chart','inf and te>t0'),
                         ('_24','ok'),('_24_chart','true'),('_inf24','inf and ok')]:
            extract.append(f'bool_or(({hit}) and ({pred})) {role}{suf}')
        extract.append(f'bool_or(ok) {role}_obs')
    print('Reading baseline medication evidence',flush=True)
    q(f"""create or replace temp table cv_med as with x as (
        select stay_id::bigint s,itemid::int k,starttime::timestamp ts,endtime::timestamp te,storetime::timestamp wt,
             coalesce(try_cast(amount as double)>0,false) dose,coalesce(try_cast(rate as double)>0 and statusdescription!='Bolus',false) inf
        from {src('inputevents')} where statusdescription!='Rewritten' and
           itemid in (select itemid from {src('d_items')} where category='Medications' and linksto='inputevents')
       ), y as (select x.*,coalesce(wt<t0,false) ok,t0 from x join co using(s)
               where ts<t0 and te>greatest(ti,t0-interval 24 hour) and te>ts and (inf or dose))
       select s,true med_obs_chart,bool_or(ok) med_obs,
          bool_or(k in (221906,221289,221749,221662,222315) and inf and ok) pressor_core24,
          bool_or(k=221712 and ok) ketamine24,
          {','.join(extract)} from y group by s""")

def combine_cov():
    cols=[]
    for tab in ('cv_proc','cv_device','cv_med'):
        for f in q('select * from '+tab+' limit 0').description:
            if f[0]!='s':
                cols.append(f'coalesce({f[0]},false) as {f[0]}')
    q(f"""create or replace temp table cov as with b as (
           select s,age,sex,icu_hours,icu,era,surg_service,coalesce(svc_tie,false) svc_tie,
             coalesce(transfer_obs,false) transfer_obs,coalesce(pacu_icu,false) pacu_icu,
             coalesce(prior_n,0) prior_n,coalesce(prior_n,0)>0 prior_adm,
             coalesce(prior_365_n,0) prior_365_n, coalesce(coded_n,0)>0 prior_coded,cci,cci_365,{','.join(cols)}
           from cv_identity left join cv_svc using(s) left join cv_pacu using(s) left join cv_history using(s)
             left join cv_cci using(s) left join cv_recent using(s) left join cv_proc using(s)
             left join cv_device using(s) left join cv_med using(s))
           select *,pacu_icu or or_received or operation_done as postop_proxy,
                device_obs or vent_proc_obs as vent_obs,device_24 or vent_proc_24 as vent_24,
                device_24_chart or vent_proc_24_chart as vent_24_chart,
                transfer_obs or procedure_any as postop_obs,
                pacu_icu or or_received_chart or operation_done as postop_chart
           from b""")
    assert one('select count(*)=count(distinct s) and count(*)=(select count(*) from co) from cov')
    assert one('select count(*) from cov where (prior_coded and not prior_adm) or (cci is not null and not prior_coded)')==0
    print('Baseline covariates ready',flush=True)

def finish_cov():
    demography()
    historical_cci()
    procedures()
    medications()
    combine_cov()

def build_cov(chart_table=None):
    chart_cov(chart_table)
    finish_cov()
