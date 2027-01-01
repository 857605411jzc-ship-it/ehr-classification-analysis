"""Blinded process/physiology audit. No endpoint columns. DuckDB in-memory."""
from common import *
outdir=Path(__file__).resolve().parent
def save(file):
 (outdir/(file+'.json')).write_text(json.dumps(res,ensure_ascii=False,indent=2),encoding='utf-8')
def buildphys(full=True):
 q(f"""create temp table la as select s,t0,ct,wt,k,z,u,sp,tp from
 (select hadm_id::bigint hadm,charttime::timestamp ct,storetime::timestamp wt,itemid::integer k,try_cast(valuenum as double) z,trim(lower(valueuom)) u,specimen_id sp,case when itemid='52033' then trim(upper(value)) end tp
 from {src('labevents','hosp')} where itemid in ('50912','51265','50885','50821','50816','52033')) join co using(hadm)
 where ct>=greatest(ti,t0-interval 24 hour) and ct<t0""")
 print('labs read',flush=True)
 agg('labunits',"""select k,u,count(*) nn from la where k<>52033 group by k,u having count(*)>=11 order by 1,2""")
 q("""create temp table labs as select s,
 max(z)filter(where k=50912 and u='mg/dl' and z>0 and z<=150 and wt<t0) cr,
 min(z)filter(where k=51265 and u='k/ul' and z>0 and z<=10000 and wt<t0) plt,
 max(z)filter(where k=50885 and u='mg/dl' and z>=0 and z<=150 and wt<t0) bili,
 max(z)filter(where k=50912 and u='mg/dl' and z>0 and z<=150) cr_chart,
 min(z)filter(where k=51265 and u='k/ul' and z>0 and z<=10000) plt_chart
 from la group by s""")
 agg("labcheck","select count(*) n,count(cr) creat,count(plt) plat,count(bili) bili from labs")
 save('physio_tmp')
 q(f"""create temp table cb as select s,t0,ct,wt,k,val,z from
 (select stay_id::bigint s,charttime::timestamp ct,storetime::timestamp wt,itemid::integer k,trim(lower(value)) val,try_cast(valuenum as double) z
 from {src('chartevents')} where itemid in ('220052','220181','225312','220045','223835','220739','223900','223901','226732','223849','229314','224687'))
 join co using(s) where ct>=greatest(ti,t0-interval 24 hour) and ct<t0""")
 print('charts read',flush=True)
 derive(full)
def derive(full=True):
 q("""create temp table vt as with bytime as(select s,ct,
 avg(z) filter(where k in (220052,220181,225312) and z>0 and z<300 and wt<t0) mb,
 avg(z) filter(where k=220045 and z>0 and z<300 and wt<t0) hr,
 avg(z) filter(where k in (220052,220181,225312) and z>0 and z<300) mb2,
 avg(z) filter(where k=220045 and z>0 and z<300) hr2,
 max(z)filter(where k=220739 and z between 1 and 4 and wt<t0)+max(z)filter(where k=223900 and z between 1 and 5 and wt<t0 and not regexp_matches(val,'ett|trach|unable|intubat|no response-'))+max(z)filter(where k=223901 and z between 1 and 6 and wt<t0) gcs
 from cb group by s,ct)
 select s,min(mb) mb, max(hr) hr,min(mb2) mb_chart,max(hr2) hr_chart,min(gcs) gcs from bytime group by s""")
 q("""create temp table pf as with z as(select s,sp,min(ct) ct,max(z)filter(where k=50821 and z>0 and z<=800) po,
 max(case when k=50816 and z between 0.2 and 1 then z*100 when k=50816 and z between 20 and 100 then z end) fio
 from la where wt<t0 and k in (50816,50821,52033) and sp is not null group by s,sp having bool_or(tp='ART.')),
 x as (select a.s,a.sp,a.ct,a.po, coalesce(a.fio,arg_max(case when b.z between 0.2 and 1 then b.z*100 when b.z between 20 and 100 then b.z end,b.ct)) fio
 from z a left join (select * from cb where k=223835 and wt<t0) b on a.s=b.s and b.ct<=a.ct and b.ct>=a.ct-interval 4 hour group by a.s,a.sp,a.ct,a.po,a.fio)
 select s,min(100*po/fio) pf from x group by s""")
 q("""create temp table ph as select s,cr,plt,bili,mb,hr,gcs,pf,cr_chart,plt_chart,mb_chart,hr_chart from co left join labs using(s) left join vt using(s) left join pf using(s)""")
 for hh,where in [('all','true'),('24','horizon>t0+interval 24 hour'),('72','horizon>t0+interval 72 hour')]:
  sums=['count(*) n']
  for k in ['mb','hr','cr','plt','bili','gcs','pf']:
   sums.append(f"count(*)-count({k}) {k}_missing")
   sums.append(f"quantile_cont({k},[0,.01,.25,.5,.75,.99,1]) {k}")
  sums+=['countif(cr is not null and plt is not null and mb is not null and hr is not null) complete4','countif(cr is not null and plt is not null and mb is not null and gcs is not null and pf is not null and bili is not null) complete6', 'countif(t0<ti+interval 24 hour) short_icu','countif(cr>15) highcr','countif(plt>1000) highplt','countif(mb<20 or mb>180) extreme_map','countif(hr>200 or hr<25) extreme_hr']
  sums += [f"count({k}_chart)-count({k}) {k}_delay" for k in ['mb','hr','cr','plt']]
  agg(hh,'select '+','.join(sums)+' from ph join co using(s) where '+where)
 save('physio')
if __name__=='__main__':
 def main():begin();buildphys()
 run(main)
