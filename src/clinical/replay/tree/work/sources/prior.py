"""Robustness of pre-index tube-context signals. """
from common import *
def main():
 begin();events()
 q(f"""create temp table ctx as with a as (select s,tx,case when bool_or(isr) and bool_or(isd) then 'tie' when bool_or(isr) then 'R' else 'D' end kind from ob join ix2 using(s) where tt=tx and x>200 and (isr or isd) group by s,tx)
 select a.s,tx,kind,ti,t0,anchor_year_group era,
 case when regexp_matches(first_careunit,'Surgical Intensive Care Unit|Trauma SICU|Cardiac Vascular Intensive Care Unit') and not regexp_matches(first_careunit,'Medical') then 'surgical'
 when first_careunit like 'Medical Intensive Care Unit%' or first_careunit like 'Coronary Care Unit%' then 'medical_ccu' else 'other' end unitgroup
 from a join co using(s) join (select subject_id::bigint pid,anchor_year_group from {src("patients","hosp")}) using(pid)
 join (select stay_id::bigint s,first_careunit from {src('icustays')}) using(s) where kind<>'tie' """)
 q(f"""create temp table prev as select s,ct,wt,tx,val from (select stay_id::bigint s,charttime::timestamp ct,storetime::timestamp wt,trim(lower(value)) val from {src('chartevents')} where itemid in ('224786','224789','224792')) join ctx using(s)
 where ct>=greatest(ti,tx-interval 6 hours) and ct<tx""")
 for tag,flt in [('any','true'),('early',"wt>=ct and wt<tx and ct<tx-interval 1 hour"),('prelogged','wt>=ct and wt<tx')]:
  for group in (["'all'",'era','unitgroup'] if tag!='prelogged' else ["'all'"]):
   agg(tag+group,f"""with a as (select s,bool_or(val='feeding') fe,bool_or(val in ('low cont suction','low intermittent','gravity')) dr from prev where {flt} group by s)
    select {group} as stratum,kind,count(*) n,count(a.s) documented,countif(fe) fed,countif(dr) draining,countif(dr and not fe) draining_alone from ctx left join a using(s) group by 1,2 order by 1,2""")
 write('prior')
if __name__=='__main__':run(main)
