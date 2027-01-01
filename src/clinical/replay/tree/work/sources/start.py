"""Exit margins only. No chart, residual, drainage, other I/O or mappings linked."""
from common import *
def main():
 begin()
 agg('flow',"""select count(*) n_stays,count(distinct pid) people
 from pop""")
 agg('feed_flow',"""select count(*) positive_segments,countif(core) core_pos,count(distinct s) any_stays,
 count(distinct case when core then s end) core_stays,count(distinct case when core then pid end) core_people,
 count(distinct case when core and ts<ti then s end) pre_start_all_stays,count(distinct case when core and ts<ti and te>ti then s end) crossing_all,
 count(distinct case when ts>=ti and ts<horizon then s end) wide_started_stays
 from ff""")
 agg('candidate',"""select count(*) all_rows,countif(core) core_rows,countif(core and v>0 and amountuom in ('mL','L') and st!='Rewritten') eligible_rows,
 countif(core and st='Rewritten') removed from inputs""")
 agg('rates',"""select ru,st,count(*) n from ff where core group by ru,st order by n desc""")
 agg('co_flow',"""select count(*) n,countif(seq=1) first_icu,countif(tout>=ti+interval 168 hours) raw168,
 countif(seq=1 and tout>=ti+interval 168 hours) first168,countif(seq=1 and tout>=ti+interval 168 hours and t0<=ti+interval 168 hours) orig_criteria,
 countif(tout>=t0+interval 168 hours) fromfeed168,countif(t0>ti+interval 168 hours) startlate,
 countif(t0=ti) boundary,countif(t0<ti+interval 1 hour) firsthour,countif(t0<ti+interval 6 hour) first6,
 countif(horizon>=t0+interval 24 hours) avail24,countif(horizon>=t0+interval 72 hours) avail72,
 median(epoch(t0-ti)/3600) t0_median_hours,quantile_cont(epoch(t0-ti)/3600,[.25,.75]) iq from co""")
 agg('wide',"""select count(*) n,countif(tout>=ti+interval 168 hour) raw168,
 countif(seq=1 and tout>=ti+interval 168 hour and t0<=ti+interval 168 hour) orig,
 countif(seq=1 and horizon>=t0+interval 24 hour) ext24 from broad""")
 agg('init',"""with z as (
 select c.s,countif(f.ts=c.t0) initial,countif(f.ts=c.t0 and f.good) good0,
 countif(f.ts<c.ti and f.te>c.ti) xcross, countif(f.ts<c.ti) pre,
 countif(f.ts=c.t0 and f.good and abs(f.rr*epoch(te-ts)/3600-f.v)<=greatest(1.0,0.1*f.v)) concord,
 countif(f.ts=c.t0 and f.good and (f.te-f.ts)>=interval 1 hour) dur,
 countif(f.ts=c.t0 and f.cont=1) contflag, countif(f.ts=c.t0 and f.st='Bolus') bol0,
 countif(f.ts=c.t0 and f.ilog>c.t0) late_record,
 countif(f.ts=c.t0 and f.lid is null) nolink from co c join ff f on f.s=c.s and f.core group by c.s)
 select count(*) n,countif(initial>1) multi_init,countif(good0=0) no_rate,countif(good0=1 and initial=1) singlerate,countif(concord=1 and initial=1) rate_match,countif(dur>0) durable,
 countif(xcross>0) xcross,countif(pre>0) hasprior,countif(contflag>0) nextdept,countif(bol0>0) bolus,countif(late_record>0) late1,countif(nolink>0) no_link from z""")
 agg('prior_other_stay',"""select count(distinct c.s) earlier_visible from co c join ff f on c.pid=f.pid and f.ts<c.t0 and f.s<>c.s and f.core""")
 agg('exit_margins',f"""with timing as (select t0,horizon,case when deathtime::timestamp=horizon and deathtime::timestamp>=t0 then 'd' else 'o' end typ
 from co join (select hadm_id::bigint hadm,deathtime from {src('admissions','hosp')}) using(hadm))
 select count(*) n,countif(typ='d' and horizon<t0+interval 24 hours) death_first24,
 countif(typ='o' and horizon<t0+interval 24 hours) other_exit24,
 countif(horizon<t0+interval 24 hours) end24,countif(horizon<t0+interval 72 hours) end72 from timing""")
 write('start')
if __name__=='__main__':run(main)
