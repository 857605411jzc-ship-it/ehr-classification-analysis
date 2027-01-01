"""In-memory rule checks. Run py -3.13 -B rules.py. Aggregate outputs only."""
import json
import math
import os
import sys
import traceback
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMMON = BASE.parent.parent / 'sources'
sys.dont_write_bytecode = True
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[var] = '1'
sys.path[:0] = [str(COMMON), str(COMMON / 'eicu' / '.deps')]
from common import begin, events, db, src, duckdb
assert duckdb.__version__ == '1.4.4'
assert db.execute("select current_setting('threads')<=2").fetchone()[0]
nco = 10762
results = {}
q = db.execute

def value(sql):
    return q(sql).fetchone()[0]

def agg(sql, maxrows=64):
    cur = q(sql)
    keys = [a[0] for a in cur.description]
    assert not set(keys).intersection({'s','pid','hadm','stay_id','subject_id','hadm_id','t0','tt','ts','te','horizon'})
    out = [dict(zip(keys,x)) for x in cur.fetchall()]
    assert len(out) <= maxrows
    return out

def mask(n):
    if n is None or isinstance(n,str):
        return n
    if 0 < n < 11:
        return '<11'
    if isinstance(n, float):
        return round(n, 6)
    return n

def compact(row, labels):
    return {k:(v if k in labels else mask(v)) for k,v in row.items()}

def save(name, arr):
    results[name] = arr
    print('checked', name, flush=True)

def setup():
    begin()
    events()
    assert q('select count(*),count(distinct s),count(distinct pid) from co').fetchone() == (nco,)*3
    q("""create temporary table win as
         select s,t0,h,least(t0+h*interval 1 hour, horizon) cap
         from co cross join (values (24),(72)) w(h)""")
    q("""create temporary table slots as
         select s,h,j,lo,least(cap,lo+interval 24 hour) hi
         from (select s,t0,h,cap,j,t0+j*interval 24 hour lo
               from win cross join (values(0),(1),(2)) x(j)) z where lo<cap""")
    q("""create temporary table obs as
         select s,tt,k,x,isr,isd,floor(epoch(tt-t0)/86400)::int j from ob where isr or isd""")
    assert value('select count(*) from obs where not isfinite(x) or j not between 0 and 2') == 0

def rules():
    q("""create temporary table occ as
         select s,j,tt,max(x) filter(isr) r,max(x) filter(k=227510) r510,
                max(x) filter(isd) d,min(x) filter(isr) rmin,
                count(*) filter(isr) raw_n,sum(x) filter(isr) raw_sum
         from obs group by s,j,tt""")
    q("""create temporary table daily as
         select s,j,max(r) mx,max(r510) mx510,max(d) d,
                sum(r) sm, sum(r510) sm510, sum(raw_sum) raw_sm, sum(rmin) lower_sm,
                first(r order by tt) filter(r is not null) first_r,
                count(r) nr, count(r510) nr510, count(d) nd,
                coalesce(sum(raw_n),0) nraw, count(*) filter(rmin<>r) conflicts,
                count(*) filter(r>200) hi
         from occ group by s,j""")
    q("""create temporary table rules as
         select w.s, w.h, max(mx) mx, max(mx510) mx510, max(d) d, max(sm) sm,
                max(sm510) sm510, max(raw_sm) raw_sm, max(lower_sm) lower_sm,
                max(first_r) first_r, sum(coalesce(nr,0)) nr, sum(coalesce(nd,0)) nd,
                sum(coalesce(nr510,0)) nr510, sum(coalesce(nraw,0)) nraw, sum(coalesce(conflicts,0)) conflicts,
                1-product(case when nr>0 then (nr-hi)::double/nr else 1.0 end) p
         from win w left join daily a on w.s=a.s and a.j*24<w.h group by w.s,w.h""")
    assert value('select count(*) from rules')==2*nco
    assert value("""select count(*) from rules where
                    (mx is null)<>(nr=0) or (sm is null)<>(nr=0) or
                    (mx510 is null)<>(nr510=0) or (d is null)<>(nd=0) or
                    (first_r is null)<>(nr=0) or p<0 or p>1 or
                    (p>0)<>coalesce(mx>200,false) or nr>nraw or
                    mx>sm or first_r>mx or mx510>mx or sm>raw_sm or lower_sm>sm""")==0
    audit=agg("""select h,count(*) n,count(mx) r_measured,count(*)-count(mx) r_missing,
               count(mx510) r510_measured,count(*)-count(mx510) r510_missing,
               count(d) d_measured,count(*)-count(d) d_missing,
               count(*) filter(mx is not null and d is not null) both_measured,
               count(*) filter(mx is null and d is null) neither_measured,
               sum(nraw)::bigint raw_r_rows,sum(nr)::bigint r_distinct_times,
               count(*) filter(nraw>nr) r_multirow_at_same_time,
               count(*) filter(conflicts>0) r_conflicting_at_same_time,
               count(*) filter((sm>=300)<>(raw_sm>=300)) r_raw_changes_ge300,
               count(*) filter((sm>300)<>(raw_sm>300)) r_raw_changes_gt300,
               count(*) filter((sm>=300)<>(lower_sm>=300)) r_min_changes_ge300,
               count(*) filter((sm>300)<>(lower_sm>300)) r_min_changes_gt300
               from rules group by h order by h""")
    save('audit',[compact(r,{'h'}) for r in audit])
    specs={'R': 'mx>200', 'R510': 'mx510>200', 'D':'d>200',
           'first': 'first_r>200', 'R510_day_ge300':'sm510>=300','R510_day_gt300':'sm510>300'}
    for stat,col in [('single','mx'), ('day','sm')]:
        for k in [200,300]:
            for op,t in [('>','gt'),('>=','ge')]:
                if col=='mx' and op=='>' and k==200:
                    continue
                specs[f'{stat}_{t}{k}']=f'{col}{op}{k}'
    comparisons = [('R',k) for k in specs if k!='R'] + [
        ('single_ge200','day_ge200'),('single_gt300','day_gt300'),
        ('single_ge300','day_ge300'),('day_gt200','day_ge200'),('day_gt300','day_ge300'),
        ('single_gt300','single_ge300'),('day_gt200','day_gt300'),('day_ge200','day_ge300'),
        ('single_ge200','single_ge300'),('R510_day_ge300','day_ge300'),('R510_day_gt300','day_gt300')]
    pairs=[]
    for base, alt in comparisons:
        rows=agg(f"""with pair as (select h,({specs[base]}) a, ({specs[alt]}) b from rules)
             select h,count(*) n,count(a) a_measured,count(b) b_measured,
                    count(*) filter(a is not null and b is not null) measured_both,
                    count(*) filter(a) a_pos, count(*) filter(b) b_pos,
                    count(*) filter(a and b) ab, count(*) filter(a or b) either,
                    count(*) filter(a and not coalesce(b,false)) a_only,
                    count(*) filter(b and not coalesce(a,false)) b_only,
                    count(*) filter(a is not null and b is not null and a<>b) discord_both_measured
               from pair group by h order by h""")
        for row in rows:
            u = row['either']
            change = u-row['ab']
            assert change==row['a_only']+row['b_only'] and u==row['a_pos']+row['b_pos']-row['ab']
            row['different'] = change
            if any(0 < row[key] < 11 for key in ('a_only','b_only','ab','either','different')):
                info={'h':row['h'],'suppressed':'<11'}
            else:
                info=compact(row,{'h'})
                info.update(jaccard=round(row['ab']/u,7), one_minus_j=round(change/u,7),
                            change_per_n=round(change/nco,7),
                            dice=round(2*row['ab']/(u+row['ab']),7))
            pairs.append(dict(a=base,b=alt,**info))
    save('comparisons',pairs)
    window_shift=[]
    for k in ['R','R510','D','first','day_ge300','day_gt300']:
        t=agg(f"""with b as (select s,h,({specs[k]}) signal from rules),
                   z as (select s,bool_or(signal) filter(h=24) early,
                             bool_or(signal) filter(h=72) late from b group by s)
                   select count(early) measured24, count(late) measured72,
                         count(*) filter(early) n24, count(*) filter(late) n72,
                         count(*) filter(early and late) ab, count(*) filter(early or late) either,
                         count(*) filter(early is null and late) new_without_early_measure,
                         count(*) filter(early=false and late) new_with_early_measure
                   from z""")[0]
        assert t['ab']==t['n24'] and t['either']==t['n72']
        t['different']=t['n72']-t['n24']
        assert t['different']==t['new_with_early_measure']+t['new_without_early_measure']
        if any(0<v<11 for v in t.values()):
            window_shift.append({'rule':k,'suppressed':'<11'})
        else:
            window_shift.append({'rule':k,**t,'one_minus_j':round(t['different']/t['either'],7)})
    save('nested_windows',window_shift)
    thinning=agg("""select h,count(mx) measured,count(*) filter(mx>200) positive,
                     count(*) filter(first_r>200) first_positive,
                     sum(p) expected_positive,sum(p*(1-p)) variance
                     from rules group by h order by h""")
    for r in thinning:
        pos, expected = r['positive'],r['expected_positive']
        assert pos>=expected>=11 and pos-expected>=11
        sd=math.sqrt(r.pop('variance'))
        r.update(expected_intersection=expected,union=pos,expected_lost=pos-expected,
                 expected_jaccard=expected/pos, expected_one_minus_j=1-expected/pos,
                 expected_change_per_n=(pos-expected)/nco,randomization_sd=sd)
    save('thinning',[{k:round(v,7) for k,v in r.items()} for r in thinning])

def zeros():
    q(f"""create temporary table all_days as
          with x as (
             select stay_id::bigint s,charttime::timestamp tt,itemid::int k,
                    try_cast(value as double) x,valueuom u from {src('outputevents')}
          ), y as (
             select o.s,w.j,o.k,o.x,o.u,(o.k in (227510,227511)) as is_target
             from x o join slots w on w.s=o.s and w.h=72 and o.tt>=w.lo and o.tt<w.hi
          )
          select s,j,count(*) n_out, count(*) filter(is_target) n_target,
                 count(*) filter(is_target and u='mL' and x>=0) n_usable,
                 sum(case when is_target then x else 0 end) sql_sum,
                 sum(case when is_target and u='mL' and x>=0 then x end) usable_sum
          from y group by s,j""")
    assert value("""select count(*) from all_days o full join daily a using(s,j)
                    where coalesce(o.n_usable,0)<>coalesce(a.nraw,0)
                    or abs(coalesce(o.usable_sum,0)-coalesce(a.raw_sm,0))>1e-6""")==0
    q("""create temporary table zero_slots as
         select j,h,s,coalesce(n_out,0) n_out,coalesce(n_target,0) n_target,
                coalesce(n_usable,0) n_usable,sql_sum, usable_sum
         from slots left join all_days using(s,j)""")
    q("""create temporary table zero_people as
         select h,s,sum(n_out) n_out,sum(n_target) n_target,sum(n_usable) n_usable,
                max(sql_sum) sql_sum, max(usable_sum) usable_sum,
                count(*) filter(n_out>0 and n_target=0) pseudo_days
         from zero_slots group by h,s""")
    zero_rows = []
    for source,groups,unit in [('zero_slots','h,j','day_index'),('zero_slots','h','person_days'),
                               ('zero_people','h','persons')]:
        extra=', count(*) filter(pseudo_days>0) any_pseudo_day' if unit=='persons' else ''
        rows=agg(f"""select {groups},count(*) eligible,
                    count(*) filter(n_out>0) with_output,
                    count(*) filter(n_out=0) without_output,
                    count(*) filter(n_target>0) has_target,
                    count(*) filter(n_target>0 and n_usable=0) nonusable_target_only,
                    count(*) filter(n_usable>0) usable_target,
                    count(*) filter(n_out>0 and sql_sum=0) zero_with_output,
                    count(*) filter(n_out>0 and n_target=0 and sql_sum=0) pseudo,
                    count(*) filter(n_target>0 and sql_sum=0) target_zero,
                    count(*) filter(n_usable>0 and usable_sum=0) usable_target_zero,
                    count(*) filter(n_out>0 and sql_sum is null) null_despite_output,
                    count(*) filter(coalesce(sql_sum,0)=0) zero_outer,
                    count(*) filter(n_target=0 and coalesce(sql_sum,0)=0) pseudo_outer,
                    count(*) filter(sql_sum>=300) raw_ge300, count(*) filter(sql_sum>300) raw_gt300,
                    count(*) filter(usable_sum>=300) usable_raw_ge300, count(*) filter(usable_sum>300) usable_raw_gt300
                    {extra} from {source} group by {groups} order by {groups}""")
        for r in rows:
            assert r['with_output']+r['without_output']==r['eligible']
            assert r['pseudo']+r['has_target']==r['with_output']
            assert r['pseudo']+r['target_zero']==r['zero_with_output']
            assert r['pseudo_outer']==r['pseudo']+r['without_output']
            if unit=='persons':
                idx=0 if r['h']==24 else 1
                assert r['eligible']==nco and r['usable_target']==results['audit'][idx]['r_measured']
            summary=compact(r,{'h','j'})
            for num,den in [('pseudo','zero_with_output'),('pseudo','with_output'),('pseudo','eligible'),
                            ('pseudo_outer','zero_outer'),('pseudo_outer','eligible')]:
                summary[num+'_per_'+den]=round(r[num]/r[den],7) if min(r[num],r[den]-r[num])>=11 else None
            zero_rows.append({'unit':unit,**summary})
    save('else_zero',zero_rows)

def intervals():
    q("""create temporary table seg as
         select f.s, greatest(f.ts,w.t0) lo,least(f.te,w.cap) hi,f.good
         from ff f join win w on w.s=f.s and w.h=72
         where f.core and f.te>f.ts and f.ts<w.cap and f.te>w.t0""")
    assert value('select count(*) from seg where lo>=hi') == 0
    coverage=[]
    for label,cond in [('rate_confirmed','good'),('all_positive_duration','true')]:
        q(f"""create or replace temp table cov as
             with ext as (
                 select s,lo,hi, max(hi) over(partition by s order by lo,hi
                    rows between unbounded preceding and 1 preceding) prev_hi
                 from seg where {cond}
             ), hrs as (
                 select s,sum(greatest(0,epoch(hi-greatest(lo,coalesce(prev_hi,lo)))))/3600 dur,
                        sum(epoch(hi-lo))/3600 naive,
                        count(*) nseg, count(*) filter(prev_hi is null or lo>prev_hi) islands
                 from ext group by s
             ) select s,coalesce(dur,0) hrs, coalesce(naive,0) naive,coalesce(islands,0) islands,
                      coalesce(nseg,0) nseg,epoch(cap-t0)/3600 observed
               from win left join hrs using(s) where h=72""")
        assert value(f"""with endpoints as (
              select s,lo t,1 delta from seg where {cond}
              union all select s,hi t,-1 delta from seg where {cond}
            ), e as (select s,t,sum(delta) di from endpoints group by s,t),
            bands as (select s,t,lead(t) over(partition by s order by t) t2,
                        sum(di) over(partition by s order by t) active from e),
            expected as (select s,sum(epoch(t2-t)) filter(active>0)/3600 h from bands group by s)
            select count(*) from cov left join expected using(s)
            where abs(coalesce(h,0)-hrs)>1e-7 or hrs<0 or hrs>observed+1e-7 or hrs>naive+1e-7
            or observed<=0 or observed>72""")==0
        r=agg("""select count(*) n, count(*) filter(hrs=0) no_intervals,
              count(*) filter(hrs>0) with_intervals, count(*) filter(hrs>=6) ge6,
              count(*) filter(hrs>=12) ge12, count(*) filter(hrs>=24) ge24,
              count(*) filter(hrs>=48) ge48, count(*) filter(hrs>=60) ge60,
              count(*) filter(hrs>=72) ge72,
              count(*) filter(naive>hrs+1e-7) as overlap,
              count(*) filter(islands>1) multiple_islands, sum(nseg)::bigint segments,
              sum(hrs) total_covered_hrs,sum(naive-hrs) overlap_hrs,
              quantile_cont(hrs,0.25) q25_hrs,median(hrs) median_hrs,quantile_cont(hrs,0.75) q75_hrs,
              quantile_cont(hrs/observed,0.25) q25_share, median(hrs/observed) median_share,
              quantile_cont(hrs/observed,0.75) q75_share,
              count(*) filter(hrs>=observed*0.5) half_observed,
              count(*) filter(hrs>=observed*0.8) eighty_pct_observed
              from cov""")[0]
        assert r['n']==nco and r['no_intervals']+r['with_intervals']==nco
        if 0<r['no_intervals']<11:
            r['with_intervals']='>99%'
        if label=='rate_confirmed':
            coverage.append({'definition':label, **{k:(round(v,6) if isinstance(v,float) else mask(v))
                                                       for k,v in r.items()}})
        else:
            assert r['total_covered_hrs']>=coverage[0]['total_covered_hrs']-1e-6
            coverage.append({'definition':label, **{k:round(r[k],2) for k in ('q25_hrs','median_hrs','q75_hrs')}})
    save('coverage',coverage)

def main():
    setup()
    rules()
    zeros()
    intervals()
    db.close()
    (BASE/'aggregates.json').write_text(json.dumps(results,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

if __name__=='__main__':
    try:
        main()
    except BaseException as e:
        print(type(e).__name__,[(Path(x.filename).name,x.lineno) for x in traceback.extract_tb(e.__traceback__)])
        if isinstance(e,(duckdb.BinderException, duckdb.ParserException,duckdb.CatalogException)):
            print(str(e)[:450])
        sys.exit(1)
