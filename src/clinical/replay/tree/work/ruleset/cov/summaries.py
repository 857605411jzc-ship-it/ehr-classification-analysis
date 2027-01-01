"""Produce only fixed, count-suppressed summaries. No identifiers in any output."""
import json,csv
from covariates import *
def count(c):return '<11' if isinstance(c,int) and 0<c<11 else c
def rows(sql,mask=True):
    r=q(sql)
    fields=[c[0] for c in r.description]
    assert not (set(fields)&{'s','pid','hadm','stay_id','subject_id','t0','ti','horizon'})
    return [{k:count(x) if mask else x for k,x in zip(fields,row)} for row in r.fetchall()]
def audit():
    info={'official_source_hashes':HASHES,'ids':{'medications':MED,'chart':RESP,'procedure':PROC},
          'cohorts':{},'masking':'<11 = counts 1 to 10. Continuous summary statistics are not cell counts.'}
    info['dictionary']=rows(f"""select itemid,label,linksto,category from {src('d_items')}
      where itemid::int in {ids(RESP+PROC+sum(MED.values(),[])+[221712])} order by itemid""")
    cols=q('select * from cov limit 0').description
    flags=[col[0] for col in cols if str(col[1])=='BOOLEAN']
    for label,c in [('start','true'),('24h','horizon>t0+interval 24 hour'),('72h','horizon>t0+interval 72 hour')]:
        q('create or replace temp table cv_x as select cov.* from cov join co using(s) where '+c)
        d={'N':one('select count(*) from cv_x'),'continuous':{},'categorical':{},'evidence':{},'timing':{}}
        for col in ['age','icu_hours','prior_n','prior_365_n','cci','cci_365']:
            y=rows(f'''select count({col}) n,count(*)-count({col}) missing,
              min({col}) minimum,quantile_cont({col},[0.01,0.25,0.5,0.75,0.99]) pct_1_25_50_75_99,
              max({col}) maximum,avg({col}) mean,stddev_samp({col}) sd
              from cv_x''',False)[0]
            for k in ['n','missing']:y[k]=count(y[k])
            d['continuous'][col]=y
        for col in ['sex','era','icu','surg_service','postop_proxy',
              "case when cci is null then 'unavailable' when cci=0 then '0' when cci<=2 then '1-2' else '3+' end"]:
            d['categorical']['cci_band' if col.startswith('case ') else col]=rows(f"select ({col})::varchar category,count(*) n from cv_x group by 1 order by 2 desc,1")
        for f in flags:
            d['evidence'][f]=rows(f"""select countif({f}) present,countif(not {f}) absent_or_undocumented,
                      countif({f} is null) missing from cv_x""")[0]
        for f in ['vent','pressor','sedative','opioid']:
            d['timing'][f]=rows(f"""select countif({f}_24) pre24,countif({f}_obs and not {f}_24) observed_without_evidence,
                   countif(not {f}_obs) source_unobserved,countif({f}_24_chart and not {f}_24) extra_if_late,
                   countif({f}_24 and not {f}_24_chart) lost_if_late,countif({f} and not {f}_24) active_outside_pre24
                   from cv_x""")[0]
        d['checks']=rows("""select countif(icu_hours<0) negative_lead,countif(icu_hours<24) short_24,
                   countif(icu_hours=0) concurrent_entry,countif(icu_hours>168) more_than_week,
                   countif(age>89) old_age_shift,countif(prior_adm and not prior_coded) historical_uncoded,
                   countif(surg_service and postop_proxy) surgical_and_proxy,
                   countif(surg_service and not postop_proxy) surgical_only,
                   countif(not surg_service and postop_proxy) proxy_without_service,
                   countif(vent_proc_24 and device_24) vent_both,
                   countif(vent_proc_24 and not device_24) vent_proc_only,
                   countif(not vent_proc_24 and device_24) vent_device_only,
                   countif(pressor_24 and not pressor_core24) newer_pressor_ids from cv_x""")[0]
        info['cohorts'][label]=d
        print(label,d['N'],d['timing'],flush=True)
    (HERE/'cov_audit.json').write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
