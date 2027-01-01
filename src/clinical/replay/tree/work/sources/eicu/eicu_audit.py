"""eICU-CRD v2.0 feasibility audit. Run with eicu_common.py in the same folder."""
from eicu_common import *
MLFORM='enteral formula volume/bolus amt (ml)'
PRODUCT=r'\b(jevity|osmolite|glucerna|nutren|nepro|pivot|peptamen|vital af|vital high protein|perative|fibersource|novasource|replete|pulmocare|2calhn|2 ?cal hn|twocal|isosource|impact peptide|diabetisource)\b'
TUBE=r'^(enteral )?(tube feed(ing)?s?|tf)(:| amount| intake.*| volume.*| \(ml\))?$'
EXCLUDE=r'flush|water|meds?|drug|irrig|resid|aspir|oral|discard|bolus water|parenteral'
PROKIN=r'metoclop|reglan|erythrom|erythrocin|\be\.?e\.?s\.?\b|eryped|e-mycin|domperid|motilium|cisapride|propulsid|prucalopride|motegrity'
TOPICAL=r'ophth|oph |oph$|ocular|ointment|eye|otic|topical|skin|derm|oint\b|gel\b'
DRUGEN=r'tube feed|enteral (nutrition|formula|feed)|'+PRODUCT
EXPANDED=r'\b(enteral|en|tube feed|tube feeding|tube feeds|tube feedings|tf|tfs|formula|feeds?|feedings?|bolus feeds?)\b|'+PRODUCT
result={'definitions':{'formula_exact':MLFORM,'io_named_en':'Exact formula or selected labelled enteral products or tube-feed volume, positive numeric value under I&O Intake (mL). Excludes oral feeding, flushes, water, drugs and route-only labels. Product set is not exhaustive.',
   'treatment_en':'A treatment path with enteral feeds followed by tube feeding or enteral formula. No oral or unspecified enteral feeds.',
   'drug':'Noncancelled order, drugstartoffset in stay, named agent and no obvious local topical/ocular form. Infusion rows are handled separately. No attribution to indication or proof of administration.',
   'window':'At least one record within 1440 min before or after any discarded-volume observation in the same stay, endpoints included. Descriptive co-recording only.',
   'zero':'A literal 0 mL discarded amount is retained. No imputation for missing discard, discarded amount does not identify aspirated or total residual volume.'},
   'regex':{k:globals()[k] for k in ('RESID','PRODUCT','TUBE','EXCLUDE','PROKIN','TOPICAL','DRUGEN','EXPANDED')}}
def io():
    adults()
    result['adult_denominators']=one('''select count(*) adult_stays,count(distinct pid) patients,count(distinct h) hospitals,
        countif(u>0) eligible_stays,count(distinct pid) filter(where u>0) eligible_patients,count(distinct h) filter(where u>0) eligible_hospitals,
        countif(u<=0) nonpositive_stays,countif(u is null) unknown_stays from adult''')
    print('Scanning intakeOutput',flush=True)
    q(f"""create temp table dic as
      with x as (select coalesce(cellpath,'') p, coalesce(celllabel,'') l,count(*) n
                 from {src('intakeOutput')} group by 1,2),
      y as (select *,lower(trim(l)) ll,lower(p) pp from x)
      select *,l='{DISCARD}' disc, regexp_matches(lower(p||' '||l),'{RESID}') synonym,
         contains(pp,'|intake (ml)|') and ll='{MLFORM}' formula,
         contains(pp,'|intake (ml)|') and not regexp_matches(ll,'{EXCLUDE}') and
             (ll='{MLFORM}' or regexp_matches(ll,'{TUBE}') or (starts_with(ll,'enteral ') and regexp_matches(ll,'{PRODUCT}|^enteral promote$'))) named_en,
         contains(pp,'|intake (ml)|') and regexp_matches(ll,'(tube feed|enteral).*flush') is_flush,
         contains(pp,'|intake (ml)|') and regexp_matches(ll,'^enteral( tube|/gastric tube) intake') is_route,
         contains(pp,'|intake (ml)|generic intake (ml)|') and ll='volume given (ml)' generic,
         contains(pp,'|intake (ml)|') and regexp_matches(pp,'{EXPANDED}') and not regexp_matches(pp,'flush|anticoag|acd formula|irrig') expanded
      from y""")
    result['io_metadata']=one('''select sum(n) source_records,count(*) key_pairs,sum(n) filter(where disc) discard_rows,
        count(distinct p) filter(where disc) distinct_paths, count(distinct l) filter(where disc) distinct_labels,
        sum(n) filter(where disc and contains(pp,'|output (ml)|')) discarded_in_output,
        coalesce(sum(n) filter(where disc and not contains(pp,'|output (ml)|')),0) discarded_outside_output,
        coalesce(sum(n) filter(where synonym and not disc),0) other_synonym_candidates from dic''')
    result['discard_hierarchy']=agg("select p as hierarchy,sum(n) source_records from dic where disc group by p having sum(n)>=11")
    q(f"""create temp table io0 as
        select patientunitstayid::int s, intakeoutputoffset::int t, try_cast(cellvaluenumeric as double) v, l, disc,synonym,formula,named_en,is_flush,is_route,generic,expanded
        from {src('intakeOutput')} x join dic d on coalesce(x.cellpath,'')=d.p and coalesce(x.celllabel,'')=d.l
        where disc or synonym or formula or named_en or is_flush or is_route or generic or expanded""")
    result['source_disc']=one('''select count(*) n_rows,count(distinct s) stays,countif(v=0) zero_rows,countif(v<0) negative,countif(v is null) missing from io0 where disc''')
    q('''create temp table io as select i.* from io0 i join a using(s) where t>=0 and t<u''')
    q('drop table io0')
    q('''create temp table dtime as select s,t,max(v) v,count(*) n from io where disc and isfinite(v) and v>=0 group by s,t''')
    q('''create temp table d as select s,min(t) first_d,max(t) last_d,count(*) n,countif(v=0) z,max(v) vmax,min(t) filter(where v>0) first_pos
        from dtime group by s''')
    result['discard']=one('''select count(*) stays,count(distinct pid) patients,count(distinct h) hospitals,sum(n) times,sum(z) zero_times,
        sum(n-z) positive_times,countif(vmax=0) zero_only_stays,countif(vmax>0) positive_stays,countif(vmax>200) gt200_stays,
        count(distinct pid) filter(where vmax>0) positive_patients,count(distinct pid) filter(where vmax>200) gt200_patients,
        count(distinct h) filter(where vmax>0) positive_hospitals,count(distinct h) filter(where vmax>200) gt200_hospitals,
        countif(n>=2) repeated_stays,countif(last_d-first_d>=1440) spans_24h_stays
        from d join a using(s)''')
    result['discard'].update(one('''select sum(n) as source_rows,countif(n>1) duplicated_times,countif(v>200) gt200_times from dtime'''))
    assert result['discard']['stays']==794 and result['discard']['times']==11334 and result['discard']['zero_times']==10977
    result['synonyms_in_icu']=one('''select count(*) n_rows,count(distinct s) stays,count(distinct pid) patients,
             count(distinct d.s) with_discard from io join a using(s) left join d using(s) where synonym and not disc''')
    result['other_synonym_keys_11plus']=agg('''select l label_key,count(*) n_rows,count(distinct s) stays,count(distinct d.s) with_discard
            from io join a using(s) left join d using(s) where synonym and not disc group by l having count(distinct pid)>=11 order by n_rows desc,l limit 40''')
    result['named_en_in_discard_stays']=agg('''select l label_key,count(*) n_rows,count(distinct s) stays,count(distinct pid) patients
            from io join a using(s) join d using(s) where named_en and v>0 and isfinite(v) group by l having count(distinct pid)>=11 order by n_rows desc,l limit 50''')
    result['broad_en_keys_in_discard_stays']=agg('''select l label_key,count(*) n_rows,count(distinct s) stays,count(distinct pid) patients
            from io join a using(s) join d using(s) where expanded group by l having count(distinct pid)>=11 order by n_rows desc,l limit 50''')
    result['generic_intake_path']=agg('select p as hierarchy,sum(n) source_records from dic where generic group by p having sum(n)>=11')
    q('create temp table events (s int,t int,kind varchar)')
    q('create temp table labels(kind varchar)')
    add_events("io",{'formula_exact':'formula','io_named_en':'named_en','io_flush_only_marker':'is_flush','io_route_only_marker':'is_route',
        'io_generic_volume_given':'generic','io_expanded_screen_not_en':'expanded'},'v>0 and isfinite(v)')
    add_events("io",{'io_generic_volume_any_sign':'generic','io_flush_any_sign':'is_flush','io_named_en_any_sign':'named_en'})
    q('drop table io')
def add_events(table,flags,where='true'):
    for k,f in flags.items():
        q('insert into labels values (?)',[k])
        q(f"insert into events select s,t,'{k}' from {table} where ({where}) and ({f})")
def meds():
    print('Scanning treatment',flush=True)
    q(f"""create temp table tr as
          select x.* from (select patientunitstayid::int s,treatmentoffset::int t,lower(treatmentstring) path from {src('treatment')}) x
          join a using(s) where t>=0 and t<u""")
    def coverage(table,cond='true',suffix=''):
        result[table+suffix+'_coverage']=one(f'''select count(distinct s) stays,count(distinct pid) patients,count(distinct d.s) with_discard,
            count(distinct pid) filter(where d.s is not null) with_discard_patients,count(distinct h) filter(where d.s is not null) with_discard_hospitals
            from {table} join a using(s) left join d using(s) where {cond}''')
    coverage('tr')
    q('create temp table tr_stays as select distinct s from tr')
    q("""create temp table tx as select * from tr where regexp_matches(path,'enteral feeds|prokinetic|metoclop|erythrom|motility|tube feeding|enteral formula|reglan|domperid|cisapride|prucalopride|resid|gastric aspir|grv')""")
    q('drop table tr')
    tube="contains(path,'|enteral feeds|tube feeding')"
    formula="contains(path,'|enteral feeds|enteral formula')"
    pro="contains(path,'|prokinetic agent')"
    add_events('tx',{'treatment_en':tube+' or '+formula,'treatment_tube':tube,'treatment_formula':formula,
          'treatment_prokinetic':pro,'treatment_prokinetic_metoclopramide':pro+" and contains(path,'metoclop')",
          'treatment_prokinetic_erythromycin':pro+" and contains(path,'erythrom')",
          'treatment_antiemetic_metoclopramide':"contains(path,'|antiemetic|metoclop')",
          'treatment_residual_screen':"regexp_matches(path,'resid|gastric aspir|grv')"})
    q('drop table tx')
    for table,clock in [('medication','drugstartoffset'),('infusionDrug','infusionoffset')]:
        print('Scanning',table,flush=True)
        select=",lower(coalesce(routeadmin,'')) route,drugordercancelled='No' active,drughiclseqno code" if table=='medication' else ",'' route,true as active"
        q(f"""create temp table {table} as select x.* from (
           select patientunitstayid::int s,{clock}::int t,lower(trim(drugname)) drug {select} from {src(table)}
           ) x join a using(s) where t>=0 and t<u""")
        coverage(table,'active and nullif(drug,\'\') is not null','_named')
        coverage(table,'active')
        q(f'create temp table {table}_stays as select distinct s from {table} where active')
        if table=='medication':
            result['name_missingness']=one("""select count(*) active_orders, count(*) filter(where nullif(drug,'') is null) missing_name,
                 count(d.s) discard_stay_orders, count(d.s) filter(where nullif(drug,'') is null) discard_stay_missing_name
                 from medication left join d using(s) where active""")
            q("""create temp table inferred_codes as select code from medication
                 where code is not null and nullif(drug,'') is not null group by code
                 having bool_and(regexp_matches(drug,'metoclop|reglan')) and count(distinct s)>=11""")
            result['metoclopramide_sensitivity']='Locally inferred drug codes used only for unnamed orders with an exclusively metoclopramide/Reglan name among all named orders for that code in the time window, from at least 11 stays. Not an external drug codebook.'
            add_events('medication',{'medication_metoclopramide_plus_inferred_code':"""regexp_matches(drug,'metoclop|reglan') or
               (nullif(drug,'') is null and code in (select code from inferred_codes))"""},'active')
        q(f"""create temp table drugs as select distinct drug,regexp_matches(drug,'{PROKIN}') pk,
            regexp_matches(drug,'{DRUGEN}') en,regexp_matches(drug,'{TOPICAL}') topical
            from (select distinct drug from {table} where drug is not null)""")
        q(f"""create temp table tx as select s,t,drug,pk,en,active,topical or regexp_matches(route,'{TOPICAL}') loc
                from {table} join drugs using(drug) where pk or en""")
        q(f'drop table {table}')
        q('drop table drugs')
        add_events('tx',{table+'_pk_name':'pk and not loc',table+'_metoclopramide':"regexp_matches(drug,'metoclop|reglan') and not loc",
            table+'_erythromycin':"regexp_matches(drug,'erythrom|erythrocin|eryped|e-mycin|\\be\\.?e\\.?s\\.?\\b') and not loc",
            table+'_en_name':'en and not loc',table+'_pk_unfiltered_form':'pk'},'active')
        q('drop table tx')
def overlap():
    q('''create temp table ev as select kind,s,count(*) n_evt from events group by 1,2''')
    q('''create temp table near_d as select kind,e.s, bool_or(abs(e.t-dt.t)<=1440) nearby,bool_or(e.t=dt.t) coincident
              from events e join dtime dt using(s) group by 1,2''')
    result['intersections']=agg('''select l.kind,coalesce(sum(e.n_evt),0) n_events,count(e.s) stays,count(distinct a.pid) patients,count(distinct a.h) hospitals,
           count(d.s) discard_stays,count(distinct a.pid) filter(where d.s is not null) discard_patients,
           count(distinct a.h) filter(where d.s is not null) discard_hospitals,
           count(*) filter(where d.vmax>0) positive_discard_stays,count(*) filter(where d.vmax>200) gt200_discard_stays,
           count(*) filter(where k.nearby) within24_stays,count(distinct a.pid) filter(where k.nearby) within24_patients,
           count(*) filter(where k.coincident) same_minute_stays
       from labels l left join ev e on e.kind=l.kind left join a on a.s=e.s left join d on d.s=e.s left join near_d k on k.kind=e.kind and k.s=e.s
       group by 1 order by 1''')
    result['coexistence_not_same_stay']=agg('''with dp as (select distinct pid from a join d using(s)), dh as (select distinct h from a join d using(s))
        select e.kind,count(distinct dp.pid) patients_both_any_stays,count(distinct dh.h) hospitals_both_any_stays
        from ev e join a using(s) left join dp using(pid) left join dh using(h)
        group by 1 order by 1''')
    q("""create temp table indicators as select s,
          bool_or(kind='io_named_en') en,bool_or(kind='io_generic_volume_given') vg,bool_or(kind='io_flush_only_marker') flush,
          bool_or(kind='treatment_en') ten,bool_or(kind='treatment_prokinetic') pro,bool_or(kind='medication_pk_name') med
          from ev group by s""")
    result['combinations']=agg("""select kind,count(*) n_stays,count(distinct pid) patients,count(distinct h) hospitals,
        count(*) filter(where vmax>0) positive_discard_stays
        from (
         select a.*,d.vmax,unnest([
          if(ten and med,'treatment_en_plus_medication_pk',null),
          if(ten and pro,'treatment_en_plus_treatment_prokinetic',null),
          if(pro and med,'treatment_prokinetic_plus_medication_pk',null),
          if(ten and vg,'treatment_en_plus_volume_given',null),
          if(ten and flush,'treatment_en_plus_flush',null),
          if(vg and flush,'volume_given_plus_flush',null)]) kind
         from d join a using(s) join indicators using(s)
        ) where kind is not null group by 1 order by 1""")
def hospitals():
    q("""create temp table sites as
        select row_number() over(order by disc desc,eligible_stays desc,h) rk,* from (
          select a.h,count(*) adult_stays,countif(u>0) eligible_stays,count(distinct pid) filter(where u>0) eligible_patients,
           count(tr_stays.s) treatment_stays,count(medication_stays.s) medication_stays,count(infusionDrug_stays.s) infusion_stays,
           count(*) filter(where en) named_en_stays,count(*) filter(where ten) treatment_en_stays,
           count(d.s) disc,count(distinct pid) filter(where d.s is not null) disc_patients,
           coalesce(sum(d.n),0) disc_times,coalesce(sum(d.z),0) zero_times,count(*) filter(where d.vmax>0) positive_disc,
           count(*) filter(where d.vmax>200) gt200_disc,
           count(d.s) filter(where en) disc_named_en,count(d.s) filter(where ten) disc_treatment_en,
           count(d.s) filter(where med) disc_pk_medication,count(d.s) filter(where flush) disc_flush,count(d.s) filter(where vg) disc_volume_given
          from adult a left join d using(s) left join indicators using(s)
          left join tr_stays using(s) left join medication_stays using(s) left join infusionDrug_stays using(s)
          group by a.h
        )""")
    result['site_distribution']=one('''select count(*) hospitals,countif(disc>0) sites_with_discard,
          countif(disc>=20) with_20_stays,countif(disc>=100) with_100_stays,countif(positive_disc>=20) with_20_positive_stays,
          max(disc) largest_site,max(disc) filter(where rk>1) second_site,sum(disc) filter(where rk<=3) top_three,
          sum(eligible_stays) filter(where disc>0) eligible_stays_reporting_sites, sum(disc) filter(where rk>1) excluding_largest,
          sum(disc_times) filter(where rk>1) times_excluding_largest,sum(zero_times) filter(where rk>1) zeros_excluding_largest,
          sum(positive_disc) filter(where rk>1) positive_excluding_largest,sum(gt200_disc) filter(where rk>1) gt200_excluding_largest,
          sum(disc_pk_medication) filter(where rk>1) medication_pk_excluding_largest,
          sum(treatment_stays) filter(where disc>0) reporting_site_treatment_stays,
          sum(infusion_stays) filter(where disc>0) reporting_site_infusion_stays,
          sum(named_en_stays) filter(where disc>0) reporting_site_named_en_stays
          from sites''')
    assert result['site_distribution']['largest_site']==555 and result['site_distribution']['top_three']==694
    cur=q('select * exclude (h) from sites order by rk')
    cols=[item[0] for item in cur.description]
    out=[]
    for rec in cur.fetchall():
        raw=dict(zip(cols,rec))
        row={k:screen(v) for k,v in raw.items()}
        row['rk']='R'+str(raw['rk']).zfill(3)
        n,z=raw['disc_times'],raw['zero_times']
        if 0<raw['disc_patients']<11:
            for key in cols[cols.index('disc'):]:
                if raw[key]>=11:row[key]='suppressed'
        if 0<n-z<11 and z>=11:row['zero_times']='suppressed'
        row['zero_pct']='' if n==0 else 'suppressed' if not isinstance(row['zero_times'],int) or not isinstance(row['disc_times'],int) else round(100*z/n,2)
        row['disc_pct_eligible']='' if not raw['eligible_stays'] else 'suppressed' if not isinstance(row['eligible_stays'],int) or not isinstance(row['disc'],int) else round(100*raw['disc']/raw['eligible_stays'],3)
        out.append(row)
    with (HERE/'eicu_hospitals.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(out)
    result['site_table']='eicu_hospitals.tsv. Ranks by descending discard stay count then eligible stays. All 208 sites. disc/positive_disc/gt200_disc are stay counts. zero_pct denominator = disc_times. disc_pct_eligible denominator = eligible_stays. Secondary masking on percentages and low-patient-site discard counts. Blank = denominator zero.'
def main():
    io()
    meds()
    overlap()
    hospitals()
    write_json('eicu_audit.json',result)
    print('Aggregate outputs ready.',flush=True)
if __name__=='__main__':guard(main)
