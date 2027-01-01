"""Run after the blinded cohort, state and both baseline pipelines. No endpoint linkage."""
import os,sys,hashlib,json,math,csv,traceback
from pathlib import Path
H=Path(__file__).resolve().parent
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.path.insert(0,str(H.parent.parent/'ruleset/.modules'))
import numpy as np,scipy
import design_sql as a,design_python as b
from stream_large import P,guard
info={'validation':{},'sets':{},'diagnostics':{},'landmarks':{},
      'environment':dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__),
      'tolerance':1e-8,'member_digest':'ascending integer pid, one ASCII decimal token per line, LF incl final line, no header',
      'comparison_digest':'matrix rows sorted by integer pid unless a summary. Keys include filtered pid array separately. ASCII fixed 8 places for floats, NA token, CSV LF. Numeric comparisons use unrounded data.'}
report=info['validation']
def mask(n):return '<11' if 0<n<11 else int(n)
def digest(ids):
    return hashlib.sha256(''.join(str(int(i))+'\n' for i in ids).encode('ascii')).hexdigest()
def files(phase):
    paths=[P/(phase+'_'+tag+'.csv') for tag in ('sql','py')]
    def read(path):
        with path.open('r',encoding='utf-8-sig',newline='')as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==10762 and [int(r['pid']) for r in rows]==sorted(set(int(r['pid'])for r in rows))
        return rows
    x,y=map(read,paths)
    assert set(x[0])==set(y[0])
    names=list(x[0])
    continuous={'mb','hr','cr','plt','mb_nn','hr_nn','cr_nn','plt_nn','icu_hours'}
    cols={}
    for k in names:
        exact=0;failed=0;gap=0
        for r,s in zip(x,y):
            if r[k]==s[k]:continue
            exact+=1
            if k not in continuous or not r[k] or not s[k]:failed+=1
            else:
                dist=abs(float(r[k])-float(s[k]))
                if dist>1e-8 or not math.isfinite(dist):failed+=1
                gap=max(gap,dist)
        cols[k]={'string_difference':mask(exact),'failed':mask(failed),'max_abs':gap}
    def canonical(rows):
        h=hashlib.sha256()
        for row in rows:
            ln=[format(float(row[k]),'.8f') if k in continuous and row[k] else row[k] for k in names]
            h.update((json.dumps(ln,separators=(',',':'))+'\n').encode('utf8'))
        return h.hexdigest()
    n=sum(v['failed']!=0 for v in cols.values())
    print(phase,'failing columns',[k for k in cols if cols[k]['failed']!=0],flush=True)
    report[phase]={'n':len(x),'width':len(names),'columns':cols,'failed_columns':n,
        'source_sha256':[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths],
        'canonical_sha256':[canonical(x),canonical(y)]}
    assert n==0
def compare(title,A,B,exact=False):
    x=np.asarray(A);y=np.asarray(B)
    assert x.shape==y.shape
    vals=~np.isnan(x)&~np.isnan(y)
    assert np.array_equal(np.isnan(x),np.isnan(y))
    gap=np.abs(x[vals].astype(float)-y[vals].astype(float))
    n=int(np.sum(gap>(0 if exact else 1e-8)))
    def sha(arr):
        h=hashlib.sha256()
        for row in arr.reshape(arr.shape[0],-1):
            tokens=['NA' if np.isnan(t) else str(int(t)) if exact else f'{float(t):.8f}' for t in row]
            h.update((','.join(tokens)+'\n').encode('ascii'))
        return h.hexdigest()
    report[title]=dict(n=len(x),width=x.size//len(x),failed_elements=mask(n),
                        max_abs=float(np.max(gap,initial=0)),canonical_sha256=[sha(x),sha(y)])
    if n:print('Above tolerance',title,mask(n),float(np.max(gap)),flush=True)
    assert n==0
def diagnostics(data):
    for h in ['start','24','72']:
        group=[row for pid,row in data if h=='start' or row['land'+h]=='1']
        def ct(test):return mask(sum(bool(test(r))for r in group))
        def eq(k,v='1'):return ct(lambda r:r[k]==v)
        def ne(k,v):return ct(lambda r:r[k] and r[k]!=r[v])
        d=dict(n=len(group),entry_no_transfer=eq('on_entry','0'),entry_multiple=ct(lambda r:int(r['on_entry'])>1),
            entry_raw_discordance=ne('from_unit','icu'),entry_class_discordance=ne('from_u5','u5'),
            entry_tied=ct(lambda r:int(r['entry_latest_n'])>1),entry_conflicts=eq('entry_conflict'),
            pre_tied=ct(lambda r:int(r['pre_latest_n'])>1),pre_conflicts=eq('pre_conflict'),
            entry_unusable=eq('from_unit',''),pre_unusable=eq('pre_unit',''),
            unit_groups={k:[eq(k,str(i)) for i in range(1,6)] for k in ['u5','from_u5','pre_u5']},
            missing_exact_entry=eq('exact_entry','0'),prior_without_active_transfer=eq('at_start','0'),
            no_matching_first_before_start=eq('first_seen','0'),no_matching_first_class_before_start=eq('first_class_seen','0'),
            current_not_entry=eq('start_matches_entry','0'),same_ward_but_discordant=ct(lambda r:r['any_change']=='0' and r['from_unit']!=r['icu']),
            prior_multiple=ct(lambda r:int(r['at_start'])>1),prior_raw_discordance=ne('pre_unit','icu'),
            prior_class_discordance=ne('pre_u5','u5'),any_unit_change=eq('any_change'),any_class_change=eq('any_class_change'),
            last_visible_discordance=ne('last_seen','icu'),surgical_services=eq('surg_service'),pacu=eq('pacu'),
            had_previous_admissions=ct(lambda r:int(r['hist_n'])>0),prior_coded=ct(lambda r:bool(r['cci'])),
            prior_365_coded=ct(lambda r:bool(r['cci365'])),history_class=[eq('histcat',str(k)) for k in range(4)],
            complete_physiology=ct(lambda r:all(r[k]for k in ('mb','hr','cr','plt'))))
        for suffix in ['','_nn']:
            for var,components in dict(vent=['invasive','device'],vent_obs=['vent_src','device_obs'],
                              postop=['pacu','operated','received'],pressor=['pressor'],sedative=['sedative'],
                              opioid=['opioid'],med_obs=['med_src']).items():
                d[var+suffix]=ct(lambda r:any(r[f if f=='pacu' else f+suffix]=='1' for f in components))
        for var in ['mb','hr','cr','plt']:
            vals=[float(r[var]) for r in group if r[var]]
            d[var]=dict(missing=mask(len(group)-len(vals)),minimum=min(vals),maximum=max(vals),p1=b.q7(vals,.01),
                   p99=b.q7(vals,.99),median=b.q7(vals,.50),negative_delay_exclusion_changes=ct(lambda r:r[var]!=r[var+'_nn']))
        info['diagnostics'][h]=d
        print('diagnostics',h,'ward change',d['any_unit_change'],d['prior_raw_discordance'],d['prior_class_discordance'],flush=True)
    rows=[r for i,r in data if r['land72']=='1']
    r=np.array([int(z['r72'])for z in rows]);d=np.array([int(z['d72'])for z in rows])
    both=int(np.sum((r==2)&(d==2)));none=int(np.sum((r<2)&(d<2)));absent=int(np.sum((r==0)&(d==0)))
    info['classification72']=dict(total=len(rows),both_high=both,r_only=int(np.sum((r==2)&(d<2))),
        d_only=int(np.sum((d==2)&(r<2))),neither_high=none,no_record_either=absent,neither_high_observed=none-absent)
    assert both+none+info['classification72']['r_only']+info['classification72']['d_only']==len(rows)
previous={}
def verify_support(key,design_a,design_b,indices):
    print('Checking support',key,flush=True)
    a1=a.support(design_a,indices); b1=b.support(design_b,indices)
    compare(key+'_prob',a1['p'],b1['p'])
    compare(key+'_q',a1['low'],b1['low'])
    z={'optimizer_iterations_sql_python':[a1['iterations'],b1['iterations']],'N':len(a1['low']),'thresholds':{}}
    for cut in [.05,.10,.20]:
        sa,sb=a1['stats'][cut],b1['stats'][cut]
        assert sa['n']==sb['n'] and sa['counts']==sb['counts']
        compare(key+str(cut)+'_membership',(a1['low']>=cut).astype(int),(b1['low']>=cut).astype(int),True)
        ia=design_a['pid'][a1['low']>=cut];ib=design_b['pid'][b1['low']>=cut]
        assert np.array_equal(ia,ib)
        if key.startswith('transfer_'):
            base=previous[key[9:],cut]
            sa.update(previous_only=mask(len(base-set(ia))),transfer_only=mask(len(set(ia)-base)),
                      concordant_present=len(base&set(ia)))
        else:previous[key,cut]=set(ia)
        hashes=[digest(ia),digest(ib)]
        q=a1['low']
        sa.update(sha256=hashes,threshold_equal=mask(int(np.sum(q==cut))),
                 min_distance=float(np.min(np.abs(q-cut))),
                 local_below_001=mask(int(np.sum((q>=cut-.01)&(q<cut)))),
                 local_above_001=mask(int(np.sum((q>=cut)&(q<cut+.01)))),
                 retention=sa['n']/len(q),
                 screen_pass=sa['n']/len(q)>=.70 and min(sa['ess'])>=100 and max(sa['max_share'])<=.05)
        for k in ['ess','max_share']:
            sa[k+'_python']=sb[k]
            sa[k+'_maxdiff']=max(abs(u-v)for u,v in zip(sa[k],sb[k]))
            assert sa[k+'_maxdiff']<=1e-8
        z['thresholds'][str(cut)]=sa
        print(key,cut,sa['n'],'max_diff_ess',sa['ess_maxdiff'],flush=True)
    info['sets'][key]=z
def design_checks(data,ward):
    a.prepare_data(ward)
    prefix='' if ward=='u5' else 'transfer_'
    for h in [72,24]:
        aa=a.design(h);bb=b.design(data,h,ward)
        for f in ['pid','y','med','bounds','cuts','knots','Z','X','base']:
            compare(prefix+str(h)+'_'+f,aa[f],bb[f],f in ('pid','y'))
        assert aa['X'].shape[1]==36 and aa['base'].shape[1]==27
        cols=[2,3] if h==72 else [0,1]
        for j,src in zip(cols,['R','D']):
            sets=[]
            for t in (aa,bb):
                sets.append(np.column_stack((np.ones(len(t['pid'])),t['base'],t['y'][:,j]==0,t['y'][:,j]==2)))
            compare(prefix+str(h)+'_'+src+'_design_preMI',*sets)
        info['landmarks'][prefix+str(h)]=dict(n=len(aa['pid']),knots=aa['knots'].tolist(),medians=aa['med'].tolist(),
          support_rank=int(np.linalg.matrix_rank(aa['X'])),base_slopes=27,missing_expected=True,
          max_winsor_discrepancy=report[prefix+str(h)+'_cuts']['max_abs'])
        verify_support(prefix+str(h),aa,bb,cols)
        if h==72:
            verify_support(prefix+'24_in_72',aa,bb,[0,1])
            verify_support(prefix+'intersection',aa,bb,[0,1,2,3])
def main():
    for part in ['profile','therapy','process','chart','labs']:files(part)
    data=b.source_rows()
    diagnostics(data)
    for ward in ('u5','pre_u5'):design_checks(data,ward)
    (H/'baseline.json').write_text(json.dumps(info,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    with (H/'checks.tsv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['block','rows','columns','failed','max_absolute_difference','canonical_sha256_sql','canonical_sha256_python'])
        for k,v in report.items():
            worst=v['max_abs'] if 'max_abs' in v else max(x['max_abs']for x in v['columns'].values())
            w.writerow([k,v['n'],v['width'],v.get('failed_elements',v.get('failed_columns')),worst,*v['canonical_sha256']])
    print('PASS',flush=True)
if __name__=='__main__':guard(main)
