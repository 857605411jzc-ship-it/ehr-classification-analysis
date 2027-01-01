"""Strict per-row reconciliation with suppression. Writes aggregate products here only."""
from spec import *
from collections import Counter
from itertools import zip_longest
from decimal import Decimal
from math import lgamma,log,exp,log1p,fsum

NAMES=['cohort','broad','process','states','daily','gi','context','pure','anchors','coverage','extra']
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def mask(n):return '<11' if isinstance(n,int) and 0<n<11 else n
def compare(key):
    paths=[TMP/(key+'_'+s+'.csv') for s in ('sql','py')]
    n=0;delta=Counter();ndiff=0;continuous=Decimal(0)
    with paths[0].open(newline='') as a,paths[1].open(newline='') as b:
        x,y=csv.reader(a),csv.reader(b)
        cols=next(x)
        assert cols==next(y)
        digests={field:hashlib.sha256()for field in cols}
        for left,right in zip_longest(x,y):
            n+=1
            if not left or not right:
                ndiff+=1; delta['missing_row']+=1;continue
            assert len(left)==len(right)==len(cols)
            if left!=right:
                ndiff+=1
                for k,l,r in zip(cols,left,right):
                    if l!=r:
                        delta[k]+=1
                        if k in ('sum_r','raw_sum','first_r','valid_seconds','relaxed_seconds') and l and r:
                            continuous=max(continuous,abs(Decimal(l)-Decimal(r)))
            for k,v in zip(cols,left):
                if k not in ('pid','hadm','s','ti','t0','horizon'):
                    digests[k].update((v+'\n').encode())
    return dict(rows=n,columns=len(cols),cells=n*len(cols),different_rows=mask(ndiff),
                differences={k:mask(v) for k,v in delta.items()},max_abs_diff=str(continuous),
                sql_sha256=sha(paths[0]),py_sha256=sha(paths[1]),
                grouped_field_sha256={k:f.hexdigest() for k,f in digests.items() if k not in ('pid','hadm','s','ti','t0','horizon')})

def read(name):
    with (TMP/(name+'_sql.csv')).open() as f:
        yield from csv.DictReader(f)

def lower_cp(k,n):
    if not k:return 0.
    lo,hi=0.,1.
    terms=[(x,lgamma(n+1)-lgamma(x+1)-lgamma(n-x+1)) for x in range(k,n+1)]
    for i in range(65):
        p=(lo+hi)/2
        tail=fsum(exp(y+x*log(p)+(n-x)*log1p(-p)) for x,y in terms)
        if tail<.025:lo=p
        else:hi=p
    return (lo+hi)/2

def sql_bounds():
    db=database()
    q=db.execute
    source=lambda name:f"read_csv_auto('{(TMP/(name+'_sql.csv')).as_posix()}')"
    q(f"""create temp table a as select c.hrs, coalesce(s.fr=s.fh,false) is_r,
      count(*) n,sum(c.drain) d,countif(c.observed=0) m
      from {source('context')} c join {source('states')} s using(pid,hrs)
      where c.anchor is not null and s.tie=0 and s.clock=0 group by c.hrs,is_r""")
    rows=q("""select d.hrs,d.d/d.n-(r.d+r.m)/r.n low_,
       (d.d+d.m)/d.n-r.d/r.n high_,d.d::integer,d.n,(r.n-r.d-r.m)::integer,r.n
       from a d join a r using(hrs) where r.is_r and not d.is_r""").fetchall()
    def endpoint(n,k):
        if k==0:return 0.
        q(f"""create or replace temp table binom as select i,{n}-i ii,
              lgamma({n+1}::double)-lgamma(i+1.)-lgamma({n}-i+1.) lp from range({k}) a(i)""")
        lo,hi=0.,1.
        for j in range(48):
            p=(lo+hi)*.5
            tail=q(f"select fsum(exp(lp+i*ln({p}::double)+ii*ln(1.-{p}::double))) from binom").fetchone()[0]
            if tail<.975:hi=p
            else:lo=p
        return (lo+hi)*.5
    return {str(h):(l,u,endpoint(n,k)+endpoint(m,j)-1) for h,l,u,k,n,j,m in rows}

def checks():
    cfile=PREV/'outputevents_to_loinc.csv'
    assert sha(cfile)=='e46a7b0e1ef4debcbd283d0c0fa8a698e761b36bd710eb69be3f1a1eed7ec103'
    with cfile.open(encoding='utf8') as f:
        citems={int(z['itemid (omop_source_code)'])for z in csv.DictReader(f)if z['omop_vocabulary_id']=='LOINC'
           and z['omop_concept_code']=='9149-6' and z['omop_concept_id']=='3023454'}
    assert citems==set(range(226569,226577))|{226630}
    independent_bounds=sql_bounds()
    proc=list(read('process'))
    a={z['pid']:z for z in proc}
    assert len(a)==len(proc)==10762
    result={}
    for h in ('24','72'):
        result['land'+h]={k:mask(sum(int(x[k+h])for x in proc)) for k in ['eq','land']}
    clock={(x['pid'],x['hrs']):x for x in read('states') if x['clock']=='0'}
    for x in read('states'):
        assert x['stable']=='1'
        if x['clock']=='1':
            for k in ('r','d','c'):assert x[k]==a[x['pid']][k+x['hrs']]
        assert int(x['d'])<=int(x['c'])
    g=defaultdict(Counter)
    for x in read('context'):
        label=clock[x['pid'],x['hrs']]
        assert x['anchor']==label['fh']
        if not x['anchor']:continue
        t='tie' if label['tie']=='1' else 'R' if label['fr']==x['anchor'] else 'D'
        group=g[x['hrs'],t]
        group['n']+=1
        for k in ('observed','drain','feed','mixed'):group[k]+=int(x[k])
    for h in ('24','72'):
        d,r=g[h,'D'],g[h,'R']
        dr=d['drain'];rr=r['drain']
        dm=d['n']-d['observed'];rm=r['n']-r['observed']
        cp=lower_cp(dr,d['n'])+lower_cp(r['n']-rr-rm,r['n'])-1
        actual=(dr/d['n']-(rr+rm)/r['n'],(dr+dm)/d['n']-rr/r['n'],cp)
        err=max(abs(a-b)*100 for a,b in zip(actual,independent_bounds[h]))
        assert err<1e-8
        result['bounds_diff_pp_'+h]=err
        if 0<rr<11:
            low=dr/d['n']-(10+rm)/r['n']
            high=(dr+dm)/d['n']
            cp=lower_cp(dr,d['n'])+lower_cp(r['n']-10-rm,r['n'])-1
        else:low,high=actual[:2]
        result['context'+h]=dict(R={k:mask(v) for k,v in r.items()},D={k:mask(v) for k,v in d.items()},
          tie=mask(g[h,'tie']['n']),low=round(100*low,6),
          high=round(100*high,6),cp_lower=round(100*cp,6),protected=0<rr<11)
    for h in ('24','72'):
        z=[v for v in read('pure')if v['hrs']==h and int(v['eligible'])>0]
        assert len(z)==(2009 if h=='24' else 2765)
        dis=sum((v['r']=='2')!=(v['d']=='2') for v in z)
        both=[v for v in z if v['r']!='0' and v['d']!='0']
        assert all(v['paired_gap']!='' for v in both)
        pd=sum((v['r']=='2')!=(v['d']=='2') for v in both)
        result['pure'+h]=dict(n=len(z),discordant=dis,paired=len(both),paired_discordant=mask(pd),
         paired_within_hour=mask(sum(int(v['paired_gap'])<=3600 for v in both)))
    for tag in map(str,range(4)):
        z=[r for r in read('anchors') if r['tag']==tag]
        result['anchor'+tag]=dict(n=len(z),active=sum(int(r['sole'])for r in z),
            clear=sum(int(r['clear'])for r in z),post=sum(r['post']!=''for r in z))
    cover=list(read('coverage'))
    known=[int(x['valid_seconds']) for x in cover if x['valid_seconds']!='']
    assert all(0<n<=72*H for n in known)
    result['coverage']=dict(known=len(known))
    for h in ['24','72']:
        rows=[x for x in read('extra') if x['hrs']==h]
        assert all(x['c_or_e']==x['cminus_or_e'] and x['app_or_c_e']==x['app_or_cminus_e']for x in rows)
        result['same_source'+h]=dict(removed_high=mask(sum(x['c_high']!=x['c_minus']for x in rows)),composite_changed=0)
    return result

def synthetic():
    from infusions import Seg,endpoint,check_anchor
    from context import Status
    states=[Status(-7200,-7199,1,'F'),Status(-7200,-7100,2,'D'),Status(-5400,0,3,'K')]
    latest=[a for a in states if -43200<=a.t<=a.w<-3600]
    assert {a.st for a in latest}=={'F','D'} and len({a.t for a in latest})==1
    evt=[(100,200,227510,300)]
    feed=[Seg(0,1000,1,4,True,True,True)]
    assert check_anchor(evt,feed,10000,1)[12-1]==1
    assert check_anchor(evt,feed,8200,1)[11]==0
    assert check_anchor(evt,feed+[Seg(8200,9000,2,5,False,True,True)],10000,1)[11]==0
    assert endpoint([Seg(-10,50,1,1,False,True,True),Seg(1,20,2,1,False,True,True),
                     Seg(35,100,3,1,False,True,True)],False)==100

def main():
    tags=sys.argv[1:] or NAMES
    results={k:compare(k) for k in tags}
    for k,d in results.items():
        print(k,d['rows'],d['different_rows'],d['differences'],d['max_abs_diff'],flush=True)
    if tags!=NAMES:return
    assert all(v['different_rows']==0 and v['sql_sha256']==v['py_sha256']for v in results.values())
    synthetic()
    summary=checks()
    summary['rows']=sum(v['rows'] for v in results.values())
    summary['cells']=sum(v['cells'] for v in results.values())
    fingerprint=hashlib.sha256(''.join(k+','+v['sql_sha256']+'\n'for k,v in results.items()).encode('ascii')).hexdigest()
    summary['combined_sha256']=fingerprint
    (HERE/'reconciliation.json').write_text(json.dumps({'summary':summary,'tables':results},indent=2)+'\n',encoding='utf8')
    print('All rows identical. SHA-256',fingerprint)
if __name__=='__main__':guarded(main)
