from common import *
import design_python as b
def assert_prior():
 m=readcsv(W/'cohort/checks_all.tsv','\t')
 assert len(m)==124
 v=read(G/'process/reconciliation.json')['tables']
 g={r['block']:r for r in readcsv(G/'base/checks.tsv','\t')}
 d=read(G/'base/baseline.json')['sets']
 matched=[]
 for r in m:
  k=r['block']
  if r['layer']=='process':s=v[k]['sql_sha256'];p=v[k]['py_sha256']
  elif r['layer']=='baseline':s=g[k]['canonical_sha256_sql'];p=g[k]['canonical_sha256_python']
  else:
   f,c=k.split(' q=');s,p=d[f]['thresholds'][c]['sha256']
  assert s==p==r['sql_sha256']==r['python_sha256'],(r['layer'],k)
  matched.append([r['layer'],k,'exact'])
 dump(A/'rehydration.json',dict(verified=now(),blocks=matched))
def run():
 assert_prior()
 data=b.source_rows()
 rows=readcsv(P/'process_sql.csv')
 assert list(rows[0])=='pid s hadm ti t0 horizon eq24 land24 r24 d24 c24 eq72 land72 r72 d72 c72'.split()
 assert [int(r['pid']) for r in rows]==[i for i,d in data]
 assert len({r['hadm'] for r in rows})==len(rows)==10762
 u=readcsv(P/'coverage_sql.csv')
 assert list(u[0])==['pid','valid_seconds','relaxed_seconds','crossing','prior_other','distal']
 cov={int(r['pid']):(float(r['valid_seconds'])/3600 if r['valid_seconds'] else np.nan) for r in u}
 z=readcsv(P/'states_sql.csv')
 states={(int(r['pid']),int(r['hrs']),int(r['clock'])):(int(r['r']),int(r['d'])) for r in z}
 assert len(states)==10762*6
 bl=read(W/'cohort/base/baseline.json')['sets'];rep={}
 for h,n in [(72,7628),(24,9845)]:
  base=b.design(data,h,'pre_u5');ids=base['pid']
  select=np.array([d['land'+str(h)]=='1'for i,d in data])
  assert select.sum()==len(ids)==n and np.all(np.diff(ids)>0)
  f=base['Z'][:,12:31].copy()
  assert f.shape==(n,19) and np.isin(f,[0,1]).all()
  x=base['Z'][:,[0,2]].copy()
  V=np.array([[float(d[k]) if d[k] else np.nan for k in ('mb','hr','cr','plt')] for i,d in data if d['land'+str(h)]=='1'])
  assert V.shape==(n,4) and np.nanmin(V)>0
  X,kn=e.static(f,x)
  lim=np.nanquantile(V,[.01,.99],axis=0)
  assert np.max(abs(lim.T-base['bounds']))<=1e-8
  assert np.max(abs(kn-base['knots'][:2]))<=1e-8
  L=base['y'][:,[2,3,0,1] if h==72 else [0,1]].copy()
  lab=lambda t,r:np.array([states[i,t,r]for i in ids])
  assert np.array_equal(L[:,:2],lab(h,1))
  if h==72:assert np.array_equal(L[:,2:],lab(24,1))
  cv=np.array([cov[i] for i in ids])
  if h==72:assert np.nanmin(cv)>0 and np.nanmax(cv)<=72.
  S=e.sx(f,x,V);subsets=[];log={}
  for key,cols,pos in ([('72',[2,3],slice(0,2)),('intersection',[0,1,2,3],slice(0,4)),('24_in_72',[0,1],slice(2,4))] if h==72 else [('24',[0,1],slice(0,2))]):
   a=b.support(base,cols)
   for cut in (.1,.05,.2):
    tar=a['low']>=cut
    comp,stat=e.support(S,L[:,pos],cut,False)
    stats=a['stats'][cut];old=bl['transfer_'+key]['thresholds'][str(cut)]
    assert np.array_equal(comp,tar) and sethash(ids[tar])==old['sha256'][0]==old['sha256'][1]
    ok=tar.mean()>=.70 and min(stats['ess'])>=100 and max(stats['max_share'])<=.05
    assert ok==(not(cut==.05 and key in ('intersection','24_in_72')))
    log[key+'_'+str(cut)]={**stats,'status':'eligible' if ok else 'stop_weight_share','state_order':'R24_1 R24_2 D24_1 D24_2 R72_1 R72_2 D72_1 D72_2' if key=='intersection' else 'R1 R2 D1 D2'}
    if cut==.10 and key!='24_in_72':subsets.append(tar)
  assert [int(j.sum()) for j in subsets]==([7356,6977] if h==72 else [8965])
  np.savez(P/f'design_{h}.npz',f=f,x=x,V=V,X=X,L=L,targets=np.array(subsets),lim=lim,alt=lab(h,0),strict=lab(h,2),cv=cv,mask=select)
  rep[h]=dict(n=n,limits=lim.tolist(),knots=kn.tolist(),missing=np.isnan(V).sum(0).tolist(),support=log)
 dump(T/'support.json',rep)
 dump(A/'design.json',dict(at=now(),labels='R72 D72 R24 D24 for 72, R24 D24 for 24',fixed='19 categorical, age and log1p(hours), two nonlinear terms, intercept',impute_order='mb hr cr plt',coverage_unit='hours = valid_seconds/3600; missing preserved',order='numeric pid ascending',pre_unit='pre_u5',membership='all exact',horizons=[72,24]))
 print('OK: both designs, 124 matches, membership, masks checked')
if __name__=='__main__':run()
