"""Cross-check enrolment, landmark membership and continuous baselines.
This program has no access path to outcomes. H is the already closed follow-up clock.
"""
from commons import *
from datetime import datetime,timedelta
def flow():
 q=db().execute
 q(f"""create table stays as select subject_id pid, stay_id s,hadm_id hadm,intime ti,outtime tout from read_csv_auto('{src("icustays").as_posix()}')""")
 q(f"""create table items as select itemid, not regexp_matches(lower(label),'ensure|boost|enlive') core from read_csv_auto('{src("d_items").as_posix()}') where category='Nutrition - Enteral' and linksto='inputevents' and unitname='mL'""")
 st,catalog={},{}
 with gzip.open(src('icustays'),'rt',encoding='utf8',newline='')as f:
  for a in csv.DictReader(f):
   key=int(a['stay_id'])
   assert key not in st
   st[key]=(int(a['subject_id']),int(a['hadm_id']),a['intime'],a['outtime'])
 with gzip.open(src('d_items'),'rt',encoding='utf8',newline='')as f:
  for a in csv.DictReader(f):
   if a['category']=='Nutrition - Enteral' and a['linksto']=='inputevents' and a['unitname']=='mL':
    catalog[int(a['itemid'])]=not any(x in a['label'].casefold()for x in ('ensure','boost','enlive'))
 assert sorted(catalog.items())==q("select itemid,core from items order by itemid").fetchall()
 assert sorted((s,*v) for s,v in st.items())==q("select s,pid,hadm,ti::varchar,coalesce(tout::varchar,'') from stays order by s").fetchall()
 hist=J(W/'sources/start.json')
 f0=hist['flow'][0]; f1=hist['feed_flow'][0]
 v=J(F/'process/reconciliation.json')
 b=J(F/'base/baseline.json')
 checks=paircheck();assert all(t['historical_both_match']and t['byte_equal']for t in checks)
 write(V/'paired_input_integrity.csv',checks)
 rows=[]
 ids=iter(k for k in range(1,100)if k not in (3,4,5,13))
 def add(k,sql,py,src1,src2,hist=None,scope='verified',allow=True):
  if scope.startswith('verified'):
   assert sql==py and (hist is None or hist==sql),k
  form=lambda x:'protected'if x is not None and not allow else x
  rows.append(dict(id='F4-'+str(next(ids)).zfill(2),field=k,sql=form(sql),independent=form(py),historical=form(hist),evidence_SQL=src1,evidence_Python=src2,status=scope,eligible_for_main_display=('yes'if allow and scope.startswith('verified')else'no')))
 add('n_stays',q('select count(*) from stays').fetchone()[0],len(st),'icustays / count','icustays / distinct stay key',f0['n_stays'])
 add('people',q('select count(distinct pid) from stays').fetchone()[0],len({a[0]for a in st.values()}),'icustays / count distinct','icustays / set',f0['people'])
 for main in (False,True):
  k='core_products'if main else'broad_products'
  add(k,q('select count(*) from items'+(' where core'if main else'')).fetchone()[0],sum(catalog.values())if main else len(catalog),'d_items SQL','d_items csv',J(W/'sources/check/aggregate.json')['main_items'if main else'broad_items'])
 f=list(dicts('feeds'))
 assert all(int(z['s'])in st for z in f)
 core=[z for z in f if z['core']=='1']
 for k,y in [('positive_segments',len(f)),('core_pos',len(core)),('any_stays',len({a['s']for a in f})),('core_stays',len({a['s']for a in core})),('core_people',len({st[int(a['s'])][0]for a in core}))]:
  add(k,f1[k],y,'2.5 start.py / feed_flow','1.1 enroll.py / all eligible preselection segments',f1[k],'verified historical SQL vs full Python',k!='core_people')
 for nm in ['cohort','broad']:
  u={int(a['s']):a for a in dicts(nm)}
  assert len(u)==len({a['pid']for a in u.values()})
  for s,z in u.items():
   p,a,t,e=st[s]
   assert str(p)==z['pid'] and str(a)==z['hadm'] and t==z['ti'] and t<=z['t0']<z['horizon']<=e
  best={}
  for a in core if nm=='cohort'else f:
   s=int(a['s'])
   if s in u and u[s]['ti']<=a['ts']<u[s]['horizon']:
    best[s]=min(best.get(s,'9999-01-01'),a['ts'])
  assert all(best[s]==r['t0'] for s,r in u.items())
  add(nm,v['tables'][nm]['rows'],len(best),'1.1 enroll.py SQL','1.1 enroll.py Python + feed replay',hist['co_flow' if nm=='cohort'else'wide'][0]['n'])

 ids={a['s'] for a in dicts('cohort')}
 from collections import Counter
 expected=Counter((int(a['s']),a['ts'],a['te'],int(a['oid']),int(a['lk']),a['st'],int(a['core']),int(a['good']))for a in f if a['s']in ids)
 actual=Counter(q(f"""select s,ts::varchar,te::varchar,oid,lk,st,core::int,good::int from read_parquet('{file('feeds','sql','parquet').as_posix()}')""").fetchall())
 assert expected==actual
 q(f"""create table p as select * from read_csv_auto('{file('process','sql').as_posix()}')""")
 for h in (24,72):
  pp=[(int(x['pid']),(datetime.fromisoformat(x['horizon'])-datetime.fromisoformat(x['t0'])).total_seconds(),int(x['land'+str(h)]),int(x['eq'+str(h)])) for x in dicts('process')]
  assert all(int(d>h*3600)==a and int(d==h*3600)==e for pid,d,a,e in pp)
  lid=sorted(z[0] for z in pp if z[2])
  assert [(x,) for x in lid]==q(f"select pid from p where horizon > t0+interval {h} hours order by pid").fetchall()
  hh=hashlib.sha256(''.join(str(i)+'\n' for i in lid).encode()).hexdigest()
  assert all([hh,hh]==b['validation'][prefix+str(h)+'_pid']['canonical_sha256'] for prefix in ('','transfer_'))
  add('land'+str(h),q(f'select countif(land{h}=1) from p').fetchone()[0],len(lid),'labels.py + signed membership','closed H, strict comparison',b['landmarks'][str(h)]['n'])
  assert q(f'select countif(eq{h}=1) from p').fetchone()[0]==sum(t[3]for t in pp)
  add('boundary'+str(h),sum(t[3]for t in pp),sum(t[1]==h*3600 for t in pp),'labels.py / H=L','clock second',None,'verified restricted',False)
 for k,n in (('72',7356),('24',8965),('intersection',6977)):
  k='transfer_'+k
  z=b['sets'][k]['thresholds']['0.1']
  assert len(set(z['sha256']))==1 and z['screen_pass'] and b['validation'][k+'0.1_membership']['failed_elements']==0
  add('support'+k,z['n'],b['sets'][k]['N']-z['excluded'],'base/reconcile.py SQL support','base/reconcile.py Python, membership digests identical',n,'verified archived membership')
 write(V/'flow.csv',rows)
 print('Cohort filters passed')
if __name__=='__main__':flow()
