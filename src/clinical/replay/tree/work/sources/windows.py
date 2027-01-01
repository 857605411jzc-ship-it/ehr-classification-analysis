"""Paired endpoint-free measurement and source mapping checks."""
from common import *
import statistics
from collections import Counter
def wil(k,n):
 if not n:return None
 z=1.95996398454;p=k/n
 d=1+z*z/n;mid=(p+z*z/(2*n))/d;e=z*math.sqrt((p*(1-p)+z*z/(4*n))/n)/d
 return [round(a*100,4) for a in [p,mid-e,mid+e]]
def pair(rows,i,j):
 m=[[0]*3 for _ in range(3)]
 for a in rows:m[a[i]][a[j]]+=1
 n=len(rows)
 a=m[2][2];b=m[2][0]+m[2][1];c=m[0][2]+m[1][2];h=a+b+c
 k=a+m[1][2]+m[2][1];joint=k+m[1][1]
 return dict(mat=m,n=n,rdoc=sum(m[1])+sum(m[2]),ddoc=sum(x[1]+x[2] for x in m),rhigh=a+b,dhigh=a+c,union=h,inter=a,discord=b+c,
   discord_pct=wil(b+c,n),jaccard_pct=wil(a,h),single_pct=wil(b+c,h),joint=joint,joint_union=k,joint_j=wil(a,k),joint_dis=wil(k-a,joint),
   delta_seen=m[1][2]-m[2][1],delta_blank=m[0][2]-m[2][0],single_seen=m[1][2]+m[2][1],single_blank=m[0][2]+m[2][0])
def paired(r,i,j):
 n=len(r); hh=[]
 for w in [0,3]:
  h=[(p[w+i]==2,p[w+j]==2)for p in r];u=[int(x or y) for x,y in h];a=[x*y for x,y in h]
  rat=sum(a)/sum(u)
  hh.append((rat,[(x-rat*y)*n/sum(u) for x,y in zip(a,u)],[int(x!=y)for x,y in h]))
 data={}
 for k,d,vec in [('j_pp',hh[1][0]-hh[0][0],[x-y for x,y in zip(hh[1][1],hh[0][1])]),('dis_pp',None,[x-y for x,y in zip(hh[1][2],hh[0][2])])]:
  if d==None:d=statistics.mean(vec)
  e=1.95996398454*statistics.stdev(vec)/math.sqrt(n); data[k]=[round(x*100,4)for x in(d,d-e,d+e)]
 data.update(gained=sum(x>y for x,y in zip(hh[1][2],hh[0][2])),resolved=sum(x<y for x,y in zip(hh[1][2],hh[0][2])))
 return data
def main():
 begin();events()
 for cohort,ky in [('co','main'),('broad','broad')]:
  ex=[]
  for h in [24,72]:
   for sign,lab in [('isr','r'),('isd','d'),('isc','c')]:
    ex.append(f"coalesce(max(case when {sign} and tt<t0+interval {h} hour then case when x>200 then 2 else 1 end end),0) {lab}{h}")
  q(f"""create temp table cases_{ky} as select pid,b.s,t0,{','.join(ex)}
  from {cohort} b left join oe on b.s=oe.s and tt>=t0 and tt<least(horizon,t0+interval 72 hour) group by pid,b.s,t0""")
  rows=[];digest=hashlib.sha256()
  for pid,s,t0,*vals in q(f"select * from cases_{ky} order by pid").fetchall():
   digest.update((','.join(map(str,[pid,s,t0.isoformat(' ','seconds'),*vals]))+'\n').encode('ascii'))
   rows.append(vals)
  res[ky+'_joint_digest']=digest.hexdigest()
  for i,j,tag in [(0,1,'RD'),(0,2,'RC'),(1,2,'DC')]:
   for l,h in enumerate([24,72]):res[f'{ky}{h}{tag}']=pair(rows,i+3*l,j+3*l)
   res[f'{ky}_change{tag}']=paired(rows,i,j)
  for j,k in enumerate('rdc'):
   assert all(x[j]<=x[3+j] for x in rows)
   res[ky+k+'_transition']=[[sum(x[j]==a and x[j+3]==b for x in rows) for b in range(3)]for a in range(3)]
 for h in [24,72]:
  agg('src'+str(h),f"""select k,count(*) nr,count(distinct s) cases,countif(x>200) highs,count(distinct s) filter(where x>200) hcases from ob where tt<t0+interval {h} hour group by k order by k""")
  agg('c'+str(h),f"""with a as (select s,bool_or(isr and x>200) rh,bool_or(isd and x>200) dh,bool_or(isc and x>200) ch,
  bool_or(k=226571 and x>0) ep,bool_or(k=226571 and x>200) eh,bool_or(isc and k<>226571 and x>200) minus_e,
  bool_or(k=226574 and x>200) jh,bool_or(isc and k<>226574 and x>200) minus_j,
  bool_or(isc and not isd and k not in (226571,226574) and x>200) oh,
  min(tt)filter(where isc and x>200) cf,min(tt)filter(where k=226571 and x>200) ef
  from ob where tt<t0+interval {h} hour group by s)
  select countif(ch) cpos,countif(ch and not rh) extra_r,countif(rh and not ch) missed_r,countif(ch and not dh) extra_d,countif(ch and ep) cpos_emesis,countif(eh) emesis_high,
  countif(ch and not minus_e) only_emesis,countif(cf=ef) emesis_at_first,countif(jh) j_high,countif(ch and not minus_j) only_j,
  countif(oh) other_high,countif(ep) ep_count,countif(rh and ep) r_and_emesis,countif(dh and ep) d_and_emesis,countif(ch or ep) composite,countif(minus_e or ep) composite_no_e from a""")
  agg('sameHour'+str(h),f"""with t as (select s,tt,max(x) filter(where isr) r,max(x)filter(where isd) d from ob where tt<t0+interval {h} hour group by s,tt),
   b as(select s,bool_or(r is not null and d is not null) haspair,bool_or(r>200 and d>200) both_hi,bool_or((r>200 or d>200) and r is not null and d is not null) any_hi from t group by s)
   select countif(haspair) same_time,countif(any_hi) same_union,countif(both_hi) same_both from b""")
  agg('counts'+str(h),f"""with t as(select s,count(distinct tt)filter(where isr) r,count(distinct tt)filter(where isd) d from ob where tt<t0+interval {h} hour group by s)
   select median(r)filter(where r>0) medR,median(d)filter(where d>0) medD,countif(r>=2) r_repeat,countif(d>=2) d_repeat from t""")
 for hh in [0,24,48]:
  agg('day'+str(hh//24+1),f"""with day0 as(select s,t0+interval {hh} hours l,least(horizon,t0+interval {hh+24} hours) u from co where horizon>t0+interval {hh} hours),
  z as(select s,count(distinct tt)filter(where isr) r,count(distinct tt)filter(where isd) d,max(x)filter(where isr) mr,max(x)filter(where isd) md from day0 join oe using(s) where tt>=l and tt<u group by s),
  f as(select d.s,max(rr) peak,median(rr) med,sum(rr*epoch(least(te,u)-greatest(ts,l))/3600) dose from day0 d join ff f using(s) where ts<u and te>l and good and core group by d.s)
  select count(*) n,countif(r>0) rc,countif(d>0) dc,countif(mr>200) rh,countif(md>200) dh,countif(peak>0) inf,median(peak) peak_rate,median(med) med_rate,median(dose) daily_vol from day0 left join z using(s) left join f using(s)""")
  q(f"""create temp table rates{hh} as select f.s,max(rr) peak from co c join ff f on c.s=f.s where core and good and ts<least(c.horizon,c.t0+interval {hh+24} hours) and te>c.t0+interval {hh} hours and c.horizon>c.t0+interval {hh} hours group by f.s""")
 agg('ramp',"""select count(*) n,median(a.peak) p1,median(b.peak) p2,median(c.peak) p3,countif(c.peak>a.peak) rise31,countif(greatest(b.peak,c.peak)>a.peak) any_rise from rates0 a join rates24 b using(s) join rates48 c using(s)""")
 for case in ['isr','isd']:
  agg('fixed_'+case,f"""with fl as (select s,min(tt)filter(where tt<t0+interval 24 hours) first1,
    min(tt)filter(where tt>=t0+interval 24 hours and tt<t0+interval 48 hours) first2,
    min(tt)filter(where tt>=t0+interval 48 hours) first3 from ob where {case} group by s),
    a as (select f.s,max(x)filter(where tt=first1) v1,max(x)filter(where tt=first2) v2,max(x)filter(where tt=first3) v3
    from fl f join ob using(s) where {case} and first1 is not null and first2 is not null and first3 is not null group by f.s)
    select count(*) n,countif(v1>200) h1,countif(v2>200) h2,countif(v3>200) h3,countif(v1<=200 and v3>200) later,countif(v1>200 and v3<=200) earlier from a""")
 for mode,t in [('init',"k=227510"),('out',"k=227511")]:
  agg('r_'+mode,f"""select count(distinct s) obs,count(distinct case when x>200 then s end) hi from ob where {t} """)
 out=H/'check'/'aggregate.json'
 if out.exists():
  a=json.loads(out.read_text())
  assert res['main_joint_digest']==a['main']['sha256']
  for ky in ['main','broad']:
   for h in ['24','72']:
    for lab in ['D','C']:
     assert res[ky+h+'R'+lab]['mat']==a[ky]['windows'][h]['R_by_'+lab]
  print('All 8 matrices and patient-level joint hash match',flush=True)
 write('windows')
if __name__=='__main__':run(main)
