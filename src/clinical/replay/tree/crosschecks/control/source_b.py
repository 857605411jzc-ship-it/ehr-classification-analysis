"""Independent Python reference implementation. No SQL imports or re-use of SQL-reduced values."""
from commons import file,src,dicts,J,W
import datetime,gzip,csv,collections,itertools,math,hashlib
from fractions import Fraction
from decimal import Decimal
def load():
 dt=datetime.datetime.fromisoformat
 cohorts={}
 lower={}
 obs=collections.defaultdict(list)
 for j,nm in enumerate(['cohort','broad']):
  group={}
  for c in dicts(nm):
   key=c['s']
   group[int(c['pid'])]=(key,c['t0'],c['horizon'])
   if key not in lower:lower[key]=c['t0']
   else:lower[key]=min(lower[key],c['t0'])
  cohorts[j]=group
 upper={s:str(dt(v)+datetime.timedelta(hours=72))for s,v in lower.items()}
 for amb in cohorts.values():
  for s,t,end in amb.values():upper[s]=max(upper[s],str(dt(t)+datetime.timedelta(hours=72)))
 with gzip.open(src('outputevents'),'rt',encoding='utf8',newline='')as f:
  fs=csv.reader(f); header=next(fs)
  iv,ic,ik,ix,iu=map(header.index,['stay_id','charttime','itemid','value','valueuom'])
  for row in fs:
   s,t=row[iv],row[ic]
   if s not in lower or not lower[s]<=t<upper[s]:continue
   k=int(row[ik])
   try:v=Decimal(row[ix])
   except Exception:v=None
   if v is not None and not v.is_finite():v=None
   x=v if v is not None and v>=0 and row[iu]=='mL'else None
   obs[s].append((t,k,v,x))
 coverage={int(z['pid']):{k:int(z[k]) for k in ['crossing','prior_other','distal']}for z in dicts('coverage')}
 old=J(W/'sources/windows.json')
 dres={}
 for g,members in cohorts.items():
  disk=hashlib.sha256()
  for h in (24,72):dres[g,h]=[]
  for pid in sorted(members):
   stay,st,stop=members[pid]; initial=dt(st)
   line=[str(pid),stay,st]
   for h in (24,72):
    end=min(dt(stop),initial+datetime.timedelta(hours=h))
    nday=math.ceil((end-initial).total_seconds()/86400)
    peak_cells={n:{}for n in ('rr','dd','cv','ar','br','dp','ce')}
    total=[0]*nday;valid=[0]*nday;raw=[Decimal(0)]*nday
    eq=[None]*nday
    for t,k,v,x in obs[stay]:
     if not st<=t<str(end):continue
     assert k!=227075
     sec=round((dt(t)-initial).total_seconds()); day=sec//86400
     total[day]+=1
     isr=k in {227510,227511}
     if isr: valid[day]+=1
     if v is not None or not isr:eq[day]=(eq[day]or Decimal(0))+(v if isr else Decimal(0))
     if x is None:continue
     dest=[]
     if isr:
      raw[day]+=x;dest=['rr','ar' if k==227510 else 'br']
     elif k in {226569,226570,226571,226572,226573,226574,226575,226576,226630}:
      dest.append('cv')
      if k!=226571:dest.append('ce')
      if k in (226573,226575,226576,226630):
       dest.append('dd')
       if k!=226630:dest.append('dp')
     for key in dest:
      slots=peak_cells[key]
      if sec not in slots or slots[sec]<x:slots[sec]=x
    data={k:max(a.values(),default=-1)for k,a in peak_cells.items()}
    for a,b in [('rr','nr'),('dd','nd'),('cv','nc')]:
     data[b]=len(peak_cells[a]);line.append(str(0 if data[b]==0 else 1+int(data[a]>200)))
    readings=[[]for _ in range(nday)]
    r,d=peak_cells['rr'],peak_cells['dd']
    for t,x in sorted(r.items()):readings[t//86400].append(x)
    data['dmax']=max((sum(v)for v in readings if v),default=-1)
    data['rawmax']=max((x for x,v in zip(raw,readings)if v),default=-1)
    data['fmax']=max((v[0]for v in readings if v),default=-1)
    data['prob']=float(1-math.prod(Fraction(sum(x<=200 for x in v),len(v))for v in readings if v))
    data.update(days=nday,n_out_day=sum(a>0 for a in total),fake_day=sum(a==0 and p==0 for a,p in zip(valid,eq)),
     zero_day=eq.count(0),empty_day=total.count(0),has_out=int(any(total)),zero_any=int(max((x for x in eq if x is not None),default=None)==0),empty_any=int(not any(total)))
    data['fake_any']=int(data['zero_any']and not any(valid))
    data.update(gap=-1,pr=0,pd=0)
    if r and d:
     a,b=min(itertools.product(r,d),key=lambda z:(abs(z[0]-z[1]),max(z),z[0]))
     data.update(gap=abs(a-b),pr=1+int(r[a]>200),pd=1+int(d[b]>200))
    data.update(coverage.get(pid,dict(crossing=0,prior_other=0,distal=0)))
    data['pid']=pid
    dres[g,h].append(data)
   disk.update((','.join(line)+'\n').encode('ascii'))
  assert disk.hexdigest()==old[('main','broad')[g]+'_joint_digest']
 return dres
if __name__=='__main__':print('B passed',len(load()))
