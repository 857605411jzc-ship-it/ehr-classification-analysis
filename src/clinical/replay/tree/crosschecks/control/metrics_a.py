"""Path A. Build 3x3 tables using vectors; resample all columns via multiplicity weights."""
from design import *
def stats_blocks(g,h,t):
 p=str(h)+'.'; result={}
 x={}
 def state(k,v=200):
  return (t[k]>=0).astype('int8')+(t[k]>v)
 for name,y in zip(('R','D','C','r510','r511','dNoP','cNoE','first'),('rr','dd','cv','ar','br','dp','ce','fmax')):x[name]=state(y)
 for n,k,c in [('r250','rr',250),('r500','rr',500),('d250','dd',250),('d500','dd',500),('r300','rr',300),('day200','dmax',200),('day300','dmax',300),('raw300','rawmax',300)]:
  x[n]=state(k,c)
 x['rGE200']=(t['rr']>=0).astype('int8')+(t['rr']>=200)
 x['ge300']=(t['dmax']>=0).astype('int8')+(t['dmax']>=300)
 x.update(nearR=t['pr'],nearD=t['pd'])
 for k in ('R','D','C'):
  obs=t['n'+k.lower()]
  for j in np.unique(obs[obs>0]):result[p+k+'.obs.'+str(int(j))]=obs==j
 rulemap=dict(COMPARISONS)
 if not g:rulemap.update(ALT);rulemap.update({i+'-'+j:(i,j)for i,j in RULES})
 ones=np.ones(len(t['pid']),bool)
 for tag,(k,v)in rulemap.items():
  a,b=x[k],x[v]
  use=ones
  if tag=='RD.both':use=(a>0)&(b>0)
  if tag in ['noCross','noPrior','noDistal']:use=t[{'noPrior':'prior_other','noCross':'crossing','noDistal':'distal'}[tag]]==0
  if tag.startswith('near'):
   gap=t['gap'];use=gap>=0
   if tag!='nearAny':use=use&(gap<=3600*int(tag[4:]))
  for i,j in itertools.product(range(3),repeat=2):result[p+tag+'.n'+str(i)+str(j)]=use&(a==i)&(b==j)
  if tag in COMPARISONS:
   for nm,label in [(k,'L'),(v,'R')]:result[p+tag+'.rep'+label]=use&(t['n'+nm.lower()]>1)
 if not g:
  for k in ('days','fake_day','zero_day','fake_any','zero_any','empty_any','empty_day','prob'):result[p+k]=t[k]
 return result

def sample(mat,n,h):
 groups={}
 idx={}
 for k,x in mat.items():
  y=x.astype('float64').tobytes()
  if y not in groups:groups[y]=len(groups)
  idx[k]=groups[y]
 M=np.stack([np.frombuffer(z,dtype='float64') for z in groups],axis=1)
 vals=[M.sum(axis=0)[None,:]];seeds=[]
 for start in range(1,2001,40):
  col=[]
  for b in range(start,start+40):
   ids=np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261220,h,1,b,0]))).integers(0,n,n)
   mult=np.bincount(ids,minlength=n)
   assert mult.sum()==n
   col.append(mult)
   seeds.append(hashlib.sha256(ids.astype('<i8').tobytes()).digest())
  vals.append(np.array(col,dtype='float64')@M)
 mass=np.vstack(vals)
 return {k:mass[:,j]for k,j in idx.items()},seeds
def rates(mat):
 out={};terms={}
 def pct(p,r,n):
  out[p]=np.divide(r*100.,n,out=np.full_like(r,np.nan),where=n>0)
  terms[p]=(r,n)
 prefixes=sorted({k[:-4] for k in mat if k.endswith('.n00')})
 for key in prefixes:
  tag=key+'.'
  G={(i,j):mat[tag+'n'+str(i)+str(j)] for i in range(3)for j in range(3)}
  t=sum(G.values());out[tag+'N']=t
  lh=sum(G[2,j] for j in range(3));rh=sum(G[i,2]for i in range(3))
  seen=sum(G[i,j]for i,j in ((1,2),(2,1)));miss=G[0,2]+G[2,0]
  same=G[2,2]; u=lh+rh-same
  f=seen+miss
  l=t-sum(G[0,j]for j in range(3));r=t-sum(G[i,0]for i in range(3))
  for name,num in dict(leftHigh=lh,rightHigh=rh,leftDoc=l,rightDoc=r,net=rh-lh,coverageNet=r-l,union=u,both=same,onlyL=lh-same,onlyR=rh-same,seenGap=seen,missingGap=miss,seenNet=G[1,2]-G[2,1],missingNet=G[0,2]-G[2,0],F=f).items():pct(tag+name,num,t)
  for i,j in G:pct(tag+'n'+str(i)+str(j),G[i,j],t)
  pct(tag+'J',same,u);pct(tag+'S',f,u);pct(tag+'referenceJ',G[1,1],t-G[0,0]-G[0,2]-G[2,0]-same)
  if tag+'repL'in mat:
   pct(tag+'leftRepeat',mat[tag+'repL'],l);pct(tag+'rightRepeat',mat[tag+'repR'],r)
  assert np.array_equal(f,u-same)
  assert np.array_equal(rh-lh,G[1,2]+G[0,2]-G[2,1]-G[2,0])
  mask=u>0
  assert np.allclose(out[tag+'F'][mask],out[tag+'S'][mask]*u[mask]/t[mask],atol=1e-12,rtol=0)
 for p in ('24.','72.'):
  for role in ('R','D','C'):
   ky=p+role+'.'
   if ky+'obs.1' not in mat:continue
   numbers=sorted(int(k.rsplit('.',1)[-1]) for k in mat if k.startswith(ky+'obs.'))
   cum=np.array([mat[ky+'obs.'+str(j)]for j in numbers]).astype('int64').cumsum(axis=0)
   a=cum[-1];values=np.array(numbers)
   out[ky+'median']=(values[(cum<((a+1)//2)).sum(axis=0)]+values[(cum<(a//2+1)).sum(axis=0)])*.5
   out[ky+'total']=sum(j*mat[ky+'obs.'+str(j)]for j in numbers)
  if p+'days'not in mat:continue
  def v(n):return mat[p+n]
  N=out[p+'RD.N'];Y=v('prob')
  out[p+'probN']=Y
  out[p+'probDeltaN']=Y-terms[p+'RD.leftHigh'][0]
  pct(p+'prob',Y,N)
  out[p+'probMinusR']=out[p+'prob']-out[p+'RD.leftHigh']
  out[p+'firstMinusProb']=out[p+'R-first.rightHigh']-out[p+'prob']
  for unit,suffix,den in [('Day','day',v('days')),('Person','any',N)]:
   num=v('fake_'+suffix);nz=v('zero_'+suffix);e=v('empty_'+suffix)
   s={'Day':'Days','Person':'People'}[unit]
   pct(p+'fake'+s,num,nz);pct(p+'fakeAll'+s,num,den)
   pct(p+'fake'+unit+'Outer',num+e,nz+e);pct(p+'fake'+unit+'Gain',e,den)
   out[p+'fake'+unit+'Change']=out[p+'fake'+unit+'Outer']-out[p+'fake'+s]
 return out,terms
def extract(stats,spec):
 X=np.array([stats[k] if ref is None else stats[k]-stats[ref]for _,_,_,k,ref,_,_ in spec])
 se=np.quantile(X[:,1:],[.025,.975],axis=1,method='linear').T
 return X,se
