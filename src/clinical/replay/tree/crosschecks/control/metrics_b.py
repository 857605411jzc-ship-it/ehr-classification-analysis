"""Reference route. Direct person-level indicators and ordered resampled rows, no contingency table arithmetic."""
from design import *
def flags(g,h,rows):
 N=len(rows)
 p=str(h)+'.'
 lookup=dict(COMPARISONS)
 if not g:lookup.update({a+'-'+b:(a,b)for a,b in RULES});lookup.update(ALT)
 containers={}
 for t in lookup:
  z=p+t+'.'
  for item in ('N','leftHigh','rightHigh','leftDoc','rightDoc','union','both','onlyL','onlyR','F'):
   containers[z+item]=np.zeros(N,dtype='uint8')
  if t in COMPARISONS:
   for item in ('leftRep','rightRep','refMatch','refEither','seenGap','missingGap','sAB','sBA','mAB','mBA',*('n'+str(i)+str(j)for i in range(3)for j in range(3))):
    containers[z+item]=np.zeros(N,dtype='uint8')
 for q in ('R','D','C'):
  containers[p+q+'.raw_n']=np.array([r['n'+q.lower()]for r in rows],dtype='int64')
 if not g:
  for t in ('days','fake_day','zero_day','fake_any','zero_any','empty_any','empty_day','prob'):
   containers[p+t]=np.array([a[t]for a in rows])
 for j,row in enumerate(rows):
  def level(val,cut=200):
   if val<0:return 0
   if val<=cut:return 1
   return 2
  a,b=row['rr'],row['dd']
  source={'R':level(a),'r510':level(row['ar']),'r511':level(row['br']),'D':level(b),'dNoP':level(row['dp']),'C':level(row['cv']),'cNoE':level(row['ce']),
    'rGE200':(2 if a>=200 else level(a)),'r250':level(a,250),'r300':level(a,300),'r500':level(a,500),'d250':level(b,250),'d500':level(b,500),
    'day200':level(row['dmax']),'day300':level(row['dmax'],300),'ge300':(2 if row['dmax']>=300 else level(row['dmax'],300)),
    'raw300':level(row['rawmax'],300),'first':level(row['fmax']),'nearR':row['pr'],'nearD':row['pd']}
  for t,(a1,b1)in lookup.items():
   x=source[a1];y=source[b1]
   if t.startswith('near')and not(0<=row['gap']<={'near0':0,'near1':3600,'near6':21600,'nearAny':math.inf}[t]):continue
   if t=='RD.both'and(x==0 or y==0):continue
   if t=='noCross'and row['crossing']or t=='noDistal'and row['distal']or t=='noPrior'and row['prior_other']:continue
   path=p+t+'.'
   def flag(key):containers[path+key][j]=1
   flag('N')
   if x==2:flag('leftHigh')
   if y==2:flag('rightHigh')
   if x:flag('leftDoc')
   if y:flag('rightDoc')
   if 2 in (x,y):
    flag('union')
    if x==y:flag('both')
    else:flag('F');flag('onlyL'if x==2 else'onlyR')
   if t in COMPARISONS:
    flag('n'+str(x)+str(y))
    if row['n'+a1.lower()]>=2:flag('leftRep')
    if row['n'+b1.lower()]>=2:flag('rightRep')
    if min(x,y)==max(x,y)==1:flag('refMatch')
    if 1 in (x,y):flag('refEither')
    if max(x,y)==2 and x!=y:
     s=bool(min(x,y))
     flag('seenGap' if s else 'missingGap')
     flag(('s'if s else'm')+('AB'if x<y else'BA'))
 return containers
def sum_rows(vectors,n,h):
 labels={}; payload={};idx={};keys=[]
 for k,col in vectors.items():
  if k.endswith(('.prob','.raw_n')):
   payload[k]=col.astype('float64')
  else:
   assert col.min()>=0 and col.max()<=3
   row=col.astype('uint8').tobytes()
   if row not in labels:keys.append(row);labels[row]=len(keys)-1
   idx[k]=labels[row]
 source=np.stack([np.frombuffer(x,'uint8')for x in keys],axis=1)
 dest=np.empty((2001,len(keys)),dtype='int64')
 extra={k:np.empty(2001)for k in payload if not k.endswith('.raw_n')}
 for k in payload:
  if k.endswith('.raw_n'):
   for t in ('median','total'):extra[k[:-5]+t]=np.empty(2001)
 seeds=[]
 for j in range(2001):
  if j==0:pick=np.arange(n)
  else:
   seq=np.random.SeedSequence([20261220,int(h),1,j,0])
   gen=np.random.Generator(np.random.PCG64(seq))
   pick=gen.choice(n,size=n,replace=True,shuffle=False)
   seeds.append(hashlib.sha256(pick.astype('<i8').tobytes()).digest())
  dest[j]=source[pick].sum(axis=0,dtype='int64')
  for k,u in payload.items():
   if k.endswith('.raw_n'):
    w=u[pick]
    extra[k[:-5]+'median'][j]=np.median(w[w>0])
    extra[k[:-5]+'total'][j]=np.sum(w)
   else:extra[k][j]=np.sum(u[pick])
 return {**{k:dest[:,i]for k,i in idx.items()},**extra},seeds
def ratio(x,y):
 with np.errstate(divide='ignore',invalid='ignore'):return x/y*100
def all_summaries(z):
 out={k:v for k,v in z.items()if k.endswith(('.median','.total'))}
 for path in {k[:-1]for k in z if k.endswith('.N')}:
  def v(key):return z[path+key]
  n=v('N')
  out[path+'N']=n
  for item in ('F','leftHigh','rightHigh','leftDoc','rightDoc','onlyL','onlyR','union','both'):
   out[path+item]=ratio(v(item),n)
  out[path+'net']=ratio(v('onlyR')-v('onlyL'),n)
  out[path+'coverageNet']=ratio(v('rightDoc')-v('leftDoc'),n)
  out[path+'J']=ratio(v('both'),v('union'))
  out[path+'S']=100-out[path+'J']
  if path+'leftRep'in z:
   for role in ('left','right'):out[path+role+'Repeat']=ratio(v(role+'Rep'),v(role+'Doc'))
   out[path+'referenceJ']=ratio(v('refMatch'),v('refEither'))
   for k in [x for x in ALL_METRICS if x.startswith('n')and x!='net']+['missingGap','seenGap']:out[path+k]=ratio(v(k),n)
   for key,x in [('seenNet','s'),('missingNet','m')]:out[path+key]=ratio(v(x+'AB')-v(x+'BA'),n)
 for p in ('24.','72.'):
  if p+'days'not in z:continue
  def get(key):return z[p+key]
  n=get('RD.N');m=get('days');r=get('prob')
  for name,k,d,s in [('People','any',n,'Person'),('Days','day',m,'Day')]:
   f=get('fake_'+k);v1=get('empty_'+k);v2=get('zero_'+k)
   out[p+'fakeAll'+name]=ratio(f,d);out[p+'fake'+name]=ratio(f,v2)
   out[p+'fake'+s+'Outer']=ratio(v1+f,v2+v1)
   out[p+'fake'+s+'Gain']=ratio(v1+f,d)-ratio(f,d)
   out[p+'fake'+s+'Change']=ratio(v1*(v2-f),v2*(v1+v2))
  out[p+'probN']=r
  out[p+'probDeltaN']=r-get('RD.leftHigh')
  out[p+'probMinusR']=ratio(out[p+'probDeltaN'],n)
  out[p+'prob']=ratio(r,n)
  out[p+'firstMinusProb']=ratio(get('R-first.rightHigh')-r,n)
 return out
def numbers(stats,plan):
 X=[];bound=[]
 for row in plan:
  value=stats[row[3]].copy()
  if row[4]:value-=stats[row[4]]
  X.append(value)
  y=sorted(value[1:]) if np.isfinite(value).all()else None
  def one(a):
   if y is None:return float('nan')
   left,k=divmod((len(y)-1)*a,40)
   return ((40-k)*y[left]+k*y[left+1])/40.
  bound.append([one(1),one(39)])
 return np.array(X),np.array(bound)
