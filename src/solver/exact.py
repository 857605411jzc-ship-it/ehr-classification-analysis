"""Integer bounds for counts and rounded proportions in unrestricted tables."""
import itertools,math,json,argparse,re
from fractions import Fraction
from decimal import Decimal
from scipy.optimize import milp,Bounds,LinearConstraint
VERSION='1.0.0'
def check(ok,msg):
 if not ok:raise ValueError(msg)
def vec(n,ix):
 return tuple(int(i in ix)for i in range(n))
def plus(a,b,x=1,y=1):return tuple(x*i+y*j for i,j in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def flip(a):return tuple(-v for v in a)
def ixset(token,r,c):
 a=set()
 for t in token.split('+'):
  if t=='N':b=set(range(r*c))
  elif re.fullmatch('r[0-9]+',t)and int(t[1:])<r:b=set(range(int(t[1:])*c,(int(t[1:])+1)*c))
  elif re.fullmatch('c[0-9]+',t)and int(t[1:])<c:b=set(range(int(t[1:]),r*c,c))
  else:
   m=re.fullmatch(r'(\d+),(\d+)',t)
   check(m and int(m[1])<r and int(m[2])<c,'bad index '+t)
   b={int(m[1])*c+int(m[2])}
  check(not a&b,'overlapping terms in sum');a|=b
 return a
def strict_pairs(pairs):
 d=dict(pairs);check(len(d)==len(pairs),'duplicate key');return d
def construct(d):
 check(type(d)==dict and not set(d)-{'N','row','keep','shape','counts','percent','authorization','suppression'},'unexpected key')
 check(type(d.get('counts',{})) is dict and type(d.get('percent',[])) is list,'invalid constraint structure')
 check(type(d.get('row'))==type(d.get('keep'))==int,'row/keep require zero-based integers')

 check(d.get('authorization')=='unrestricted-aggregate' and d.get('suppression') is False,'privacy/permissions stop')
 r,c=d['shape'];N=d['N'];n=r*c
 check(type(N)==int and N>0 and type(r)==type(c)==int and min(r,c)>=2 and n<=36,'invalid dimensions/N')
 check(0<=d['row']<r and 0<=d['keep']<c,'bad target')
 V=lambda t:vec(n,ixset(t,r,c))
 eq=[];ineq=[]
 def eqn(v,b):eq.append((v,b));ineq.extend([(v,b),(flip(v),-b)])
 eqn(V('N'),N)
 for key,v in d.get('counts',{}).items():
  if isinstance(v,list):
   l,h=v;check(type(l)==type(h)==int and 0<=l<=h,'bad band');ineq.extend([(V(key),h),(flip(V(key)),-l)])
  else:check(type(v)==int and v>=0,'bad count');eqn(V(key),v)
 for z in d.get('percent',[]):
  check(isinstance(z,(list,tuple)) and len(z)in (3,4),'bad percentage format')
  a,b,x=z[:3];mode=z[3]if len(z)>3 else 'closed'
  check(isinstance(x,str) and re.fullmatch(r'\d+(?:\.\d+)?',x)and 0<=Decimal(x)<=100,'use printed percent as a string')
  check(ixset(a,r,c)<=ixset(b,r,c),'numerator not subset')
  p=10**max(0,-Decimal(x).as_tuple().exponent);k=int(x.replace('.',''));u,v=V(a),V(b)
  check(mode in ('closed','half_up','even'),'rounding mode')
  ineq.extend([(flip(v),-1),(plus(v,u,2*k-1,-200*p),-int(mode=='even' and k%2!=0)),(plus(u,v,200*p,-2*k-1),-int(mode=='half_up' or (mode=='even' and k%2!=0)))])
 # Nonnegativity outside the union of a row and column implies this Frechet lower bound.
 counts=d.get('counts',{})
 for i in range(r):
  for j in range(c):
   a,b=counts.get('r'+str(i)),counts.get('c'+str(j))
   if type(a)==type(b)==int and a+b>N:ineq.append((flip(V(f'{i},{j}')),N-a-b))
 check(max(max(map(abs,w))*N+abs(b)for w,b in ineq)<2**50,'coefficients too large: stop')
 return n,N,c,eq,ineq,V
def impossible(n,N,cons):
 # Exact integer bounds for enumeration. Pairwise elimination is only used to prune.
 cs={}
 def add(v,b):
  g=math.gcd(*v)
  if g==0:return b<0
  w=tuple(i//g for i in v);b=b//g
  if flip(w) in cs and cs[flip(w)] < -b:return True
  if w not in cs or b<cs[w]:cs[w]=b
  return False
 for v,b in cons:
  if add(v,b):return True
 for j in range(n):
  u=vec(n,[j])
  if add(flip(u),0)or add(u,N):return True
 free=set(range(n))
 while free:
  cost=lambda j:sum(v[j]>0 for v in cs)*sum(v[j]<0 for v in cs)
  j=min(free,key=cost);free.remove(j)
  if cost(j)>10000:return False
  pos=[(u,b)for u,b in cs.items()if u[j]>0];neg=[(u,b)for u,b in cs.items()if u[j]<0];cs={u:b for u,b in cs.items()if u[j]==0}
  for u,b in pos:
   for v,e in neg:
    if add(plus(u,v,-v[j],u[j]),-v[j]*b+u[j]*e):return True
 return False


def native(n,N,cons,limit=120000):
 """Independent integer finite-domain enumeration, pruning only impossible interval boxes."""
 if impossible(n,N,cons):return None
 F=[([(j,a)for j,a in enumerate(w)if a],b)for w,b in cons];nodes=[0]
 def walk(l,h):
  nodes[0]+=1
  if nodes[0]>limit:raise RuntimeError('enumerator budget exceeded: uncertified')
  for _ in range(100):
   active=False
   for v,b in F:
    sl=b-sum(a*(l[j]if a>0 else h[j])for j,a in v)
    if sl<0:return
    for j,a in v:
     k=sl//abs(a)
     if h[j]-l[j]>k:
      if a>0:h[j]=l[j]+k
      else:l[j]=h[j]-k
      active=True
   if not active:break
  # Partition the full remaining box.
  if all(dot(v,l)<=b for v,b in cons):return l
  j=max(range(n),key=lambda j:h[j]-l[j])
  if h[j]==l[j]:return
  mid=(l[j]+h[j])//2
  h1=h.copy();h1[j]=mid;a=walk(l.copy(),h1)
  if a is not None:return a
  l[j]=mid+1;return walk(l,h)
 return walk([0]*n,[N]*n)
def optimize(n,N,cons,c):
 for presolve in [True,False]:
  z=milp(c,integrality=[1]*n,bounds=Bounds([0]*n,[N]*n),constraints=LinearConstraint([r for r,b in cons],ub=[b for r,b in cons]),options=dict(presolve=presolve,mip_rel_gap=0,time_limit=15))
  if z.status==2 and not presolve:return None
  if not z.success:continue
  a=list(map(round,z.x))
  if all(0<=x<=N for x in a)and all(dot(w,a)<=b for w,b in cons):return a
 raise RuntimeError('MILP did not yield an exact witness')
def rank(M):
 basis={}
 for row in M:
  a=list(map(Fraction,row))
  for j,u in basis.items():
   if a[j]:a=[v-a[j]*x for v,x in zip(a,u)]
  pivot=next((j for j,v in enumerate(a)if v),None)
  if pivot is not None:basis[pivot]=[x/a[pivot]for x in a]
 return len(basis)
def solve(d):
 n,N,c,eq,ineq,V=construct(d);row=d['row'];keep=d['keep'];rv=V('r'+str(row));unit=[vec(n,[j])for j in range(n)]
 names=[f'{row},{j}' for j in range(c)];t=[V(x)for x in names];delta=plus(t[keep],rv,2,-1)
 cert=[]
 def endpoint(v):
  w=optimize(n,N,ineq,v)
  if w is None:
   check(native(n,N,ineq)is None,'conflicting solvers');return None
  b=dot(v,w)
  # Exact integer enumeration seeks any strictly better value. A verified feasible integer witness + emptiness proves optimality.
  check(native(n,N,ineq+[(v,b-1)])is None,'strict improvement found')
  cert.append(w);return b
 def bounds(v):return [endpoint(v),-endpoint(flip(v))]
 if endpoint(rv) is None:return dict(status='CONFLICT',explanation='No feasible table. Check source denominators, ties, weighting and base.',dual=True)
 rb=bounds(rv);cells=[bounds(v) for v in t];diff=bounds(delta)
 if rb[0]==0:decision='empty_reference_possible'
 elif diff[0]>0:decision='above_half'
 elif diff[1]<0:decision='below_half'
 elif diff==[0,0]:decision='equal_half'
 elif diff[1]==0:decision='at_most_half_tie_possible'
 elif diff[0]==0:decision='at_least_half_tie_possible'
 else:decision='both_sides'
 unknown=[j for j,(l,h)in enumerate(cells)if l<h]
 status='UNIQUE'if not unknown else 'SIDE_ONLY' if decision in ('above_half','below_half')else 'UNDECIDED'
 # Find a smallest set of additional target-row cells sufficient for every feasible value of those disclosures.
 # Two completions agreeing on released cells must agree on the whole row.
 z=(0,)*n
 def sufficient(S):
  fixed=[v for v,b in eq]+[t[j]for j in S]+[t[j]for j in range(c)if j not in unknown]
  if rb[0]==rb[1]:fixed.append(rv)
  if rank(fixed)==rank(fixed+t):return True
  twin=[(a+z,b)for a,b in ineq]+[(z+a,b)for a,b in ineq]
  for j in S:
   a=t[j]+flip(t[j]);twin.extend([(a,0),(flip(a),0)])
  for j in unknown:
   if j in S:continue
   opp=t[j]+flip(t[j]);test=twin+[(opp,-1)]
   witness=optimize(2*n,N,test,z+z)
   if witness is not None:return False
   check(native(2*n,N,test)is None,'repair unverified')
  return True
 for k in range(len(unknown)+1):
  recipes=[[names[j]for j in s]for s in itertools.combinations(unknown,k)if sufficient(s)]
  if recipes:break
 return dict(status=status,eligible_reference='none' if rb[1]==0 else 'uncertain' if rb[0]==0 else 'nonempty',row_bounds=rb,cells=dict(zip(names,cells)),twice_retained_minus_row=diff,majority=decision,minimum_target_cells=k,repair_sets=recipes,dual=True,certificates=cert)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('-o');a=p.parse_args()
 result=solve(json.load(open(a.input,encoding='utf-8-sig'),object_pairs_hook=strict_pairs))
 s=json.dumps(result,indent=2)
 if a.o:open(a.o,'w',encoding='utf8').write(s+'\n')
 else:print(s)
