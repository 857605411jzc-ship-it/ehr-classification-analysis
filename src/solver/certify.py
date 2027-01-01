"""Minimum additional counts for identification."""
import itertools,csv,json,hashlib,sys
from pathlib import Path as P
from exact import ixset
from exact import construct,plus,dot,flip,solve,check,native,optimize,strict_pairs
base=P(__file__).resolve().parent
def allsets(m):
 for l in range(m+1):yield from itertools.combinations(range(m),l)
def reduce_union(d):
 # For a fixed row and column, an intersection/union proportion is monotone in the overlap.
 # Keep the original constraints in the MILP. Add only implied integer restrictions.
 C=d.get("counts",{}).copy()
 r,c=d["shape"]
 for pc in d.get("percent",[]):
  if len(pc)>3 and pc[3]!="closed":continue
  A,B,q=pc[:3];I=ixset(A,r,c)
  if len(I)!=1:continue
  i,j=divmod(next(iter(I)),c)
  if ixset(B,r,c)!=ixset('r'+str(i),r,c)|ixset('c'+str(j),r,c):continue
  a=C.get('r'+str(i));b=C.get('c'+str(j))
  if type(a)!=int or type(b)!=int or a+b==0:continue
  t=10**len(q.partition('.')[2]);k=int(q.replace('.',''));z=200*t
  low=max(0,a+b-d['N'],-(-((2*k-1)*(a+b))//(z+2*k-1)))
  high=min(a,b,((2*k+1)*(a+b))//(z+2*k+1))
  if low<=high and A not in C:C[A]=low if low==high else [low,high]
 return {**d,"counts":C}
def certify(d):
 construct(d)
 d=reduce_union(d)
 n,N,m,eq,A,V=construct(d)
 check(m<=6,'cross-certification limited to six destinations')
 out=solve(d)
 if out['status']=='CONFLICT' or out['eligible_reference']!='nonempty':return {'status':'EMPTY_OR_UNCERTAIN' if out['status']!='CONFLICT' else 'CONFLICT','original':out}
 row=d['row'];col=d['keep'];t=[V(f'{row},{j}') for j in range(m)]
 R=V('r'+str(row));G=plus(t[col],R,2,-1);o=(0,)*n
 Z=[(u+o,b) for u,b in A]+[(o+u,b) for u,b in A]
 x=[u+flip(u) for u in t]
 def find(C):
  # feasibility: exact witness or independent proof of impossibility.
  z=optimize(2*n,N,C,2*o)
  if z is None:check(native(2*n,N,C) is None,'infeasibility not verified')
  else:check(all(dot(v,z)<=b for v,b in C),'invalid witness')
  return z
 def pair(z):
  return [[dot(u,w) for u in t]for w in (z[:n],z[n:])]
 def side(w):
  a=2*w[col]-sum(w);return int(a>0)-int(a<0)
 fixed={j for j,(u,v)in enumerate(out['cells'].values()) if u==v}
 known=out['row_bounds'][0]==out['row_bounds'][1]
 lo,hi=out['twice_retained_minus_row']
 def recipe(goal):
  bad={};suff=[]
  for S in allsets(m):
   if any(set(F)<=set(S) for F in suff):continue
   # Exact shortcuts from individually certified integer bounds (not timeouts).
   J=fixed.union(S)
   if len(J)+int(known)>=m or (goal=='side' and (lo>0 or hi<0 or lo==hi or (known and col in J))):
    suff.append(S);continue
   C=Z+[(v,0)for j in S for v in (x[j],flip(x[j]))]
   # For trichotomy the smaller decision belongs to the first table by exchangeability.
   alt=([[(x[j],-1)]for j in range(m)if j not in J] if goal=='row' else
        [[(G+o,-1),(o+flip(G),0)],[(G+o,0),(o+flip(G),-1)]])
   for B in alt:
    z=find(C+B)
    if z is not None:
     p,q=pair(z)
     check(all(p[j]==q[j]for j in S) and (p!=q if goal=='row'else side(p)<side(q)),'counterexample error')
     bad[str(S)]={'left':p,'right':q,'tables':z};break
   else:suff.append(S)
  k=len(suff[0])
  return dict(k=k,optimal=[list(s)for s in suff if len(s)==k],inclusion_minimal=suff,insufficient=bad)
 a=recipe('row')
 check(a['k']==out['minimum_target_cells'] and a['optimal']==[[int(j.split(',')[1])for j in s]for s in out['repair_sets']],'minimum set disagrees')
 b=recipe('side')
 check(b['k']<=a['k'],'nested objectives')
 limits=out['twice_retained_minus_row']
 extremes=[]
 for sign,tg in zip((1,-1),limits):
  z=optimize(n,N,A,tuple(sign*i for i in G));check(dot(G,z)==tg,'endpoint witness')
  extremes.append([dot(u,z) for u in t])
 return dict(status=out['status'],row_total=out['row_bounds'],bounds=list(out['cells'].values()),g=limits,range_witnesses=extremes,whole=a,direction=b)
