"""Combine synthetic pairs by variance components, not by percentiles of two-imputation means."""
from engine import *
from scipy.stats import t
import json
from pathlib import Path
here=Path(__file__).parent
def combine(a):
 B,M=a.shape[:2]
 W=a.var(axis=1,ddof=1).mean(0)
 S=M*a.mean(axis=1).var(axis=0,ddof=1)
 A=S*(1+1/B)
 guard(np.all(S>W),'NONPOSITIVE_COMPONENT')
 v=(A-W)/M;df=(A-W)**2/(A*A/(B-1)+W*W/(B*(M-1)))
 theta=a.mean((0,1));half=t.ppf(.975,df)*np.sqrt(v)
 return np.column_stack([theta,theta-half,theta+half,np.sqrt(v),df,W/S])
def read(fn):
 z={24:{},72:{}}
 for line in (here/fn).read_text().splitlines():
  h,s,r,elapsed=json.loads(line)
  for b,a,e,d in r:
   assert b not in z[h];z[h][b]=[a,e,d]
 return z
def main():
 res={}
 z=read('boot.jsonl');p=read('pilot.jsonl')
 for h in (24,72):
  rows=[(b,*r) for b,r in sorted(z[h].items()) if r[0]!=None]
  assert len(rows)==2000
  failure(len(z[h])-len(rows),len(z[h]),True)
  A=np.array([a for b,a,e,d in rows])
  err=max(e for b,a,e,d in rows)
  guard(err<=1e-6,'VERIFY')
  comparison=max(float(np.abs(np.array(a)-p[h][b][0]).max())for b,a,e,d in rows if b in p[h] and p[h][b][0]!=None)
  diff=[];tot=0
  for line in (here/'renew.jsonl').read_text().splitlines():
   hh,j,r=json.loads(line)
   if h==hh:
    tot+=1
    if isinstance(r,list)and z[h][j][0]!=None:diff.append((np.array(r)-np.array(z[h][j][0])).mean(0)[8])
  assert tot==100
  d=np.array([r[3][2] for r in rows])
  res[h]={'b':len(rows),'failed':len(z[h])-len(rows),'verify':err,'pilot':comparison,'contrasts':combine(A).tolist(),
    'renew':[len(diff),float(np.median(abs(np.array(diff)))),float(np.max(abs(np.array(diff))))],
    'b_short_two_chain_outside':int((~d).sum())}
  print(h,len(rows),err,res[h]['contrasts'][8],res[h]['renew'])
 (here/'results.json').write_text(json.dumps(res,indent=2))
if __name__=='__main__':main()
