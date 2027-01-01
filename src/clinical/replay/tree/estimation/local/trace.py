"""Audit only the failure locations of the numbered pressure draws using blinded arrays. No new estimates."""
from common import *
z=np.load(P/'design_72.npz')
r=[]
for row in readcsv(T/'failures.csv'):
 assert row['h']=='72' and row['mode']=='renew' and row['reason']=='ESS'
 b=int(row['b'])
 n=len(z['V'])
 ix=e.rng(72,2,b).integers(0,n,n)
 X=e.sx(z['f'][ix],z['x'][ix],z['V'][ix])
 rec=dict(b=b)
 for k in (2,4):
  L=z['L'][ix,:k]
  _,s=e.support(X,L,.1,False)
  rec[str(k)]=dict(n=s[0],minimum_ess=s[1],max_share=s[2])
  if s[1]<100:
   rec['stop_at']='72' if k==2 else 'joint';break
 assert 'stop_at' in rec
 r.append(rec)
print([(x['b'],x['stop_at'],round(x['4' if x['stop_at']=='joint' else '2']['minimum_ess'],3))for x in r])
dump(T/'failure_audit.json',r)
