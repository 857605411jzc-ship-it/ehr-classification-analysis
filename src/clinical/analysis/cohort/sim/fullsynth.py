"""Pure simulation only. Dispatch deterministic pairs to single-thread workers."""
from engine import *
from pathlib import Path
import json,concurrent.futures as cf
here=Path(__file__).parent
cache={}
def chunk(z):
 h,s,e=z
 if h not in cache:cache[h]=design(h)
 D=cache[h];r=[];start=time.perf_counter()
 for b in range(s,e):
  try:
   a,err,di,c=run(D,h,b,verify=b<=20 or b==2000)
   r.append([b,a.tolist(),err,di])
  except (Stop,np.linalg.LinAlgError) as ex:
   if str(ex)=='VERIFY':raise
   r.append([b,None,str(ex),None])
 return (h,s,r,time.perf_counter()-start)
def main():
 start=time.perf_counter();jobs=[(h,s,s+20)for s in range(1,2001,20)for h in [72,24]]
 f=here/'boot.jsonl';w=int(sys.argv[1])
 good={24:0,72:0}
 with f.open('w') as log,cf.ProcessPoolExecutor(w) as pool:
  fs=[pool.submit(chunk,z) for z in jobs]
  for j,v in enumerate(cf.as_completed(fs)):
   h,s,r,elapsed=v.result()
   good[h]+=sum(x[1] is not None for x in r)
   log.write(json.dumps([h,s,r,elapsed])+'\n');log.flush()
   if j<3 or (j+1)%10==0:print(j+1,h,s,round(elapsed,3),round(time.perf_counter()-start,3),flush=True)
  for h in [72,24]:
   j=2000
   while good[h]<2000 and j<2100:
    j+=1
    _,s,r,dt=pool.submit(chunk,(h,j,j+1)).result()
    log.write(json.dumps([h,s,r,dt])+'\n')
    good[h]+=int(r[0][1] is not None)
   failure(j-good[h],j,True)
 elapsed=time.perf_counter()-start
 (here/'runtime.json').write_text(json.dumps({'workers':w,'wall':elapsed}))
 print('DONE',elapsed,flush=True)
if __name__=='__main__':main()
