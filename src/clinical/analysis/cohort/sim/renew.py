"""Re-estimate support, winsorization limits, knots and imputations. Fixed first 100 pairs."""
from fullsynth import *
def renew(bh):
 b,h=bh
 if h not in cache:cache[h]=design(h)
 try:return [h,b,run(cache[h],h,b,refit=True)[0].tolist()]
 except (Stop,np.linalg.LinAlgError) as ex:return [h,b,str(ex)]
if __name__=='__main__':
 start=time.perf_counter()
 with cf.ProcessPoolExecutor(3)as pool, (here/'renew.jsonl').open('w')as log:
  for j,r in enumerate(pool.map(renew,[(i,h) for i in range(1,101) for h in (72,24)])):
   log.write(json.dumps(r)+'\n');log.flush()
   if (j+1)%20==0:print(j+1,round(time.perf_counter()-start,2),flush=True)
 (here/'renewtime.json').write_text(json.dumps({'wall':time.perf_counter()-start,'workers':3}))
