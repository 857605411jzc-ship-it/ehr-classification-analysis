"""Stress first 100 fixed-design replicates at twice as many iterations."""
from fullsynth import *
from combine import read
def check(bh):
 b,h=bh
 if h not in cache:cache[h]=design(h)
 return [h,b,run(cache[h],h,b,cycles=40)[0].mean(0)[8]]
if __name__=='__main__':
 start=time.perf_counter();old=read('boot.jsonl');d={24:[],72:[]}
 with cf.ProcessPoolExecutor(4)as pool:
  for h,b,v in pool.map(check,[(i,h)for i in range(1,101)for h in [72,24]]):
   d[h].append(v-np.array(old[h][b][0]).mean(0)[8])
 out={h:[len(z),float(np.mean(z)),float(np.median(abs(np.array(z)))),float(max(abs(np.array(z))))]for h,z in d.items()}
 out['wall']=time.perf_counter()-start
 (here/'cycles.json').write_text(json.dumps(out,indent=2))
 print(out)
