from fit import *
def run():
 groups=read(T/'profile.json')
 checks=read(T/'cells.json')
 report={}
 for h in (72,24):
  f,x,V,L,y,X,targets,lim,*_=get(h)
  assert len(y)==[9845,7628][h==72]
  cells={}
  for i,label in enumerate(['R','D']):
   for j in (1,2):
    p=L[:,i]==j
    r=y[p]
    assert min(r.sum(),len(r)-r.sum())>=20
    cells[label+str(j)]=[len(r),int(r.sum()),int(len(r)-r.sum())]
  if h==72:
   for z,k in [(1,'R2'),(2,'D2')]:
    assert all(cells[k][i]==groups[0][attr]+groups[z][attr]for i,attr in enumerate(['n','events','nonevents']))
   assert sum(r['events']for r in groups[:4])==1898
   assert sum(r['events']for r in groups[4:])==groups[3]['events']
  gate={k:min(r[1:])>=20 for k,r in checks[str(h)].items()}
  assert all(gate.values())
  report[h]=dict(full_landmark_observed=cells,support_gates=gate)
 dump(T/'margins.json',report)
if __name__=='__main__':run()
