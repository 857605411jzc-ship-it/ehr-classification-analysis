from pathlib import Path
import json,hashlib,zipfile,csv,io
h=Path(__file__).parent.resolve();w=h.parent;o=w.parent/'outputs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
paths=[*sorted((h/'process').glob('*.py')),*sorted((h/'base').glob('*.py')),*sorted((h/'sim').glob('*.py')),w/'sources/check/independent.py',w/'sources/outputevents_to_loinc.csv']
assert len(paths)>=25
def rel(p):return p.relative_to(w).as_posix()
codes={rel(p):sha(p)for p in paths}
(h/'scripts.sha256').write_bytes(''.join(v+'  '+k+'\n' for k,v in codes.items()).encode())
(h/'manifest.json').write_text(json.dumps(codes,indent=2))
pr=json.loads((h/'process/reconciliation.json').read_text(encoding='utf8'))
z=json.loads((h/'base/baseline.json').read_text(encoding='utf8'))
with (h/'checks_all.tsv').open('w',newline='',encoding='utf-8-sig') as f:
 a=csv.writer(f,delimiter='\t',lineterminator='\n')
 a.writerow(['layer','block','rows','cols','failed','max_abs','sql_sha256','python_sha256'])
 for k,v in pr['tables'].items():
  assert v['sql_sha256']==v['py_sha256'] and not v['different_rows']
  a.writerow(['process',k,v['rows'],v['columns'],0,v['max_abs_diff'],v['sql_sha256'],v['py_sha256']])
 for r in list(csv.reader((h/'base/checks.tsv').open(),delimiter='\t'))[1:]:
  assert r[-1]==r[-2] and int(r[3])==0 and float(r[4])<=1e-8
  a.writerow(['baseline',*r])
 for k,s in z['sets'].items():
  for t,v in s['thresholds'].items():
   assert v['sha256'][0]==v['sha256'][1]
   a.writerow(['member_ID_digest',k+' q='+t,v['n'],1,0,0,*v['sha256']])
(h/'requirements.txt').write_bytes(b'numpy==2.2.6\nscipy==1.15.3\nduckdb==1.4.4\n')
if __name__=='__main__':print(len(paths),sha(h/'scripts.sha256'),sha(h/'checks_all.tsv'))
