from common import *
import subprocess,shutil,gzip
def run():
 assert sys.flags.dont_write_bytecode and not (P/'outcome.npz').exists()
 from release_guard import local_session,preflight
 reg=local_session()
 assert reg['kind']=='authorized independent replay'
 assert len(read(A/'rehydration.json')['blocks'])==124 and read(A/'design.json')['membership']=='all exact'
 data=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data/hosp/admissions.csv.gz'
 with gzip.open(data,'rt',encoding='utf-8-sig') as fh:
  fields=next(csv.reader(fh))
 assert all(fields.count(k)==1 for k in ['subject_id','hadm_id','hospital_expire_flag','deathtime'])
 con=duckdb.connect(':memory:',config={'threads':1})
 con.execute("CREATE TEMP TABLE cohort AS SELECT pid::BIGINT pid, hadm::BIGINT hadm, land24::INT l24, land72::INT l72 FROM read_csv(?,header=true,all_varchar=true)",[str(P/'process_sql.csv')])
 assert con.execute('SELECT count(*),count(distinct pid),count(distinct hadm) FROM cohort').fetchone()==(10762,10762,10762)
 q="""SELECT c.pid,c.l24,c.l72,c.pid=a.subject_id::BIGINT AS ok,try_cast(a.hospital_expire_flag AS INTEGER) AS flag, a.deathtime IS NOT NULL AS present
 FROM cohort AS c LEFT JOIN read_csv(?,header=true,all_varchar=true,delim=',',sample_size=2048) a ON c.hadm=a.hadm_id::BIGINT ORDER BY c.pid"""
 preflight(A)
 pins()
 for name in ['check.json','preflight.tsv']:shutil.copyfile(A/name,A/('before_'+name))
 record=dict(sha256=sha(Path(__file__)),sha_common=sha(O/'common.py'),preflight=sha(A/'before_preflight.tsv'),design=sha(A/'design.json'),registered=now(),reader_scope=reg['kind'],key='hadm_id',end_point='hospital_expire_flag',join_count_planned=1)
 with (A/'bridge_registry.json').open('x') as f:json.dump(record,f,indent=1)
 with (A/'first_call.txt').open('x') as f:
  start=now()
  assert dt.datetime.fromisoformat(start)>dt.datetime.fromisoformat(reg['accepted_utc'])
  f.write(start);f.flush();os.fsync(f.fileno())
 launch=now()
 rows=con.execute(q,[str(data)]).fetchall()
 end=now();con.close()
 assert len(rows)==10762 and all(i[3] and i[4] in [0,1]for i in rows)
 mat=np.array(rows,dtype=np.int64)
 assert np.all(np.diff(mat[:,0])>0)
 y=mat[:,4].astype(float);mismatch=mat[:,4]!=mat[:,5]
 np.savez(P/'outcome.npz',y=y,mismatch=mismatch)
 out=dict(armed=start,first_join_call=launch,end=end,local_preflight_before_join=True,keys_unique=True,flags_complete=True,subject_matched=True,join_count=1,records=len(y),conflicts_match_blind=matches_reference(int(mismatch.sum())),landmarks={})
 for i,h,n,b in [(1,24,9845,2448),(2,72,7628,1898)]:
  a=np.load(P/f'design_{h}.npz')
  mask=a['mask']
  assert np.array_equal(mat[:,i],mask)
  out['landmarks'][h]=dict(N=int(mask.sum()),deaths=int(y[mask].sum()),budget_match=(mask.sum()==n and y[mask].sum()==b),conflict_present=bool(mismatch[mask].any()),conflict_in_support=[bool((j&mismatch[mask]).any()) for j in a['targets']])
 out['pass']=bool(out['conflicts_match_blind'] and all(z['budget_match']for z in out['landmarks'].values()))
 dump(A/'bridge.json',out)
 print(out)
 assert out['pass']
if __name__=='__main__':run()
