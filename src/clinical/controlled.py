"""Clinical analysis with authorized local input files. Default: display the plan."""
import sys,os,argparse,datetime,json,hashlib,subprocess,secrets,shutil,importlib.metadata
from pathlib import Path
from replay import chain
from verify_bundle import EXTERNAL,MAP_SHA
from verify_bundle import verify
base=Path(__file__).resolve().parent
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ensure_folder(q):
    if q.exists() or q.is_symlink() or not q.parent.is_dir():raise ValueError('Use a new work directory under an existing protected parent.')
def guard(m,e,w):
    if not m or not e or not w:raise ValueError('All three locations required for authorized replication')
    m,e,w=map(lambda x:Path(x).expanduser().resolve(),(m,e,w))
    bases=[base,m,e,w]
    if any(p==q or p.is_relative_to(q) or q.is_relative_to(p) for j,p in enumerate(bases)for q in bases[:j]):raise ValueError('Repository, two data directories and private destination must be separate.')
    if any("'" in str(p)or any(c in str(p)for c in '\n\r*?[]')for p in bases):raise ValueError('Avoid quotes, newlines or glob characters in paths.')
    ensure_folder(w)
    if m.name!='MIMIC4_Data':raise ValueError('Pass the directory named MIMIC4_Data that directly contains hosp and icu.')
    for root,names in [(m,chain.MIMIC),(e,chain.EICU)]:
        if any(not(root/n).is_file() for n in names):raise ValueError('Missing an input. Check the raw file list in the plan.')
    if sys.version_info[:3]!=(3,13,17):raise RuntimeError('Use the pinned CPython release')
    for name,version in [('duckdb','1.4.4'),('numpy','2.2.6'),('scipy','1.15.3')]:
        if importlib.metadata.version(name)!=version:raise RuntimeError('Use the pinned dependencies')
    return m,e,w
def prepare(w):
    w.mkdir(mode=0o700,exist_ok=False)
    for d in ['tmp','logs','process_checks/checks','time_windows/checks','estimation/verify','crosschecks/verification','crosschecks/private']:
        (w/d).mkdir(parents=True,exist_ok=False)
    for short,k in chain.locations(base).items():
        p=w/short
        p.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(base/k,p)
        if digest(p)!=digest(base/k):raise RuntimeError('Source staging mismatch')
def clean_env(w):
    remove={'ICU_ROOT','ICU_HOME','GRV_SOURCES','GRV_WORK','GRV_SNAPSHOT','GRV_PRIVATE','MIMIC_DUCKDB_CONCEPTS','PYTHONPATH','PYTHONHOME','PYTHONSAFEPATH','PYTHONOPTIMIZE','PYTHONSTARTUP','GRV_STAGE11_DIR','GRV_PERMITTED_PROCESS','GRV_PROCESS_OUTPUT'}
    e={k:v for k,v in os.environ.items()if k.upper() not in remove and not k.upper().startswith('GRV_')}
    e.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',MPLCONFIGDIR=str(w/'tmp'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',TEMP=str(w/'tmp'),TMP=str(w/'tmp'),TMPDIR=str(w/'tmp'))
    return e
def command(task,w,e):
    dest=w/task.path
    pars=[{'{EICU}':str(e),'{WORK}':str(w)}.get(s,s)for s in task.arguments]
    return [sys.executable,'-B','-X','utf8',str(dest),*pars]
def record(p,d):
    with p.open('x',encoding='utf8')as f:json.dump(d,f,indent=1)
def run(m,e,w,mapping):
    if not mapping or mapping.is_symlink() or not mapping.is_file() or mapping.resolve().is_relative_to(base):
        raise ValueError('Provide an external mapping file.')
    if digest(mapping)!=MAP_SHA:raise ValueError('Mapping checksum mismatch')
    prepare(w)
    target=w/'work'/EXTERNAL.split('/',1)[1]
    shutil.copyfile(mapping,target)
    if digest(target)!=MAP_SHA:raise ValueError('Mapping copy failed')
    env=clean_env(w)
    token=secrets.token_hex(16)
    record(w/'session.json',{'kind':'authorized independent replay','controlled_data_permission_confirmed':True,'run_token':token,'accepted_utc':now()})
    env.update(ICU_ROOT=str(m.parent),GRV_SOURCES=str(w/'work/sources'),GRV_WORK=str(w/'work'),GRV_SNAPSHOT=str(base/'analysis'),GRV_REPLAY_AUTH='I_ACCEPT_LOCAL_DUA_USE',GRV_REPLAY_TOKEN=token,MIMIC_DUCKDB_CONCEPTS=str(base/'vendor/concepts_duckdb'))
    for j,t in enumerate(chain.plan(),1):
        native=env.copy()
        if t.path=='work/ruleset/physio.py':native['PYTHONPATH']=str(w/'work/sources')
        path=w/t.path
        print(j,t.label,path.name,flush=True)
        tag='%02d'%j
        with (w/'logs'/(tag+'.log')).open('xb') as stream:
            r=subprocess.run(command(t,w,e),env=native,cwd=path.parent,stdout=stream,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL)
        if r.returncode or any(not(w/f).is_file() for f in t.checks):raise RuntimeError('Execution failed at step '+tag+'. See local logs.')
        if t.path.endswith('/bundle.py')and (w/'work/cohort/scripts.sha256').read_bytes()!=(base/'analysis/core.sha256').read_bytes():raise RuntimeError('Runtime source manifest mismatch')
        if t.path.endswith('/local/tally.py'):
            script=w/'estimation/local'
            with (w/'logs/recheck.log').open('xb')as out:
                subprocess.run([sys.executable,'-X','utf8','-B','-c',"from pathlib import Path;from release_guard import preflight;preflight(Path.cwd().parent/'verify')"],check=True,cwd=script,env=native,stdout=out,stderr=subprocess.STDOUT)
        record(w/'logs'/(tag+'.json'),dict(step=j,entry=t.path,utc=now(),source=digest(path),checks=list(t.checks)))
    verify()
    record(w/'completion.json',dict(finished=now(),steps=len(chain.plan()),source=digest(base/'SHA256SUMS')))
    print('Complete.')
    
def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--plan',action='store_true',help='Show commands and inputs only. Default.')
    mode.add_argument('--authorized-run',action='store_true',help='Run locally with clinical and outcome authorization.')
    p.add_argument('--mapping',type=Path,help='External, locally licensed CSV.')
    p.add_argument('--mimic',type=Path)
    p.add_argument('--eicu',type=Path)
    p.add_argument('--work',type=Path)
    p.add_argument('--confirm-license-and-outcome-authorization',action='store_true')
    a=p.parse_args(argv)
    if not __debug__:raise RuntimeError('Assertions required')
    files=verify()
    loc=chain.locations(base)
    assert all(t.path in loc for t in chain.plan())
    assert all(k in files for k in loc.values())
    for line in (base/'analysis/core.sha256').read_text().splitlines():
        checksum,key=line.split('  ')
        assert checksum==(MAP_SHA if 'analysis/'+key==EXTERNAL else files['analysis/'+key])
    if not a.authorized_run:
        print('MIMIC-IV v3.1:',*chain.MIMIC)
        print('eICU-CRD v2.0:',*chain.EICU)
        print('Mapping:',Path(EXTERNAL).name,MAP_SHA)
        for j,t in enumerate(chain.plan(),1):print(j,t.label,t.path,*t.arguments)
        return
    if not a.confirm_license_and_outcome_authorization:raise PermissionError('Authorization flag required')
    run(*guard(a.mimic,a.eicu,a.work),a.mapping)
if __name__=='__main__':main()
