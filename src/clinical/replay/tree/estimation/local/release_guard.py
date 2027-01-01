"""Local authorization and source integrity."""
from pathlib import Path
from hashlib import sha256
import json,os,datetime
def matches_reference(count):
    work=Path(__file__).resolve().parents[2]/'work'
    x=json.loads((work/'cohort/base/baseline.json').read_text('utf8'))['diagnostics']
    vec={s:{k:v for k,v in a.items()if type(v)==int and v>=11}for s,a in x.items()}
    payload=json.dumps([vec,int(count)],sort_keys=True,ensure_ascii=True,separators=(',',':')).encode('ascii')
    return sha256(b'grv/release/aggregate-preflight/v1\0'+payload).hexdigest()=='a6bf62cc000a3fa6cea7daf5b0571e2f621e8cb07108a5ecf6c8107b03d62010'
def local_session():
    home=Path(__file__).resolve().parents[2]
    path=home/'session.json'
    if os.environ.get('GRV_REPLAY_AUTH')!='I_ACCEPT_LOCAL_DUA_USE':raise PermissionError('Private run not authorized.')
    session=json.loads(path.read_text(encoding='utf8'))
    if session['kind']!='authorized independent replay' or not session['controlled_data_permission_confirmed']:raise ValueError('Invalid local scope')
    if session['run_token']!=os.environ['GRV_REPLAY_TOKEN']:raise ValueError('Session changed')
    return session
def preflight(verify_dir):
    started=datetime.datetime.now(datetime.timezone.utc).isoformat()
    local_session()
    home=Path(__file__).resolve().parents[2]
    release=Path(os.environ['GRV_SNAPSHOT']).resolve().parent
    if home==release or not (release/'SHA256SUMS').is_file():raise RuntimeError('Require original read-only release')
    lines=[]
    for line in (release/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        digest,rel=line.split('  ',1)
        if sha256((release/rel).read_bytes()).hexdigest()!=digest:raise RuntimeError('Release changed')
        key=rel
        if rel.startswith('analysis/'):key='work/'+rel[len('analysis/'):]
        elif rel.startswith('replay/tree/'):key=rel[len('replay/tree/'):]
        else:continue
        if sha256((home/key).read_bytes()).hexdigest()!=digest:raise RuntimeError('Copied source changed')
        lines.append(key+'\t'+digest+'\n')
    if len(lines)<26:raise RuntimeError('Insufficient inventory')
    (verify_dir/'preflight.tsv').write_bytes(''.join(lines).encode('utf8'))
    (verify_dir/'check.json').write_text(json.dumps({'scope':'local analysis','start':started,'sources':len(lines),'end':datetime.datetime.now(datetime.timezone.utc).isoformat()}),encoding='utf8')
