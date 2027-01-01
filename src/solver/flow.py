"""Reference transitions from permitted aggregate counts."""
from pathlib import Path
from copy import deepcopy
import argparse,hashlib,json,sys

import exact

ROOT=Path(__file__).resolve().parent
V='bridge-1.0'
K=('reference','positive','unrecorded','ineligible')
class Stop(ValueError):pass
def require(flag,reason):
    if not flag:raise Stop(reason)
def read(f):
    return json.loads(Path(f).read_text(encoding='utf-8-sig'),object_pairs_hook=exact.strict_pairs)
def dump(f,x):
    with Path(f).open('x',encoding='utf-8') as h:
        json.dump(x,h,ensure_ascii=False,indent=2,allow_nan=False)
        h.write('\n')
def envelope(d,A,B,origin):
    return dict(version=V,scope=origin,source_base_confirmed=True,same_target=True,
                eligibility_aligned=True,origin_and_reuse_permitted=True,
                reference=A,alternative=B,structural_zeros={},problem=d)
def certify(env):
    keys={'version','scope','source_base_confirmed','same_target','eligibility_aligned',
          'origin_and_reuse_permitted','reference','alternative','structural_zeros','problem'}
    require(set(env)==keys and env['version']==V,'Unknown contract')
    require(env['scope'] in ['approved-public-aggregate','fixed-synthetic-summary','study-aggregate'],'Unauthorized scope')
    require(all(env[x] is True for x in ['source_base_confirmed','same_target','eligibility_aligned','origin_and_reuse_permitted']),'Unresolved provenance, permissions or denominator')
    d=env['problem']
    exact.construct(d)
    r,c=d['shape']
    for j,a,k in [(r,env['reference'],d['row']),(c,env['alternative'],d['keep'])]:
        require(type(a)==list and len(a)==len(set(a))==j and set(a)<=set(K) and a[k]=='reference' and 'positive' in a,'Unknown state semantics or direction')
    require(d['N']>=11,'Small base blocked')
    zeros=env['structural_zeros']
    require(type(zeros) is dict,'No zero dictionary')
    for key,why in zeros.items():
        require(len(exact.ixset(key,r,c))==1 and d.get('counts',{}).get(key)==0 and why in ['nested-definition','mutually-exclusive'],'Unsupported structural zero')
    for key,v in d.get('counts',{}).items():
        if type(v) is list:
            require(v[0]>=11,'Small count interval blocked')
        elif v==0:
            require(key in zeros,'Zero requires a documented structural justification')
        else:require(v>=11,'Small disclosed count blocked')
    return d

def read_mode(env):
    """Reader uses only aggregate constraints. Return summary, not extremal microtables."""
    d=certify(env)
    from certify import reduce_union
    z=exact.solve(reduce_union(d))
    if z['status']=='CONFLICT':
        return {'status':'CONFLICT','advice':'Incompatible counts or definitions.'}
    require(z['eligible_reference']=='nonempty','Empty or possibly empty reference')
    require(z['row_bounds'][0]>=11,'Potentially small original reference')
    # Suppress forced small counts unless the zero is structural.
    n,N,c,eq,ineq,vec=exact.construct(d)
    for i in range(d['shape'][0]):
        for j in range(c):
            key=f'{i},{j}'
            if key not in env['structural_zeros']:
                v=vec(key)
                w=exact.optimize(n,N,ineq,exact.flip(v))
                require(w is not None and exact.dot(v,w)>=11,'Forced small cell or unexplained zero')
    ans={k:v for k,v in z.items() if k!='certificates'}
    # Identify the direction separately from the full row.
    from certify import certify as certificate
    sol=certificate(d)
    require(sol['whole']['k']==z['minimum_target_cells'] and sol['bounds']==list(z['cells'].values()),'Inconsistent bounds')
    ans['minimum_direction_only']=sol['direction']['k']
    ans['direction_column_choices']=sol['direction']['optimal']
    ans['order']=env['alternative']
    ans['guarantee']='All feasible tables, additional exact target-row cells only'
    return ans

def bridge(a):
    """Convert the state order to row and column indices."""
    require(a['synthetic'] is True and a['config']['synthetic'] is True,'No real records')
    m=a['matrix'];coding=a['config']['coding']
    require(len(m)==3 and all(len(v)==3 for v in m),'Bad matrix')
    require(all(type(x)==int and x>=0 for v in m for x in v),'Invalid count')
    require(sum(map(sum,m))==a['n'],'Denominator mismatch')
    s=list(map(sum,m));t=list(map(sum,zip(*m)))
    for j,g in [(1,'reference'),(2,'high')]:
        q=a['change'][g]
        require((q['nA'],q['nB'],q['both'],q['union'])==(s[j],t[j],m[j][j],s[j]+t[j]-m[j][j]),'Flow totals mismatch')
    def axis(mode,totals):
        require(mode in ('three','binary_observed'),'Ambiguous missing state')
        if mode=='binary_observed':
            require(totals[0]==0,'Records missing on a fully observed axis')
            return [1,2]
        return [0,1,2]
    I=axis(coding['A'],s);J=axis(coding['B'],t)
    names=['unrecorded','reference','positive']
    a0=[names[i] for i in I];b0=[names[j] for j in J]
    require(s[1]>0,'Empty reference')
    require(all(m[i][j]>=11 for i in I for j in J),'Count below threshold or unsupported zero')
    d=dict(authorization='unrestricted-aggregate',suppression=False,shape=[len(I),len(J)],N=a['n'],row=I.index(1),keep=J.index(1),counts={**{'r'+str(i):s[x] for i,x in enumerate(I)},**{'c'+str(j):t[x] for j,x in enumerate(J)}},percent=[])
    return envelope(d,a0,b0,'fixed-synthetic-summary'),[m[1][j]for j in J]

def author_mode(a):
    req,target=bridge(a)
    before=read_mode(req)
    require(before['status']!='CONFLICT','Unexpected input conflict')
    after_req=deepcopy(req);d=after_req['problem']
    for key in before['repair_sets'][0]:
        d['counts'][key]=target[int(key.split(',')[1])]
    after=read_mode(after_req)
    require(after['status']=='UNIQUE' and list(after['cells'].values())==[[x,x] for x in target],'Repaired target not verified')
    return req,after_req,before,after

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode', required=True)
    q=sub.add_parser('reader')
    q.add_argument('aggregate',type=Path)
    q=sub.add_parser('author')
    q.add_argument('summary',type=Path)
    q.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    if args.mode=='reader':
        answer=read_mode(read(args.aggregate))
        print(json.dumps(answer,indent=2))
        return 3 if answer['status']=='CONFLICT' else 0
    a=read(args.summary)
    req,post,bef,end=author_mode(a)
    args.out.mkdir(exist_ok=False)
    for name,x in [('base',req),('expanded',post),('initial',bef),('final',end)]:
        dump(args.out/(name+'.json'),x)
    return 0
if __name__=='__main__':
    try:code=main()
    except (ValueError,TypeError,KeyError,RuntimeError,OverflowError,IndexError,OSError) as err:
        print('STOP:',str(err) if isinstance(err,Stop) else 'Invalid or uncertified input, or output already exists',file=sys.stderr);code=2
    raise SystemExit(code)
