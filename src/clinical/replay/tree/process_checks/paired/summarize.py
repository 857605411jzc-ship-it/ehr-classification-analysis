"""Aggregate only after patient concordance. Statistical pass rechecks DuckDB against Python."""
from phen import *
from collections import Counter
from itertools import combinations
from math import sqrt
C=D/'checks'
AUX=['age','male','hours','postop','vent','pressor','sed','op','mb','hr','cr','plt']
MULTI=[('unit',range(1,6)),('era',range(1,6)),('cc',range(4))]
FIELDS=AUX+[k+str(i) for k,rng in MULTI for i in rng]
EXTRA=['cci','loghours','logcr','logplt','mb_na','hr_na','cr_na','plt_na','vobs','mobs']
BI=set(FIELDS+EXTRA)-set('age hours mb hr cr plt cci loghours logcr logplt'.split())
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name,data):
    fp=C/(name+'.csv')
    with fp.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
def accept():
    j=json.loads((A/'process/reconciliation.json').read_text())['tables']
    bl=json.loads((A/'base/baseline.json').read_text())['validation']
    r=[]
    for tag in ['cohort','process','coverage']:
        p,q=[P/(tag+'_'+s+'.csv') for s in ('sql','py')]
        assert sha(p)==sha(q)==j[tag]['sql_sha256']==j[tag]['py_sha256'],tag
        r.append(dict(name=tag,n=10762,cols=len(next(csvrows(tag+'_py'))),mismatches=0,shaSQL=sha(p),shaPY=sha(q),pinned=True))
    for tag in ['profile','chart','labs','therapy']:
        p,q=[P/(tag+'_'+s+'.csv') for s in ('sql','py')]
        l,b=rows(p),rows(q)
        assert len(l)==len(b)==10762
        fail=0;diff=0
        for a,z in zip(l,b):
            assert a.keys()==z.keys()
            for k in a:
                if a[k]!=z[k]:
                    if k in ('icu_hours','mb','hr','cr','plt','mb_nn','hr_nn','cr_nn','plt_nn') and a[k] and z[k]:
                        diff=max(diff,abs(float(a[k])-float(z[k])))
                    else:fail+=1
        assert fail==0 and diff<=1e-8,tag
        assert [sha(p),sha(q)]==bl[tag]['source_sha256'],tag
        r.append(dict(name=tag,n=10762,cols=len(l[0]),mismatches=0,shaSQL=sha(p),shaPY=sha(q),pinned=True))
    l=list(csvrows('phen_sql'));b=list(csvrows('phen_py'))
    assert len(l)==len(b)==10762
    fail=Counter();digest=[]
    def canonical(a):
        return ['NA' if not a[k] else str(Dec(a[k]).normalize()) for k in l[0]]
    for a,z in zip(l,b):
        assert a.keys()==z.keys()
        dif=[k for k in a if (a[k]=='')!=(z[k]=='') or (a[k] and z[k] and Dec(a[k])!=Dec(z[k]))]
        fail.update(dif)
    print('phen discrepancies',dict(fail),flush=True)
    assert not fail
    for data in (l,b):
        h=hashlib.sha256()
        for row in data:h.update((','.join(canonical(row))+'\n').encode('ascii'))
        digest.append(h.hexdigest())
    assert digest[0]==digest[1]
    r.append(dict(name='deep_phen',n=10762,cols=len(l[0]),mismatches=0,shaSQL=digest[0],shaPY=digest[1],pinned=False))
    dump('reconciliation',r)
def pybase():
    covs={}
    for tag in ['profile','chart','labs','therapy']:
        for a in csvrows(tag+'_py'):covs.setdefault(a['pid'],{}).update(a)
    def num(x):return float(x) if x else None
    def get(pid):
        row=covs[pid]
        f=lambda k:num(row[k])
        anyflag=lambda s:int(any(row[k]=='1' for k in s.split()))
        v=dict(age=f('age'),male=int(row['sex']=='M'),hours=f('icu_hours'),postop=anyflag('pacu received operated'),
               vent=anyflag('device invasive'),pressor=f('pressor'),sed=f('sedative'),op=f('opioid'),
               vobs=anyflag('vent_src device_obs'),mobs=f('med_src'),cci=f('cci'),cc=int(row['histcat']),
               unit=int(row['pre_u5']),era=('2008 - 2010','2011 - 2013','2014 - 2016','2017 - 2019','2020 - 2022').index(row['era'])+1)
        for name in ('mb','hr','cr','plt'):v[name]=f(name);v[name+'_na']=int(v[name] is None)
        for name in ('cr','plt'):v['log'+name]=math.log(v[name]) if v[name] else None
        v['loghours']=math.log1p(v['hours'])
        for name,rg in MULTI:
            for i in rg:v[name+str(i)]=int(v[name]==i)
        return v
    records=[]
    for a in csvrows('phen_py'):
        x={k:num(v) for k,v in a.items()}
        x.update(get(a['pid']))
        x['pgrp']=0 if (x['daily'] or 0)<=300 else 1 if x['peak']>300 else 2 if x['peak']>200 else 3
        x['active']=sum(x['dursec']>i*86400 for i in range(3))
        x['sampled']=sum(x['d'+str(i)]>0 for i in range(3))
        x['vmt']=int(x['em'] or x['app']);x['rate']=x['r_n']/x['active']
        x['fhrs']=x['feedsec']/3600;x['ehours']=x['dursec']/3600
        x['frel']=100*x['feedsec']/x['dursec']
        x['onset']=x['trg']/3600 if x['trg'] is not None else None
        x['span']=x['spansec']/3600 if x['spansec'] is not None else None
        x['saved']=x['land'] and x['lr']>0
        records.append(x)
    return records
def sqlbase(db):
    q=db.execute
    for k in ['phen','profile','therapy','labs','chart']:
        q(f"create temp table q_{k} as select * from read_csv_auto('{(P/(k+'_sql.csv')).as_posix()}', sample_size=-1)")
    di=','.join('('+k+'='+str(i)+')::int '+k+str(i) for k,rg in MULTI for i in rg)
    q(f"""create temp table data as with base as (select a.*,b.age,(sex='M')::int male,icu_hours as hours,pre_u5 as unit,
       ((substr(b.era,1,4)::int-2008)//3+1) era,histcat cc,cci,greatest(pacu,received,operated) postop,
       greatest(device,invasive) vent,pressor,sedative sed,opioid op,mb,hr,cr,plt,greatest(vent_src,device_obs) vobs,med_src mobs,
       (mb is null)::int mb_na,(hr is null)::int hr_na,(cr is null)::int cr_na,(plt is null)::int plt_na,
       ln(1+icu_hours) loghours,ln(cr) logcr,ln(plt) logplt,
       case when daily>300 then case when peak>300 then 1 when peak>200 then 2 else 3 end else 0 end pgrp,
       (dursec+86399)//86400 active,(d0>0)::int+(d1>0)::int+(d2>0)::int sampled,
       greatest(em,app) vmt,feedsec/3600 fhrs,dursec/3600 ehours,100.0*feedsec/dursec frel,trg/3600 onset,spansec/3600 span,
       ((land=1) and lr>0)::int saved
       from q_phen a join q_profile b using(pid) join q_therapy using(pid) join q_labs using(pid) join q_chart using(pid))
       select *,r_n/active as rate,{di} from base""")
    assert q('select count(distinct pid) from data').fetchone()==(10762,)
def groupdefs():
    g={}
    def add(k,s,f):g[k]=(s,f)
    add('All','true',lambda x:True);add('Land','land=1',lambda x:x['land']==1)
    add('Same','shift_y=0',lambda x:x['shift_y']==0)
    for k in range(1,4):add('P'+str(k),'pgrp='+str(k),lambda x,k=k:x['pgrp']==k)
    add('Day300','daily>300',lambda x:(x['daily'] or 0)>300)
    add('Rref','r=1',lambda x:x['r']==1); add('Dref','d=1',lambda x:x['d']==1)
    add('Rex','r=1 and d!=1',lambda x:x['r']==1 and x['d']!=1);add('Dex','d=1 and r!=1',lambda x:x['d']==1 and x['r']!=1)
    add('Fake','fake=1',lambda x:x['fake']==1)
    add('Rplus','r=1 or fake=1',lambda x:x['fake']==1 or x['r']==1)
    add('Rhi','r=2',lambda x:x['r']==2);add('Dhi','d=2',lambda x:x['d']==2)
    for label,r,d,z,f in [('W','r','d','true',lambda x:True),('L','lr','ld','land=1',lambda x:x['land']==1),('T','r','d','land=1',lambda x:x['land']==1)]:
        for lab,u,v in [('ro',1,0),('do',0,1),('hh',1,1),('nn',0,0)]:
            add(label+lab,f'{z} and {r}'+('=2' if u else '<2')+f' and {d}'+('=2' if v else '<2'),
                lambda x,r=r,d=d,u=u,v=v,f=f:f(x) and (x[r]==2)==bool(u) and (x[d]==2)==bool(v))
    for i in range(1,6):
        add(f'U{i}',f'unit={i}',lambda x,i=i:x['unit']==i)
        add(f'NotU{i}',f'unit!={i}',lambda x,i=i:x['unit']!=i)
        for pref,clause,fn in [('E','true',lambda x:True),('S','shift_y=0',lambda x:x['shift_y']==0),('H','land=1',lambda x:x['land']==1)]:
            p=pref+str(i);s=f'era={i} and {clause}';f=lambda x,i=i,fn=fn:x['era']==i and fn(x)
            add(p,s,f)
            add(p+'y',s+' and r>0',lambda x,f=f:f(x) and x['r']>0)
            add(p+'n',s+' and r=0',lambda x,f=f:f(x) and x['r']==0)
        for j in range(1,6):
            add(f'E{i}U{j}',f'era={i} and unit={j}',lambda x,i=i,j=j:x['unit']==j and x['era']==i)
    add('NonSurg','unit not in (2,3)',lambda x:x['unit'] not in [2,3])
    add('CoreNoPost','postop=0',lambda x:x['postop']==0)
    return g

def defstats():
    out={}
    def flag(k,s,f):out[k]=(s,f)
    for k in ['r','d']:
        flag(k+'seen',k+'>0',lambda x,k=k:x[k]!=0)
        flag(k+'hi',k+'=2',lambda x,k=k:x[k]==2)
        flag(k+'lo',k+'=1',lambda x,k=k:x[k]==1)
    for k,v in [('high',2),('lo',1)]:
        flag(k+'both',f'r={v} and d={v}',lambda x,v=v:x['r']==x['d']==v)
        flag(k+'any',f'r={v} or d={v}',lambda x,v=v:v in (x['r'],x['d']))
    flag('discord','(r=2) != (d=2)',lambda x:(x['r']==2)^(x['d']==2))
    flag('missdisc','(r=0 and d=2) or (r=2 and d=0)',lambda x:x['r']+x['d']==2 and x['r']!=x['d'])
    flag('day','daily>300',lambda x:x['pgrp']>0)
    flag('pure','daily>300 and peak<=200',lambda x:x['pgrp']==3)
    flag('dilute','daily>300 and peak<=300',lambda x:x['pgrp'] in [2,3])
    flag('zero','fake=1 or daily=0',lambda x:x['daily']==0 or x['fake']==1)
    flag('same','shift_y=0',lambda x:x['shift_y']==0)
    flag('shift3','abs(shift_y)>=3',lambda x:abs(x['shift_y'])>=3)
    for field in ['em','app','vmt','fake','land','postop','vent','pressor','sed','op','tf','td','tk','tu']:
        flag(field,field+'=1',lambda x,field=field:x[field]==1)
    flag('tobs','tx is not null',lambda x:x['tx'] is not None)
    for a,t in [('R',1),('D',2)]:
        flag(a+'first',f'typ={t}',lambda x,t=t:x['typ']==t)
        flag(a+'obs',f'typ={t} and hx is not null',lambda x,t=t:x['typ']==t and x['hx'] is not None)
        flag(a+'drain',f'typ={t} and hd=1',lambda x,t=t:x['typ']==t and x['hd']==1)
    flag('tie','typ=3',lambda x:x['typ']==3)
    for j in range(1,6):flag('u'+str(j),'unit='+str(j),lambda x,j=j:x['unit']==j)
    flag('four','nd>=4',lambda x:(x['nd'] or 0)>=4)
    flag('six','nd>=6',lambda x:(x['nd'] or 0)>=6)
    flag('two','nd=2',lambda x:x['nd']==2)
    flag('three','nd=3',lambda x:x['nd']==3)
    flag('allsmall','nd=sm',lambda x:x['nd'] is not None and x['nd']==x['sm'])
    flag('medsmall','dmed between 60 and 150',lambda x:x['dmed'] is not None and 60<=x['dmed']<=150)
    flag('bothsmall','nd>=4 and dmed between 60 and 150',lambda x:(x['nd'] or 0)>=4 and 60<=x['dmed']<=150)
    flag('midhalf','2*sm>=nd',lambda x:x['nd'] is not None and x['sm']>=x['nd']/2)
    flag('4tohit','ntr>=4',lambda x:(x['ntr'] or 0)>=4)
    flag('lowtrigger','ptr<=200',lambda x:x['ptr'] is not None and x['ptr']<=200)
    flag('peakfirst','trg=peak_t',lambda x:x['trg'] is not None and x['trg']==x['peak_t'])
    flag('laterpeak','trg<peak_t',lambda x:x['peak_t'] is not None and x['peak_t']>x['trg'])
    flag('daypeak','dmax>300',lambda x:(x['dmax'] or 0)>300)
    flag('d0hit','trg<86400',lambda x:x['trg'] is not None and x['trg']<86400)
    flag('roll','peakrol>500',lambda x:(x['peakrol'] or 0)>500)
    flag('feed0','feedsec=0',lambda x:x['fhrs']==0)
    flag('feed0L','feedsec=0 and land=1',lambda x:x['land']==1 and x['fhrs']==0)
    return out
def pct(vals,p):
    n=len(vals)
    if not n:return None
    if n==1:return vals[0]
    z=(n-1)*p
    return vals[math.floor(z)]*(math.ceil(z)-z)+vals[math.ceil(z)]*(z-math.floor(z)) if z!=int(z) else vals[int(z)]
def comp(a,b):
    if a is None or b is None:assert a is None and b is None;return 0
    v=abs(float(a)-float(b))
    assert v<=1e-8 and math.isfinite(v),v
    return v
def process(db,py,sets):
    flags=defstats()
    counts=[];quants=[];aud=[]
    defs=groupdefs()
    for name,(s,p) in defs.items():
        sub=sets[name]
        if name.endswith(('n','y')) and name[0] in 'ESH':continue
        stmt=['count(*)']+[f'countif({cond})' for cond,fn in flags.values()]
        totals=[len(sub)]+[sum(fn(x) for x in sub) for cond,fn in flags.values()]
        vals=db.execute('select '+','.join(stmt)+' from data where '+s).fetchone()
        assert all((i or 0)==j for i,j in zip(vals,totals)),(name,[k for k,(i,j) in enumerate(zip(vals,totals)) if (i or 0)!=j])
        d=dict(zip(['n']+list(flags),totals))
        count_pair={'F':('discord','n'),'oneMinusJ':('discord','highany'),'refJ':('loboth','loany'),'fakepct':('fake','zero'),'purepct':('pure','day'),'Rcov':('rseen','n'),'Dcov':('dseen','n')}
        for key,(u,v) in count_pair.items():d[key]=100*d[u]/d[v] if d[v] else None
        d['bound']=100*(d['Ddrain']/d['Dfirst']-(d['Rdrain']+d['Rfirst']-d['Robs'])/d['Rfirst']) if d['Dfirst']*d['Rfirst'] else None
        fields={'rate':'rate','measrate':'case when r>0 then rate end','fhrs':'fhrs','frel':'frel','lhrs':'case when land=1 then fhrs end','ehours':'ehours','r_n':'r_n'}
        if name in ('P1','P2','P3','Day300'):fields.update({a:a for a in 'nd dmed dmax pos sm ntr ptr atr peak daily span atx onset'.split()})
        expr={k:lambda x,k=k:x[k] for k in fields}
        expr['lhrs']=lambda x:x['fhrs'] if x['land'] else None
        expr['measrate']=lambda x:x['rate'] if x['r']>0 else None
        vals=db.execute('select '+','.join(f'quantile_cont(({v})::double,[.25,.5,.75])' for v in fields.values())+' from data where '+s).fetchone()
        for k,v in zip(fields,vals):
            t=sorted(w for x in sub if (w:=expr[k](x)) is not None)
            u=[pct(t,a) for a in (.25,.5,.75)]
            for a,b in zip(u,v or [None]*3):comp(a,b)
            quants.append(dict(group=name,var=k,n=len(t),q25=u[0],med=u[1],q75=u[2]))
        rec=[x['d'+str(j)] for x in sub for j in range(int(x['active']))]
        for k,l in [('days',rec),('mdays',[i for i in rec if i>0])]:
            sql=db.execute(f"""select count(*), quantile_cont(v::double,[.25,.5,.75]) from (select 
            unnest(list_slice([d0,d1,d2],1,active)) v from data where {s})"""+(' where v>0' if k=='mdays' else '')).fetchone()
            d[k]=len(l)
            assert len(l)==sql[0]
            u=[pct(sorted(l),a) for a in (.25,.5,.75)]
            for a,b in zip(u,sql[1] or [None]*3):comp(a,b)
            quants.append(dict(group=name,var=k,n=len(l),q25=u[0],med=u[1],q75=u[2]))
            d[k+'_med']=u[1]
        counts.append(dict(group=name,**d))
    dump('process',counts);dump('quantiles',quants)
    return counts

def validate(db,python):
    sets={};output=[]
    fields=FIELDS+EXTRA+['unit','era','cc','pgrp','active','sampled','vmt','rate','fhrs','ehours','frel','onset','span']
    vals=db.execute('select pid,'+','.join(fields)+' from data order by pid').fetchall()
    max_gap=0
    for row,vec in zip(python,vals,strict=True):
        assert int(row['pid'])==vec[0]
        for k,b in zip(fields,vec[1:]):max_gap=max(max_gap,comp(row[k],b))
    for key,(s,p) in groupdefs().items():
        sub=[x for x in python if p(x)]
        sq=[x[0] for x in db.execute('select pid from data where '+s+' order by pid').fetchall()]
        pt=[int(x['pid']) for x in sub]
        assert sq==pt,key
        sets[key]=sub
        h=lambda x:hashlib.sha256(''.join(str(i)+'\n' for i in x).encode('ascii')).hexdigest()
        output.append(dict(group=key,n=len(sq),SQL=h(sq),PY=h(pt)))
    dump('membership',output)
    print('Patient checks and memberships OK',len(sets),'max_abs',max_gap,flush=True)
    return sets,max_gap
def contrasts():
    comparisons=[('Rref','Dref'),('Rex','Dex'),('Rref','Fake'),('Rref','Rplus'),('Rhi','Dhi')]
    for k in 'WLT':comparisons+=list(combinations([k+i for i in ['ro','do','hh','nn']],2))
    comparisons+=list(combinations(['P1','P2','P3'],2))
    for k in 'ESH':
        for i in range(1,6):comparisons.append((k+str(i)+'y',k+str(i)+'n'))
    return comparisons
def smds(db,sets):
    fd=FIELDS+EXTRA
    units={};pyout={};sqlout={};gap=0;agg=[]
    def family(k):
        for cat,x in MULTI:
            if k.startswith(cat) and k[-1].isdigit():return cat
        return k
    use=sorted(set(['All','Land','Day300']+[k for a,b in contrasts() for k in (a,b)]))
    for key in use:
        t=sets[key];s=groupdefs()[key][0]
        m=db.execute('select '+','.join(f'count({k}),avg({k}::double),var_samp({k}::double)' for k in fd)+' from data where '+s).fetchone()
        for i,k in enumerate(fd):
            vals=[x[k] for x in t if x[k] is not None];n=len(vals);u=math.fsum(vals)/n if n else None
            v=u*(1-u) if k in BI and n else math.fsum((a-u)**2 for a in vals)/(n-1) if n>1 else None
            size,avg,var=m[3*i:3*i+3]
            assert n==size
            if k in BI and n:var=avg-avg**2
            gap=max(gap,comp(avg,u),comp(v,var))
            pyout[key,k]=(n,u,v);sqlout[key,k]=(size,avg,var)
            agg.append(dict(group=key,variable=k,family=family(k),n=n,denom=len(t),mean=u,SD=None if v is None else sqrt(v)))
    results=[];totals=[]
    selects=[]
    for name in use:
        condition=groupdefs()[name][0]
        selects.append(f"select '{name}' g,"+','.join(f'avg({k}::double) m{k},'+(f'avg({k}::double)*(1-avg({k}::double))' if k in BI else f'var_samp({k}::double)')+f' v{k}' for k in fd)+' from data where '+condition)
    for i in range(0,len(selects),4):
        db.execute(('create temp table mom as ' if i==0 else 'insert into mom ')+' union all '.join(selects[i:i+4]))
    for a,b in contrasts():
        query='select '+','.join(f'(a.m{k}-b.m{k})/nullif(sqrt((a.v{k}+b.v{k})/2),0)' for k in fd)+f" from mom a cross join mom b where a.g='{a}' and b.g='{b}'"
        smval=db.execute(query).fetchone()
        groups={};mags={}
        for k,sm in zip(fd,smval):
            n,u,v=pyout[a,k];nb,ub,vb=pyout[b,k]
            z=(u-ub)*sqrt(2/(v+vb)) if v is not None and vb is not None and v+vb>0 else None
            gap=max(gap,comp(z,sm))
            if k in FIELDS and z is not None:
                mags[k]=abs(z)
                groups[family(k)]=max(abs(z),groups.get(family(k),0))
            results.append(dict(A=a,B=b,variable=k,family=family(k),core=int(k in FIELDS),na=n,nb=nb,meanA=u,meanB=ub,SMD=z,absSMD=abs(z) if z is not None else None))
        r=dict(A=a,B=b,nA=len(sets[a]),nB=len(sets[b]),nfam=len(groups),ncols=len(mags))
        for cut in [10,25,50]:
            r['F'+str(cut)]=sum(w>cut/100 for w in groups.values())
            r['C'+str(cut)]=sum(w>cut/100 for w in mags.values())
        r['top']=max(mags,key=mags.get);r['max']=max(mags.values())
        r['med_family']=stat.median(groups.values())
        totals.append(r)
    dump('profiles',agg);dump('smd',results);dump('smd_summary',totals)
    print(len(results),'SMD rows, maximum numerical gap',gap,flush=True)
    return gap
def standardized(db,sets):
    result=[]
    nochange=[]
    for k in range(1,6):
        sql=db.execute(f"""with wt as (select unit,count(*)/10762 w from data group by 1),
             gr as (select unit,avg((r>0)::int) r,avg((d>0)::int) d,avg((r=2)::int) hi from data where era={k} group by 1)
             select sum(w*r),sum(w*d),sum(w*hi),count(*) from gr join wt using(unit)""").fetchone()
        assert sql[3]==5
        row={'era':k}
        for name,fn,expected in zip(('R','D','Rhigh'),(lambda a:a['r']>0,lambda a:a['d']>0,lambda a:a['r']==2),sql):
            value=0
            for j in range(1,6):
                x=sets[f'E{k}U{j}']
                value+=len(sets[f'U{j}'])/10762*sum(fn(v) for v in x)/len(x)
            comp(value,expected);row[name]=100*value
        result.append(row)
    dump('standardized',result)
def main():
    check();accept()
    db=connect();sqlbase(db)
    py=pybase();sets,gap=validate(db,py)
    process(db,py,sets)
    print('process verified',flush=True)
    err=smds(db,sets);standardized(db,sets)
    assert [len(sets[k]) for k in ['All','Land','Rref','Dref','P1','P2','P3','Fake']]==[10762,7628,6028,1183,544,495,443,3452]
    (C/'verified.json').write_text(json.dumps(dict(n=10762,groups=len(sets),patient_max_gap=gap,smd_moment_max_gap=err,all_counts_exact=True,windows_checks='see windows.py'),indent=1))
    check()
if __name__=='__main__':main()
