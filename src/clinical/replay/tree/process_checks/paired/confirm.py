"""Falsification checks on denominators, proportions, and all aggregate claims."""
from summarize import *
def run():
    check()
    db=connect();sqlbase(db);q=db.execute
    py=pybase();tables=[]
    for key,scope,u,v in [('all',False,'r','d'),('land_chart',True,'r','d'),('land_saved',True,'lr','ld')]:
        a=[x for x in py if not scope or x['land']]
        p=Counter((x[u],x[v]) for x in a)
        r={(i,j):k for i,j,k in q(f'select {u},{v},count(*) from data '+('where land=1 ' if scope else '')+'group by 1,2').fetchall()}
        assert p==r
        for level in (1,2):
            n=sum(n for (i,j),n in p.items() if i==level)
            m=sum(n for (i,j),n in p.items() if j==level)
            b=p[level,level];both=n+m-b
            tables.append(dict(data=key,level=level,N=len(a),R=n,D=m,overlap=b,union=both,j=100*b/both))
    dump('denominator',tables)
    sql=q("""select countif(peak_t>trg and (peak_t//86400)=(trg//86400)),
     countif(ptr<=200 and peak>200),countif(trg is not null and (peak_t is null or peak_t>trg)),
     countif(land and feedsec>0),countif(shift_y!=0) from data""").fetchone()
    derived=[sum(x['peak_t'] is not None and x['trg']<x['peak_t']<(int(x['trg']//86400)+1)*86400 for x in py),
             sum(x['ptr'] is not None and x['ptr']<=200 and x['peak']>200 for x in py),
             sum(x['trg'] is not None and x['atx']<=300 for x in py),sum(bool(x['land']) and x['fhrs']>0 for x in py),sum(bool(x['shift_y']) for x in py)]
    assert tuple(derived)==sql
    got={int(x['pid']):float(x['valid_seconds'] or 0) for x in csvrows('coverage_py')}
    assert all(got[int(x['pid'])]==x['feedsec'] for x in py if x['land'])
    fs=lambda p:(P/p).as_posix()
    assert q(f"""select count(*) from data d join read_csv_auto('{fs('coverage_sql.csv')}') c using(pid)
      where land=1 and coalesce(valid_seconds,0)<>feedsec""").fetchone()[0]==0
    endpt=[]
    for era in range(1,6):
        a=[x for x in py if x['era']==era]
        b=[x for x in a if x['r']>0]
        c=sum(x['r']==2 for x in a)
        assert q(f"select count(*),countif(r>0),countif(r=2) from data where era={era}").fetchone()==(len(a),len(b),c)
        endpt.append(dict(era=era,n=len(a),measured=len(b),high=c,coverage=len(b)/len(a),conditional=c/len(b),total=c/len(a)))
    dump('epoch_identity',endpt)
    first,last=endpt[0],endpt[-1]
    contrast=lambda u,v:100*(last[u]-first[u])*(last[v]+first[v])/2
    a,b=contrast('coverage','conditional'),contrast('conditional','coverage')
    comp(a+b,(last['total']-first['total'])*100)
    q(f"""create table s as select * from read_csv_auto('{(C/'smd.csv').as_posix()}',sample_size=-1)""")
    vals=q("""with d as (select A,B,family,max(absSMD) m from s where core=1 group by all)
        select A,B,count(m),countif(m>0.10),countif(m>0.25),countif(m>0.50),median(m) from d group by A,B""").fetchall()
    res={(x['A'],x['B']):x for x in rows(C/'smd_summary.csv')}
    for i,j,n,i1,i2,i3,t in vals:
        v=res[i,j]
        assert (n,i1,i2,i3)==tuple(int(v[x]) for x in ['nfam','F10','F25','F50'])
        comp(t,v['med_family'])
    out=dict(later_on_day=derived[0],later200=derived[1],sumonly_at_first_cross=derived[2],coverage_positive_L=derived[3],
             different_anchor=derived[4],coverage_component_pp=a,detection_component_pp=b,smd_pairs_verified=len(vals))
    (C/'identities.json').write_text(json.dumps(out,indent=2));print(out,tables)
if __name__=='__main__':run()
