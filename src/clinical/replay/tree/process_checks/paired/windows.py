from phen import *
from itertools import combinations
def run():
    db=connect()
    db.execute(f"create temp table a as select * from read_csv_auto('{(P/'phen_sql.csv').as_posix()}',sample_size=-1)")
    rows=[{k:(Dec(v) if v else None) for k,v in x.items()} for x in csvrows('phen_py')]
    assert len(rows)==10762
    masks={};conds={}
    for k,field,thr in [('single200','peak',200),('single300','peak',300),('single500','peak',500),('day300','daily',300),('day500','daily',500),('roll','peakrol',500),
                 ('fixed','peakblk',500),('closed','peakinc',500),('complete_at_read','rollfull',500),('multi','rollmulti',500),('complete2','rollboth',500)]:
        conds[k]='coalesce('+field+'>'+str(thr)+',false)'
        masks[k]={int(x['pid']) for x in rows if (x[field] or 0)>thr}
        assert masks[k]==set(a[0] for a in db.execute('select pid from a where '+conds[k]).fetchall())
    pairs=[];levels=[]
    for k in masks:
        u=masks[k]
        py=[len(u),len(u-masks['single200']),len(u-masks['single300']),len(u-masks['single500'])]
        sql=db.execute('select count(*),countif(peak<=200),countif(peak<=300),countif(peak<=500) from a where '+conds[k]).fetchone()
        assert tuple(py)==sql
        levels.append(dict(rule=k,n=py[0],no200=py[1],no300=py[2],no500=py[3]))
    for i,j in combinations(masks,2):
        a,b=masks[i],masks[j];s,t=conds[i],conds[j]
        py=[len(a),len(b),len(a&b),len(a-b),len(b-a),len(a|b),10762-len(a|b)]
        sql=list(db.execute(f'select countif({s}),countif({t}),countif({s} and {t}),countif({s} and not {t}),countif({t} and not {s}),countif({s} or {t}),countif(not {s} and not {t}) from a').fetchone())
        assert py==sql
        pairs.append(dict(A=i,B=j,**dict(zip('nA nB both Aonly Bonly union neither'.split(),py))))
    assert masks['single500']<=masks['fixed']<=masks['roll']<=masks['closed']
    assert masks['roll']-masks['single500']<=masks['multi']
    assert masks['roll']<=masks['day300']|masks['single200'] or all(x['peakrol']<=2*x['daily'] for x in rows if x['peakrol'])
    import summarize as z
    z.dump('windows',levels);z.dump('pairs',pairs)
    print(levels)
    for k in pairs:
        if 'roll' in [k['A'],k['B']]:print(k['A'],k['B'],k['both'],k['Aonly'],k['Bonly'])
if __name__=='__main__':check();run()
