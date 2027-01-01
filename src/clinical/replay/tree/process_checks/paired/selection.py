"""Exploratory cross-table diagnostic only. Uses no outcome fields."""
from summarize import *
def main():
    check(); db=connect();sqlbase(db)
    data=pybase()
    results=[];endpoint=[]
    for k,obs in [('vent','vobs'),('pressor','mobs')]:
        for label,cond,pred in [('all','true',lambda x:True),('land','land=1',lambda x:x['land']==1),('same','shift_y=0',lambda x:x['shift_y']==0),
           ('visible',obs+'=1',lambda x:x[obs]==1),('drop23','unit not in (2,3)',lambda x:x['unit'] not in [2,3])]:
            tab=db.execute(f"""select era,case when grouping(unit)=1 then 0 else unit end u,
                countif(r>0 and {k}=1),countif(r=0 and {k}=1),countif(r>0 and {k}=0),countif(r=0 and {k}=0)
                from data where {cond} group by grouping sets ((era),(era,unit))""").fetchall()
            hist=Counter((int(x['era']),j,x['r']>0,bool(x[k])) for x in data if pred(x) for j in (0,int(x['unit'])))
            for e,u,*vals in tab:
                a,b,c,d=[hist[e,u,rr,bb] for bb in (True,False) for rr in (True,False)]
                assert vals==[a,b,c,d]
                def div(v,n):return v/n if n else None
                def gap(x,y):return (x-y)*100 if x!=None and y!=None else None
                x=div(a,a+b);y=div(c,c+d);p=div(a,a+c);q=div(b,b+d)
                results.append(dict(key=k,sub=label,era=e,unit=u,a=a,b=b,c=c,d=d,cov_plus=x,cov_minus=y,
                                  coverage_gap=gap(x,y),support_y=p,support_n=q,support_gap=gap(p,q)))
    results.sort(key=lambda x:(x['key'],x['sub'],x['unit'],x['era']))
    dump('selection',results)
    for k in ('vent','pressor'):
        for label in ('all','land','same','visible','drop23'):
            sub=[x for x in results if (x['key'],x['sub'],x['unit'])==(k,label,0)]
            for start in (1,4):
                x,y=sub[start-1],sub[-1]
                def var(x):
                    p=x['support_y'];q=x['support_n']
                    return p*(1-p)/(x['a']+x['c']) + q*(1-q)/(x['b']+x['d'])
                change=y['support_gap']-x['support_gap']
                hw=1.959963984540054*100*sqrt(var(x)+var(y))
                endpoint.append(dict(key=k,sub=label,start=start,end=5,change=change,low=change-hw,high=change+hw))
    dump('changes',endpoint)
    t=[]
    wt={i:sum(x['unit']==i for x in data)/10762 for i in range(1,6)}
    for k in ['vent','pressor']:
        sql=db.execute(f"""with w as (select unit,count(*)/10762 wt from data group by unit),
            g as (select era,unit,avg({k})filter(where r>0) a,avg({k})filter(where r=0) b from data group by era,unit)
            select era,100*sum(wt*(a-b)) from g join w using(unit) group by era order by era""").fetchall()
        for e,u in sql:
            v=sum(x['support_gap']*wt[x['unit']] for x in results if x['key']==k and x['sub']=='all' and x['era']==e and x['unit'])
            comp(v,u)
            t.append(dict(ind=k,era=e,ward_fixed_gap=v))
    dump('wardfixed',t)
    print(t)
    print([r for r in endpoint if r['sub']=='all'])
if __name__=='__main__':main()
