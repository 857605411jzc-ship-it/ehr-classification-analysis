from spec import *
from labels import people,dt
from context import readstatus
from records import rawpy
EXTRA='pid hrs appearance e c_high c_minus c_e same_appearance c_or_e cminus_or_e app_or_c_e app_or_cminus_e e_first_same'
GI='pid t w k st'
def sql():
    db=load_db(True);q=db.execute
    sqlout(q,'gi',GI,'select pid,t,w,k,st from gi order by pid,t,w nulls last,k,st')
    sqlout(q,'extra',EXTRA,"""with axis as(select pid,h from c cross join (values(24),(72))a(h)),
       ap as (select pid,h,min(t) app from axis join gi using(pid) where st='A' and t<h*3600 group by pid,h),
       x as (select pid,h,min(t)filter(where k=226571 and x>0) et,min(t)filter(where ic and x>200) ch,
       min(t)filter(where ic and k<>226571 and x>200) cn
       from axis join oe using(pid) where t<h*3600 group by pid,h),
       z as (select pid,h,app is not null a,et is not null e,ch is not null hh,cn is not null nn,
        coalesce(app=ch,false) tie_a,coalesce(et=ch,false) tie_e
        from axis left join ap using(pid,h) left join x using(pid,h))
       select pid,h,a::int,e::int,hh::int,nn::int,(hh and e)::int,tie_a::int,(hh or e)::int,(nn or e)::int,
        (a or hh or e)::int,(a or nn or e)::int,tie_e::int from z order by pid,h""")
def py():
    pts={x[1]:x for x in people()}
    chart=readstatus(pts);data=rawpy(pts)
    from labels import C
    rows=[];gi=[]
    for s,(pid,*_) in pts.items():
        gi.extend((pid,*a)for a in sorted(chart[s],key=lambda a:(a.t,a.w if a.w is not None else 10**10,a.k,a.st)))
        for h in (24,72):
            appearance={a.t for a in chart[s] if a.st=='A' and a.t<h*H}
            e=set();cc=set();nc=set()
            for t,w,k,x in data[s]:
                if x is not None and t<h*H:
                    if k==226571 and x>0:e.add(t)
                    if k in C and x>200:
                        cc.add(t)
                        if k!=226571:nc.add(t)
            tie=lambda a,b:bool(a and b and min(a)==min(b))
            vals=[appearance,e,cc,nc,cc and e,tie(cc,appearance),cc|e,nc|e,
                  cc|appearance|e,nc|appearance|e,tie(cc,e)]
            assert cc|e==nc|e
            rows.append([pid,h]+[int(bool(v)) for v in vals])
    out('extra_py',EXTRA,rows);out('gi_py',GI,gi)

if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
