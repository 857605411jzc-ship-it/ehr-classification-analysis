"""Independent SQL check of Python feeding filters and closest pair. Blind to prognosis."""
from tube import prepare,diagnostic,q,HERE,sys
import json
def check():
 prepare()
 z={}
 for h in [24,72]:
  q(f"""create or replace temp table pairs as
   with m as (select s,tt,r,d,max(tt) over(partition by s) lasttt
       from readings join base using(s) where tt<t0+interval {h} hour),
   v as (select * from m left join prior_drain using(s) where earliest>=lasttt or earliest is null)
   select v.s,tt,r,d,coalesce(bool_and(st='feed'),false) ok
   from v left join raw on raw.s=v.s and ct>=tt-interval 12 hour and ct<=wt and wt<tt-interval 1 hour
   group by v.s,tt,r,d""")
  for kind,cond in [('each','ok'),('all','ok and s not in (select s from pairs where not ok)')]:
   ma=q(f"""with f as (select s,coalesce(max(r)>200,false) rh,coalesce(max(d)>200,false) dh,
              count(r)>0 and count(d)>0 two from pairs where {cond} group by s)
        select count(*),countif(rh<>dh),countif(rh or dh),countif(two),countif(two and rh<>dh),countif(two and (rh or dh)) from f""").fetchone()
   saved=json.loads((HERE/'discordance.json').read_text())[str(h)]['savegap12_'+kind+'_only_from_entry']
   assert list(ma[:3])==[saved[x] for x in ['n','discordant','union']]
   closest=q(f"""with m as (select * from pairs where {cond}), z as (
    select a.s,a.r>200 rh,b.d>200 dh,abs(epoch(a.tt-b.tt)) gap from m a join m b using(s)
    where a.r is not null and b.d is not null
    qualify row_number() over(partition by a.s order by abs(epoch(a.tt-b.tt)),greatest(a.tt,b.tt),a.tt)=1)
    select h,count(*),countif(rh or dh),countif(rh<>dh) from z cross join (values(0),(1),(6),(72)) v(h)
    where gap<=3600*h group by h order by h""").fetchall()
   z[str(h)+kind]={'all':ma,'closest':[ [k,n if n>=11 else '<11',u if u>=11 else '<11',v if v>=11 else '<11'] for k,n,u,v in closest]}
 print(z)
 (HERE/'joint_sql.json').write_text(json.dumps(z,indent=2))
if __name__=='__main__':
 try:check()
 except Exception as exc:diagnostic(exc);sys.exit(1)
