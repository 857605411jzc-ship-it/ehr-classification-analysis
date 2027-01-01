"""Independent path A. Relational operations and tie ordering. Input is intentionally restricted."""
from commons import *
def load():
 cn=db()
 q=cn.execute
 for n in ('cohort','broad','coverage','states','daily'):view(cn,n)
 q("""create table pop as
 select 0 g,pid,s,t0,horizon from cohort union all select 1 g,pid,s,t0,horizon from broad""")
 q(f"""create table o as
 with z as (select stay_id::bigint s,charttime::timestamp ct,itemid::int k,
 try_cast(value as decimal(24,9)) val, valueuom='mL' unit from read_csv('{src("outputevents").as_posix()}',all_varchar=true,header=true))
 select g,pid,s,epoch(ct-t0)::bigint t, t//86400 as j,k,val,case when unit and val>=0 then val end x,
 k in (227510,227511) ir, k in (226573,226575,226576,226630) idr, (k between 226569 and 226576 or k=226630) ic
 from z join pop using(s) where ct>=t0 and ct<least(horizon,t0+interval 72 hour)""")
 assert not q('select countif(k=227075) from o').fetchone()[0]
 qq=f"""with old as (select s,epoch(ct-c.t0)::bigint t,k,x::decimal(24,9) x from read_parquet('{file("outputs","sql","parquet").as_posix()}') join cohort c using(s)),
 curr as(select s,t,k,x from o where g=0)
 select (select count(*) from (from old except all from curr))+(select count(*) from (from curr except all from old))"""
 assert not q(qq).fetchone()[0]
 q("""create table w as select g,pid,s,hrs from pop cross join (values (24),(72)) h(hrs)""")
 q("""create table z as select g,pid,hrs,j,t,max(x) filter(ir) r,max(x) filter(idr) d,max(x) filter(ic) cc,
 max(x)filter(k=227510) ar,max(x)filter(k=227511) br,max(x)filter(idr and k<>226630)dp,max(x)filter(ic and k<>226571)ce,
 sum(x)filter(ir) rr,count(*)n,countif(ir)targets,sum(case when ir then val else 0 end) eqsum
 from o cross join (values (24),(72)) h(hrs) where t<hrs*3600 group by g,pid,hrs,j,t""")
 q("""create table days as
 with d as(select g,pid,s,hrs,d0 j from pop cross join (values(24),(72)) h(hrs) cross join (values(0),(1),(2)) zz(d0)
 where d0<hrs//24 and t0+d0*interval 1 day<horizon)
 select g,pid,hrs,j,coalesce(sum(n),0) n,coalesce(sum(targets),0) targets,count(r)m,countif(r>200)kh,
 sum(r)rs,sum(rr)rr,first(r order by t)filter(r is not null) first_read,max(r)rmax,sum(eqsum) u
 from d left join z using(g,pid,hrs,j)group by g,pid,hrs,j""")
 assert not q("""select count(*)from days a join daily b on a.pid=b.pid and a.j=b.day
  where g=0 and hrs=72 and (n<>output_rows or m<>unique_r or kh<>m_high or rs is distinct from sum_r::decimal(24,9)
   or rr is distinct from raw_sum::decimal(24,9) or first_read is distinct from first_r::decimal(24,9))""").fetchone()[0]
 q("""create table byday as
 select g,pid,hrs,coalesce(max(rs),-1) dmax,coalesce(max(rr),-1) rawmax,coalesce(max(first_read),-1) fmax,
 1-coalesce(product(1.0-kh::double/m)filter(m>0),1) prob,
 count(*) as "days",countif(n>0) n_out_day,countif(n>0 and targets=0 and u=0) fake_day,
 countif(n>0 and u=0) zero_day,countif(n=0) empty_day,
 (sum(n)>0)::int has_out,coalesce((sum(n)>0 and max(u)=0),false)::int zero_any,
 coalesce((sum(n)>0 and sum(targets)=0 and max(u)=0),false)::int fake_any,
 (sum(n)=0)::int empty_any
 from days group by g,pid,hrs""")
 q("""create table near as select a.g,a.pid,a.hrs,abs(a.t-b.t) gap,(1+(a.r>200)::int) pr,(1+(b.d>200)::int)pd
 from z a join z b using(g,pid,hrs) where a.r is not null and b.d is not null
 qualify row_number() over(partition by a.g,a.pid,a.hrs order by abs(a.t-b.t),greatest(a.t,b.t),a.t)=1""")
 q("""create table base as with grouped as(
 select g,pid,hrs,coalesce(max(r),-1) rr,coalesce(max(d),-1) dd,coalesce(max(cc),-1) cv,
 count(r) nr,count(d) nd,count(cc) nc,
 coalesce(max(ar),-1) ar,coalesce(max(br),-1)br,coalesce(max(dp),-1)dp,coalesce(max(ce),-1) ce
 from w left join z using(g,pid,hrs)group by g,pid,hrs)
 select grouped.*,byday.*exclude(g,pid,hrs),coalesce(gap,-1) gap,coalesce(pr,0) pr,coalesce(pd,0)pd,
 coalesce(crossing,0) as "crossing",coalesce(prior_other,0)prior_other,coalesce(distal,0)distal
 from grouped join byday using(g,pid,hrs)left join near using(g,pid,hrs)left join coverage using(pid)""")
 assert not q("""select count(*)from base a join states b using(pid,hrs)
 where g=0 and clock=0 and ((a.rr>=0)::int+(a.rr>200)::int<>b.r or (a.dd>=0)::int+(a.dd>200)::int<>b.d or
 (a.cv>=0)::int+(a.cv>200)::int<>b.c or a.nr<>b.nr or a.nd<>b.nd or a.nc<>b.nc)""").fetchone()[0]
 out={}
 for g in (0,1):
  for hours in (24,72):
   a=q('select *exclude(g,hrs)from base where g=? and hrs=? order by pid',[g,hours]).fetchnumpy()
   assert np.all(np.diff(a['pid'])>0)
   out[g,hours]=a
 cn.close()
 return out
if __name__=='__main__':print('A passed',len(load()))
