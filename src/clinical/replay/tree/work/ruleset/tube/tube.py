"""GI tube status audit. Launch with py -3.13 -B tube.py.
No persisted data except aggregate tables. """
from pathlib import Path
import sys, traceback

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]/'sources'/'eicu'/'.deps'), str(HERE.parents[1]/'sources')]
import common
from common import begin, events, src, q, one
common.db.execute("SET memory_limit='1120MB'")
common.db.execute("SET threads=2")


def prepare():
    begin()
    events()
    assert one('select count(*) from co') == 10762
    q("""create temp table base as select s,ti,t0 from co""")
    q("""create temp table readings as select s,tt,max(x) filter(where isr) r,
            max(x) filter(where isd) d from ob where isr or isd group by s,tt""")
    for name in ('inputs','products','pop','broad','ff','oe','ob','ix','ix2'):
        q('drop table '+name)
    print("Scanning only GI #1/2/3 status items.",flush=True)
    q(f"""create temp table raw as with ct as (
        select stay_id::bigint s, case itemid when '224786' then 1 when '224789' then 2 else 3 end tube,
            charttime::timestamp ct,storetime::timestamp wt,lower(trim(value)) val
        from {src('chartevents')} where itemid in ('224786','224789','224792')
    )
    select s,tube,ct,wt,case when val='feeding' then 'feed'
        when val in ('low cont suction','low intermittent','gravity') then 'drain'
        when val='clamped' then 'clamp'
        when val is not null and val<>'' then 'other' end st
    from ct join co using(s)
    where ct>=ti and ct<least(horizon,t0+interval 72 hours)
    """)
    q('drop table co')
    q("delete from raw where st is null")
    q("""create temp table prior_drain as select s,min(ct) earliest
          from raw where st='drain' group by s""")
    q("""delete from raw using base where raw.s=base.s and raw.ct<base.t0-interval 24 hours""")
    print("Finished status stream.",flush=True)


def diagnostic(exc):
    print(type(exc).__name__,[(Path(a.filename).name,a.lineno)
                              for a in traceback.extract_tb(exc.__traceback__)],flush=True)
    if isinstance(exc,(common.duckdb.ParserException,common.duckdb.BinderException,common.duckdb.CatalogException)):
        print(str(exc)[:420],flush=True)


if __name__ == '__main__':
    try:
        import compute
        prepare()
        compute.run(HERE)
        print("Completed aggregate tables.",flush=True)
    except Exception as e:
        diagnostic(e)
        sys.exit(1)
