"""Shared comparison columns only. No patient algorithms in this file."""
from enroll import *

WINDOWS='pid hrs clock r d c nr nd nc fr fd fc fh tie cn e eh delc stable fe samec tiee firsta rawa rawb r250 d250 r500 d500 d_no_pacu'
DAYS='pid day output_rows unique_r m_high sum_r raw_sum first_r pseudozero empty_day any200 any300 ge300 single300'
CONTEXT='pid hrs anchor latest feed drain clamp mixed nslot observed raw6 any6 any12 any_strict last24 drain24'
PURE='pid hrs n eligible all_ok nodrain through_tie allow_clamp r d pair_r pair_d paired_gap'
ANCHORS='pid tag t saved sole strict balanced post linked resumed uncertain short clear pre preclear save_relation early loglate alt1 alt4 alt12'
COVER='pid valid_seconds relaxed_seconds crossing prior_other distal'
H=3600
def load_db(needs_chart=False):
    db=database()
    q=db.execute
    q(f"""create temp table c as select * from read_csv_auto('{(TMP/'cohort_sql.csv').as_posix()}')""")
    q(f"""create temp view oe as select o.*,c.pid,epoch(o.ct-c.t0)::bigint t,epoch(o.wt-c.t0)::bigint w,
        k in (227510,227511) ir,k in (226573,226575,226576,226630) idr,
        (k between 226569 and 226576 or k=226630) ic
        from read_parquet('{(TMP/'outputs_sql.parquet').as_posix()}') o join c using(s)""")
    q(f"""create temp view seg as select f.*,c.pid,epoch(f.ts-c.t0)::bigint b,epoch(f.te-c.t0)::bigint e,
        epoch(c.horizon-c.t0)::bigint stop_s from read_parquet('{(TMP/'feeds_sql.parquet').as_posix()}') f join c using(s)""")
    if needs_chart:
        q(f"""create temp table gi as select c.pid,k,st,epoch(ct-t0)::bigint t,epoch(wt-t0)::bigint w
            from read_parquet('{(TMP/'charts_sql.parquet').as_posix()}') g join c using(s)""")
    return db
def sqlout(q,name,header,statement):
    curr=q(statement)
    assert len(curr.description)==len(header.split())
    from decimal import Decimal
    out(name+'_sql',header,([format(x,'.9f') if isinstance(x,Decimal) else x for x in row] for row in curr.fetchall()))
