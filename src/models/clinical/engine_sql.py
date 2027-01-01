import os, duckdb
from pathlib import Path


def compute(db):
    root = Path(os.environ[db + "_ROOT"])
    c = duckdb.connect(
        ":memory:",
        config={"threads": 1, "memory_limit": "2GB", "preserve_insertion_order": False},
    )
    c.execute("SET enable_progress_bar=false")

    def tab(n):
        f = (root / (n + ".csv.gz")).as_posix().replace("'", "''")
        return f"read_csv('{f}',all_varchar=true,parallel=false,header=true,sample_size=512,buffer_size=8388608)"

    import pyarrow as pa, pyarrow.csv as ac

    fields = (
        "hadm_id itemid charttime valuenum valueuom"
        if db == "MIMIC"
        else "labname labresultoffset labresult labmeasurenamesystem patientunitstayid"
    ).split()
    lab_source = root / ("hosp/labevents.csv.gz" if db == "MIMIC" else "lab.csv.gz")
    stream = ac.open_csv(
        str(lab_source),
        read_options=ac.ReadOptions(block_size=1 << 20, use_threads=False),
        parse_options=ac.ParseOptions(newlines_in_values=True),
        convert_options=ac.ConvertOptions(
            include_columns=fields, column_types={k: pa.string() for k in fields}
        ),
    )
    c.register("restricted_lab_view", stream)
    if db == "MIMIC":
        c.execute(f"""CREATE TEMP TABLE icu AS
   WITH firsticu AS (select hadm_id, subject_id, first_careunit, intime::timestamp t,stay_id from {tab("icu/icustays")}
     qualify row_number() over(partition by hadm_id order by intime,stay_id::bigint)=1),
    step AS (select i.hadm_id id, i.t,anchor_age::int+year(t)-anchor_year::int agein, gender, first_careunit,
      admittime::timestamp admt,admission_location loc from firsticu i join {tab("hosp/patients")} p using(subject_id)
     join {tab("hosp/admissions")} a on a.hadm_id=i.hadm_id and a.subject_id=i.subject_id)
   SELECT id, t, 0 site, (agein>=65)::int older,(gender='F')::int female,
     (t>=admt+interval 24 hour)::int delay,(loc='EMERGENCY ROOM')::int ed,
     (first_careunit in ('Surgical Intensive Care Unit (SICU)','Trauma SICU (TSICU)'))::int surg
    from step where agein>=18""")
        tests = f"""select hadm_id id, (itemid='50813')::int analyte, charttime::timestamp tm,try_cast(valuenum as double) x from restricted_lab_view
    where hadm_id is not null and ((itemid='50931' and lower(trim(valueuom))='mg/dl') or (itemid='50813' and lower(trim(valueuom))='mmol/l'))"""
        offset = "epoch(tm-t)"
    else:
        c.execute(f"""create temp table icu as with f as (
  select patientunitstayid, hospitalid,gender,age,hospitaladmitoffset,hospitaladmitsource,unittype from {tab("patient")} where unitvisitnumber='1'
  qualify row_number() over(partition by patienthealthsystemstayid order by patientunitstayid::bigint)=1)
  select patientunitstayid id, hospitalid::int site, (age='> 89' or try_cast(age as int)>=65)::int older, if(gender='Female',1,0) female,
   if(try_cast(hospitaladmitoffset as int)<=-1440,1,0) delay, if(hospitaladmitsource='Emergency Department',1,0) ed,if(unittype='SICU',1,0) surg
   from f where age='> 89' or try_cast(age as int)>=18""")
        tests = f"""select patientunitstayid id,(labname='lactate')::int analyte,labresultoffset::int tm,try_cast(labresult as double) x
   from restricted_lab_view where (labname='glucose' and lower(trim(labmeasurenamesystem))='mg/dl')
    or (labname='lactate' and lower(trim(labmeasurenamesystem))='mmol/l')"""
        offset = "60*tm::bigint"
    c.execute(f"""CREATE TEMP TABLE st AS with j as (
 select l.id,analyte,{offset} d, 1+if(x>if(analyte=1,2,180),1,0) state0
 from ({tests}) l join icu using(id) where x>=0 and isfinite(x))
 select id,analyte,max(if(d>=0,state0,0)) a,max(if(d<64800,state0,0)) b
 from j where d>=-21600 and d<86400 group by id,analyte""")
    out = c.execute("""select id,site,older,female,delay,coalesce(ed,0),surg,coalesce(g.a,0),coalesce(g.b,0),coalesce(l.a,0),coalesce(l.b,0)
 from icu left join (select id,a,b from st where analyte=0) g using(id) left join (select id,a,b from st where analyte=1) l using(id) order by id""").fetchall()
    c.close()
    assert len(out) == len(set(r[0] for r in out))
    return out
