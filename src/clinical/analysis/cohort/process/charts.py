"""Two separate raw chart readers. Emit only coded flags into the local private directory."""
from enroll import *
import re

def sql():
    db=database()
    q=db.execute
    q(f"""create temp table c as select * from read_csv_auto('{(TMP/'cohort_sql.csv').as_posix()}')""")
    q(f"""copy (
      with g as (select stay_id::bigint s,charttime::timestamp ct,storetime::timestamp wt,itemid::int k,lower(trim(value)) v
      from {src('chartevents')} where itemid in ('224786','224789','224792','224006','224785','224788','224791','224007','224441','224442'))
      select s,ct,wt,k,case when k=224006 then 'A' when k not in (224786,224789,224792) then 'P'
      when v='feeding' then 'F' when v in ('low cont suction','low intermittent','gravity') then 'D' when v='clamped' then 'K' else 'X' end st
      from g join c using(s)
      where ct>=ti and ct<least(horizon,t0+interval 72 hours) and v<>'' and
      (k in (224786,224789,224792) or (k=224006 and ct>=t0 and not regexp_matches(v,'none|unknown|no emesis|no vomit|not applicable|unable|^no$|^n/a$|^na$|negative|^-$'))
      or (k not in (224786,224789,224792,224006) and ct between t0-interval 6 hours and t0+interval 6 hours and regexp_matches(v,'jejun|duoden|pylor|pej|(^|[^a-z])(peg-?j|gj|j|nd|nj)([- /]|$)')))
      ) to '{(TMP/'charts_sql.parquet').as_posix()}' (format parquet)""")
    print('SQL chart scan ready.',flush=True)

def py():
    def dt(x):return datetime.fromisoformat(x)
    c={}
    with (TMP/'cohort_py.csv').open() as f:
        for x in csv.DictReader(f):
            t=dt(x['t0'])
            c[x['s']]=(dt(x['ti']),t,min(t+timedelta(hours=72),dt(x['horizon'])))
    dev=re.compile('jejun|duoden|pylor|pej|(^|[^a-z])(peg-?j|gj|j|nd|nj)([- /]|$)')
    neg=re.compile('none|unknown|no emesis|no vomit|not applicable|unable|^no$|^n/a$|^na$|negative|^-$')
    ids={b'224786',b'224789',b'224792',b'224006',b'224785',b'224788',b'224791',b'224007',b'224441',b'224442'}
    with gzip.open(ROOT/'icu/chartevents.csv.gz','rb') as f,(TMP/'charts_py.csv').open('w',newline='') as sink:
        w=csv.writer(sink,lineterminator='\n')
        w.writerow(['s','ct','wt','k','st'])
        assert f.readline().split(b',')[6]==b'itemid'
        for line in f:
            if b',224' not in line:continue
            z=line.split(b',',7)
            if len(z)<8 or z[6] not in ids:continue
            s=z[2].decode('ascii')
            if s not in c:continue
            ti,t0,stop=c[s]
            t=dt(z[4].decode())
            if not ti<=t<stop:continue
            k=z[6].decode()
            v=next(csv.reader([line.decode()]))[7].strip().lower()
            if not v:continue
            if k=='224006':
                if t<t0 or neg.search(v):continue
                st='A'
            elif k in ['224786','224789','224792']:
                st='F' if v=='feeding' else 'D' if v in ['low cont suction','low intermittent','gravity'] else 'K' if v=='clamped' else 'X'
            else:
                if abs((t-t0).total_seconds())>21600 or not dev.search(v):continue
                st='P'
            w.writerow((s,t,z[5].decode(),k,st))
    print('Independent chart scan ready.',flush=True)

if __name__=='__main__':guarded(sql if sys.argv[1]=='sql' else py)
