"""Independent gzip stream. No SQL, external data source or endpoint columns."""
from pathlib import Path
import os,sys,gzip,csv,math,time,traceback,io
from collections import defaultdict
from datetime import datetime,timedelta
H=Path(__file__).resolve().parent
P=Path(os.environ.get('GRV_PRIVATE',H.parent/'private'))
M=Path(os.environ['ICU_ROOT'])/'MIMIC4_Data'
def guard(fn):
    try: fn()
    except Exception as exc:
        print('Failure',type(exc).__name__,[(Path(e.filename).name,e.lineno)for e in traceback.extract_tb(exc.__traceback__)],flush=True)
        sys.exit(1)
def readco():
    with (P/'cohort_py.csv').open(encoding='utf-8-sig',newline='') as f:
        a=list(csv.DictReader(f))
    assert len(a)==len(set(x['pid'] for x in a))==10762
    return a
def window(x):
    return max(x['ti'],(datetime.fromisoformat(x['t0'])-timedelta(hours=24)).isoformat(' ')),x['t0']
def save(tag,rows):
    with (P/(tag+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(tag,len(rows),'complete',flush=True)
MODES={
 b'223849':set('(S) CMV, APRV, APRV/Biphasic+ApnPress, APRV/Biphasic+ApnVol, APV (cmv), Ambient, Apnea Ventilation, CMV, CMV/ASSIST, CMV/ASSIST/AutoFlow, CMV/AutoFlow, CPAP/PPS, CPAP/PSV, CPAP/PSV+Apn TCPL, CPAP/PSV+ApnPres, CPAP/PSV+ApnVol, MMV, MMV/AutoFlow, MMV/PSV, MMV/PSV/AutoFlow, P-CMV, PCV+, PCV+/PSV, PCV+Assist, PRES/AC, PRVC/AC, PRVC/SIMV, PSV/SBT, SIMV, SIMV/AutoFlow, SIMV/PRES, SIMV/PSV, SIMV/PSV/AutoFlow, SIMV/VOL, SYNCHRON MASTER, SYNCHRON SLAVE, VOL/AC'.split(', ')),
 b'229314':set('APRV, APV (cmv), Ambient, (S) CMV, P-CMV, SIMV, APV (simv), P-SIMV, VS, ASV'.split(', ')),
 b'226732':{'Endotracheal tube'}}
def finite(x):
    try:return float(x)
    except (ValueError,TypeError):return math.nan
def charts():
    co=readco()
    keys={x['pid'].encode():(x['s'].encode(),*[u.encode() for u in window(x)]) for x in co}
    assert all(len(x)==8 for x in keys)
    metrics={b'220052':0,b'220181':0,b'225312':0,b'220045':1}
    items=set(metrics)|set(MODES)
    devices=defaultdict(lambda:[set(),set(),set()])
    values=defaultdict(lambda:[defaultdict(list),defaultdict(list)])
    print('Streaming chart',flush=True)
    with gzip.open(M/'icu/chartevents.csv.gz','rb') as f:
        assert f.readline().strip().split(b',')[4:10]==[b'charttime',b'storetime',b'itemid',b'value',b'valuenum',b'valueuom']
        for ln in f:
            rec=keys.get(ln[:8])
            if rec is None or ln[18:26]!=rec[0]:continue
            a=ln.split(b',',9)
            if len(a)<10 or a[6] not in items or not rec[1]<=a[4]<rec[2] or not a[5] or a[5]>=rec[2]:continue
            s,t,k=a[2],a[4],a[6]
            if k in MODES:
                v=next(csv.reader([ln.decode()]))[7]
                if not v.strip():continue
                for strict in range(1+int(a[5]>=t)):
                    obs,inv,trach=devices[s,strict]
                    obs.add(t)
                    if v in MODES[k]:inv.add(t)
                    if k==b'226732' and v in ('Tracheostomy tube','Trach mask '):trach.add(t)
            else:
                z=finite(a[8])
                if 0<z<300:
                    for strict in range(1+int(a[5]>=t)):
                        values[s,strict][metrics[k]][t].append(z)
    out=[]
    for x in co:
        s=x['s'].encode()
        r={'pid':x['pid']}
        for strict,tail in enumerate(['','_nn']):
            obs,inv,trach=devices[s,strict]
            m,h=values[s,strict]
            r.update({'device_obs'+tail:int(bool(obs)), 'device'+tail:int(bool(inv-trach)),
                      'mb'+tail:min((math.fsum(a)/len(a) for a in m.values()),default=None),
                      'hr'+tail:max((math.fsum(a)/len(a) for a in h.values()),default=None)})
        out.append(r)
    save('chart_py',out)
def labs():
    co=readco()
    by_hadm={x['hadm'].encode():tuple(u.encode() for u in window(x)) for x in co}
    by_pid={x['pid'].encode() for x in co}
    result={}
    print('Streaming labs',flush=True)
    with io.BufferedReader(gzip.open(M/'hosp/labevents.csv.gz','rb'),1024*1024) as f:
        assert f.readline().strip().split(b',')[4:11]==[b'itemid',b'order_provider_id',b'charttime',b'storetime',b'value',b'valuenum',b'valueuom']
        for ln in f:
            if b',50912,' not in ln and b',51265,' not in ln:continue
            a=ln.split(b',',11)
            if len(a)<12 or a[4] not in (b'50912',b'51265') or a[1] not in by_pid:continue
            h=a[2]
            if h not in by_hadm:continue
            lo,hi=by_hadm[h]
            if not lo<=a[6]<hi or not a[7] or a[7]>=hi:continue
            val=finite(a[9])
            if a[4]==b'50912' and a[10].strip().lower()==b'mg/dl' and 0<val<=150:field,fn='cr',max
            elif a[4]==b'51265' and a[10].strip().lower()==b'k/ul' and 0<val<=10000:field,fn='plt',min
            else:continue
            for strict in range(1+int(a[7]>=a[6])):
                key=h,field,strict
                result[key]=fn(val,result.get(key,val))
    save('labs_py',[{'pid':x['pid'],**{name+tail:result.get((x['hadm'].encode(),name,i)) for name in ('cr','plt')
              for i,tail in enumerate(['','_nn'])}} for x in co])
def entry():
    token=P/('base_'+sys.argv[1]+'.running')
    try:token.touch(exist_ok=False)
    except FileExistsError:
        print('A concurrent stream is active for this table',flush=True)
        return
    try:{'chart':charts,'lab':labs}[sys.argv[1]]()
    finally:token.unlink(missing_ok=True)
if __name__=='__main__':guard(entry)
