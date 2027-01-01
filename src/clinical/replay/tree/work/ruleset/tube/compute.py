"""No endpoint data. Calculate blinded coverage, timing and discordance only."""
import json
from collections import defaultdict, Counter, namedtuple
from statistics import median
from common import q, safe

H = 3600
S = namedtuple('S','ct wt tube st')
M = namedtuple('M','t r d')
def quant(xs):
    v = sorted(xs)
    def interp(prob):
        z = (len(v)-1)*prob
        a = int(z)
        return round(v[a]+(v[min(a+1,len(v)-1)]-v[a])*(z-a),3)
    return [interp(q) for q in (.25,.5,.75,.90,.95)] if len(v)>=11 else None

def pct(a,n):
    return round(100*a/n,3) if n and not (0<a<11 or 0<n-a<11) else None

def statuses(raw):
    out = {}
    for slot in (1,2,3,0):
        groups = {s:[v for v in rows if slot==0 or v.tube==slot] for s,rows in raw.items()}
        g = [a for a in groups.values() if a]
        rows = [v for vv in g for v in vv]
        delays = [(x.wt-x.ct)/60 for x in rows if x.wt is not None]
        gaps = []
        person = []
        for vv in g:
            z = sorted(set(x.ct for x in vv))
            pairs = [(b-a)/60 for a,b in zip(z,z[1:])]
            if pairs:
                gaps.extend(pairs)
                person.append(median(pairs))
        nn = len(gaps)
        out['GI'+str(slot) if slot>0 else 'pooled_clock'] = {
            'patients':len(g), 'rows':len(rows), 'distinct_clock':len(g)+nn,
            'states':dict(Counter(x.st for x in rows)),
            'consecutive_gaps':nn, 'people_with_pairs':len(person),
            'gap_min':quant(gaps), 'patient_median_gap_min':quant(person),
            'gap_exact':{str(h):sum(x==h*60 for x in gaps) for h in [1,2,3,4,6,8,12,24]},
            'gap_within_30min':{str(h):sum(abs(x-h*60)<=30 for x in gaps) for h in [2,4,6,8,12]},
            'gap_gt_6h':sum(x>360 for x in gaps), 'gap_gt_12h':sum(x>720 for x in gaps),
            'gap_le_4h':sum(x<=240 for x in gaps), 'gap_4to6h':sum(240<x<=360 for x in gaps),
            'gap_6to8h':sum(360<x<=480 for x in gaps),'gap_8to12h':sum(480<x<=720 for x in gaps),
            'delay_min':quant(delays),'valid_delay_min':quant([x for x in delays if x>=0]),
            'missing_save':len(rows)-len(delays), 'negative_delay':sum(x<0 for x in delays),
            'exact_time':sum(x==0 for x in delays),
            'delay_ge_1h':sum(x>=60 for x in delays),'delay_ge_2h':sum(x>=120 for x in delays),
            'delay_ge_6h':sum(x>=360 for x in delays),
            'people_with_negative':sum(any(x.wt!=None and x.wt<x.ct for x in vv) for vv in g),
            'people_with_delay_ge_1h':sum(any(x.wt!=None and x.wt-x.ct>=H for x in vv) for vv in g)
        }
    return out

SPECS = {
    'chart6':(6,0,0,False),'saved6':(6,0,1,False),'valid6':(6,0,2,False),
    'chart6gap':(6,1,0,False),'saved6gap':(6,1,1,False),'valid6gap':(6,1,2,False),
    'chart12gap':(12,1,0,False),'saved12gap':(12,1,1,False),
    'valid12gap':(12,1,2,False),'valid12':(12,0,2,False),'savegap12':(12,1,3,False),
    'valid24gap':(24,1,2,False),'savegap24':(24,1,3,False),
}
for cap in (12,24):
    for lag,mode,label in [(0,2,''),(1,2,'gap'),(1,3,'savegap')]:
        SPECS[f'latest{cap}{label}']=(cap,lag,mode,True)

def pick(rows,t,spec):
    cap,gap,mode,latest = spec
    z=[a for a in rows if t-cap*H <= a.ct < t-gap*H and
       (mode==0 or (a.wt is not None and a.wt<t and (mode==1 or
           (a.wt>=a.ct and (mode==2 or a.wt<t-H)))))]
    if latest and z:
        clock=z[-1].ct
        z=[a for a in z if a.ct==clock]
    return z

def flags(z):
    st={a.st for a in z}
    return bool(st), 'feed' in st, 'drain' in st, st=={'feed'}

def high(meas,raw,admit,hours):
    coverage = defaultdict(lambda:defaultdict(Counter))
    losses = defaultdict(Counter)
    oldsplit = defaultdict(Counter)
    ages = defaultdict(lambda:defaultdict(list))
    rescue = defaultdict(Counter)
    for s,readings in meas.items():
        vals = [v for v in readings if v.t<hours*H and (v.r or v.d)]
        if not vals: continue
        m=vals[0]; t=m.t
        k='tie' if m.r and m.d else 'R' if m.r else 'D'
        whole='both' if any(a.r for a in vals) and any(a.d for a in vals) else k
        rows=[a for a in raw[s] if t-24*H<=a.ct<t]
        selected={key:pick(rows,t,spec) for key,spec in SPECS.items()}
        for label in ('first_'+k, 'window_'+whole):
            for key,z in selected.items():
                obs,f,d,pure=flags(z)
                u=coverage[key][label]
                u['n']+=1; u['observed']+=obs; u['missing']+=not obs
                u['feed']+=f; u['drain']+=d; u['feed_no_drain']+=f and not d
                u['drain_only']+=d and not f; u['mixed']+=f and d; u['feeding_only']+=pure
                u['neither']+=obs and not f and not d
                if obs:
                    ages[key][label].append((t-z[-1].ct)/60)
                    u['latest_age_gt_6h']+=t-z[-1].ct>6*H
                    u['latest_age_gt_12h']+=t-z[-1].ct>12*H
        if k=='tie': continue
        v=losses[k]
        v['n']+=1
        for key in ('chart6','valid6','chart6gap','saved6gap','valid6gap','valid12gap','valid24gap'):
            v[key]+=bool(selected[key])
        if not selected['chart6']:
            v['no_chart_in_6h']+=1
            v['no_chart6_less_than_6h_in_ICU']+=t-admit[s]<6*H
            v['no_chart6_prior_6to12h']+=bool(selected['chart12gap'])
            v['no_chart6_prior_12to24h_only']+=not selected['chart12gap'] and bool(rows)
            v['no_chart6_none_in_24h']+=not rows
        elif not selected['chart6gap']:
            v['final_hour_only']+=1
            v['final_hour_only_exact_1h_present']+=any(x.ct==t-H for x in selected['chart6'])
            v['final_hour_only_earlier_6to12h']+=bool(selected['chart12gap'])
        elif not selected['saved6gap']:
            v['all_missing_or_late']+=1
            v['all_save_missing']+=all(x.wt is None for x in selected['chart6gap'])
            v['earliest_save_tie']+=min((x.wt for x in selected['chart6gap'] if x.wt is not None),default=None)==t
        elif not selected['valid6gap']:
            v['prior_save_negative_only']+=1
        else: v['retained']+=1
        v['valid6_lost_excluding_last_hour']+=bool(selected['valid6']) and not selected['valid6gap']
        if selected['valid6'] and not selected['valid6gap']:
            v['of_lost_only_final_chart']+=not selected['chart6gap']
            v['of_lost_rescued12']+=bool(selected['valid12gap'])
            v['of_lost_rescued24']+=bool(selected['valid24gap'])
        z=rescue[k]
        if not selected['valid6gap']:
            z['missed6gap']+=1
            if selected['valid12gap']: z['regain12']+=1
            elif selected['valid24gap']: z['extra_regain24']+=1
            else:
                z['not_recovered']+=1
                z['not_recovered_short_icu']+=t-admit[s]<24*H
        for key in ('chart6','valid6gap','valid12gap','latest12gap','latest24gap'):
            status=flags(selected[key])
            if status[1] and not status[2]:
                u=oldsplit[key]
                u['n']+=1; u['first_'+k]+=1; u['window_'+whole]+=1
    for num in losses.values():
        assert num['n']==sum(num[j] for j in ('no_chart_in_6h','final_hour_only','all_missing_or_late',
                                            'prior_save_negative_only','retained'))
        assert num['valid6gap']==num['retained']
    if hours==72:
        assert [losses[k]['n'] for k in 'RD']==[1079,687]
        assert [losses[k]['chart6'] for k in 'RD']==[838,542]
        assert [losses[k]['valid6gap'] for k in 'RD']==[633,418]
        assert [losses[k]['valid6'] for k in 'RD']==[659,429]
    bounds={}
    for key,groups in coverage.items():
        for label,u in groups.items():
            n=u['n']; o=u['observed']
            assert n==o+u['missing']
            assert o==u['feed_no_drain']+u['drain_only']+u['mixed']+u['neither']
            u['coverage_pct']=pct(o,n)
            u['observed_drain_pct']=pct(u['drain'],o)
            u['age_min']=quant(ages[key][label])
        def low(u):
            return (0 if 0<u['drain']<11 else u['drain'])/u['n']
        def hi(u):
            return min(1,((10 if 0<u['drain']<11 else u['drain'])+u['missing'])/u['n'])
        for ref in ('first','window'):
            d,r=groups[ref+'_D'],groups[ref+'_R']
            bounds.setdefault(ref,{})[key] = {
                'D_pct':[100*low(d),100*hi(d)],'R_pct':[100*low(r),100*hi(r)],
                'D_minus_R_pp':[100*(low(d)-hi(r)),100*(hi(d)-low(r))],
                'suppression_widened':any(0<u['drain']<11 for u in (d,r))
            }
    return dict(coverage=coverage, loss=losses, recovery=rescue, selected_first_high=oldsplit, bounds=bounds)


def pure_feed(meas,raw,admit,prior_drain):
    out={h:defaultdict(Counter) for h in (24,72)}
    def add(h,key,ms):
        v=out[h][key]
        r=any(a.r for a in ms); d=any(a.d for a in ms)
        v['n']+=1; v['R']+=r; v['D']+=d; v['both']+=r and d
        v['only_R']+=r and not d; v['only_D']+=d and not r
        v['union']+=r or d; v['discordant']+=r!=d
        v['neither']+=not (r or d)
    specs=['chart6','valid6','valid6gap','valid12gap','valid24gap','savegap12']
    for s in admit:
        readings=meas[s]
        rows=raw[s]
        first_drain=min((a.ct for a in rows if a.st=='drain'),default=10**8)
        for h in out:
            m=[a for a in readings if a.t<h*H]
            add(h,'base_all',m)
            if m: add(h,'base_measured',m)
        for label in specs:
            rule=SPECS[label]
            cap,gap,mode,_=rule
            _,f,d,only=flags(pick(rows,0,rule))
            pure0=f and not d
            at=[]
            for a in readings:
                sel=pick(rows,a.t,rule)
                _,f,d,only=flags(sel)
                veto=any(b.st=='drain' and a.t-cap*H<=b.ct<a.t for b in rows)
                at.append((a,f and not d,only,f and not veto,only and not veto))
            for h in out:
                pv=[x for x in at if x[0].t<h*H]
                v=[x[0] for x in pv]
                if pure0: add(h,label+'_fixed0',v)
                if not v: continue
                if pv[0][1]: add(h,label+'_first',v)
                if pv[0][3]: add(h,label+'_first_veto',v)
                if all(x[1] for x in pv): add(h,label+'_all',v)
                if all(x[2] for x in pv): add(h,label+'_all_only',v)
                if all(x[3] for x in pv): add(h,label+'_all_veto',v)
                if all(x[4] for x in pv): add(h,label+'_all_only_veto',v)
                if first_drain>=v[-1].t:
                    if all(x[1] for x in pv): add(h,label+'_all_no_prior_drain',v)
                    if all(x[2] for x in pv): add(h,label+'_all_only_no_prior_drain',v)
                    if pv[0][1]: add(h,label+'_first_no_prior_drain',v)
                    if pure0: add(h,label+'_fixed_measured_no_prior_drain',v)
                    for j,tail in ((1,'each'),(2,'each_only')):
                        vv=[x[0] for x in pv if x[j]]
                        if vv: add(h,label+'_'+tail+'_no_prior_drain',vv)
                if prior_drain.get(s,10**8)>=v[-1].t:
                    assert first_drain>=v[-1].t
                    if pv[0][1]: add(h,label+'_first_from_entry',v)
                    if all(x[1] for x in pv): add(h,label+'_all_from_entry',v)
                    if all(x[2] for x in pv): add(h,label+'_all_only_from_entry',v)
                    for j,tail in ((1,'each'),(2,'each_only')):
                        vv=[x[0] for x in pv if x[j]]
                        if vv: add(h,label+'_'+tail+'_from_entry',vv)
                        if vv and prior_drain.get(s,10**8)>v[-1].t:
                            add(h,label+'_'+tail+'_from_entry_through_tie',vv)
                for j,tail in ((1,'each'),(2,'each_only'),(3,'each_veto'),(4,'each_only_veto')):
                    ok=[x[0] for x in pv if x[j]]
                    if ok: add(h,label+'_'+tail,ok)
    for h,rows in out.items():
        for label,d in rows.items():
            assert d['R']+d['D']==d['union']+d['both']
            assert d['n']==d['neither']+d['union']
            assert d['discordant']==d['union']-d['both']
            d['disagreement_pct']=pct(d['discordant'],d['n'])
            d['one_minus_J_pct']=pct(d['discordant'],d['union'])
            if 0<d['both']<11 and d['union']>=11:
                d['one_minus_J_pct_lower']=round(100*(1-10/d['union']),3)
                d['one_minus_J_pct_lower_from_discordant']=round(100*d['discordant']/(d['discordant']+10),3)
        assert rows['base_all']['n']==10762
    return out


def run(here):
    raw,meas=defaultdict(list),defaultdict(list)
    admit=dict(q("select s,epoch(ti-t0)::integer from base").fetchall())
    prior_drain=dict(q("select s,epoch(earliest-t0)::integer from prior_drain join base using(s)").fetchall())
    for s,ct,wt,tube,st in q("""select s,epoch(ct-t0)::integer,
            epoch(wt-t0)::integer,tube,st from raw join base using(s) order by s,ct,wt,tube""").fetchall():
        raw[s].append(S(ct,wt,tube,st))
    for s,tx,r,d in q("""select s,epoch(tt-t0)::integer,coalesce(r>200,false),
            coalesce(d>200,false) from readings join base using(s) order by s,tt""").fetchall():
        meas[s].append(M(tx,r,d))
    def save(name,obj):
        normal=json.loads(json.dumps(obj))
        (here/(name+'.json')).write_text(json.dumps(safe(normal),indent=2)+'\n',encoding='utf8')
        print(name, 'complete', flush=True)
    save('intervals',statuses(raw))
    for h in (72,24):
        save('status_'+str(h),high(meas,raw,admit,h))
    save('discordance',pure_feed(meas,raw,admit,prior_drain))
