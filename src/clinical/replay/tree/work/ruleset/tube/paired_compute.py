"""Only source availability and recorded high/non-high measurements."""
from collections import namedtuple, defaultdict, Counter
import json
from common import q, safe
from compute import S, H, SPECS, pick, flags, pct

Reading=namedtuple('Reading','t obs_r obs_d high_r high_d')
RULES=[
    'savegap12_each_only_from_entry',
    'valid12gap_each_only_from_entry',
    'valid12gap_each_from_entry',
    'savegap12_each_from_entry',
    'valid12gap_each_veto',
]


def eligible(readings,rows,first_drain,rule):
    if rule.endswith('_from_entry') and first_drain<readings[-1].t:
        return []
    spec=SPECS[rule.split('_')[0]]
    result=[]
    for a in readings:
        _,feed,drain,only=flags(pick(rows,a.t,spec))
        if not feed or drain or ('_only_' in rule and not only):
            continue
        if rule.endswith('_veto') and any(x.st=='drain' and a.t-12*H<=x.ct<a.t for x in rows):
            continue
        result.append(a)
    return result


def summarize(g,readings):
    r=any(x.obs_r for x in readings)
    d=any(x.obs_d for x in readings)
    rh=any(x.high_r for x in readings)
    dh=any(x.high_d for x in readings)
    assert r or d
    assert not rh or r
    assert not dh or d
    g['n']+=1
    g['R_observed']+=r
    g['D_observed']+=d
    g['both_observed']+=r and d
    g['discordant']+=rh!=dh
    g['both_observed_high_union']+=r and d and (rh or dh)
    g['both_observed_discordant']+=r and d and rh!=dh
    g['both_observed_only_R_high']+=d and rh and not dh
    g['both_observed_only_D_high']+=r and dh and not rh
    g['opposite_unobserved']+=(rh and not d) or (dh and not r)
    g['R_high_no_D_record']+=rh and not d
    g['D_high_no_R_record']+=dh and not r
    g['both_high']+=rh and dh
    g['any_high']+=rh or dh


def protected(g,old):
    assert g['n'] == g['R_observed']+g['D_observed']-g['both_observed']
    assert g['discordant']==g['both_observed_discordant']+g['opposite_unobserved']
    assert g['opposite_unobserved']==g['R_high_no_D_record']+g['D_high_no_R_record']
    assert g['both_observed_discordant']==g['both_observed_only_R_high']+g['both_observed_only_D_high']
    assert g['both_observed_high_union']==g['both_observed_discordant']+g['both_high']
    assert g['both_observed_high_union']+g['opposite_unobserved']==g['any_high']
    assert all(safe(g[key])==old[label] for key,label in
               [('n','n'),('discordant','discordant'),('both_high','both'),('any_high','union')])
    out=dict(g)
    def protected_pair(a,b):
        if any(0<g[j]<11 for j in (a,b)):
            for j in (a,b):
                out[j]='<11' if 0<g[j]<11 else 'withheld'
    protected_pair('R_high_no_D_record','D_high_no_R_record')
    protected_pair('both_observed_only_R_high','both_observed_only_D_high')
    x,y=g['both_observed_discordant'],g['both_observed_high_union']
    out['both_observed_pct']=pct(g['both_observed'],g['n'])
    out['paired_disagreement_pct']=pct(x,g['both_observed'])
    out['share_of_disagreements_no_opposite_pct']=pct(g['opposite_unobserved'],g['discordant'])
    out['paired_one_minus_J_pct']=pct(x,y)
    if 0<g['both_high']<11:
        out['any_high']='withheld'
        out['both_observed_high_union']='withheld'
        if x>=11:
            out['both_observed_high_union_range']=[x+1,min(x+10,g['both_observed'])]
            out['paired_one_minus_J_pct_range']=[100*x/(x+10),100*x/(x+1)]
    if any(0<g[i]<11 for i in ('both_observed_discordant','opposite_unobserved')):
        for i in ('both_observed_high_union','both_observed_discordant','opposite_unobserved',
                  'R_high_no_D_record','D_high_no_R_record','both_observed_only_R_high','both_observed_only_D_high'):
            out[i]='<11' if 0<g[i]<11 else 'withheld'
        out['paired_one_minus_J_pct']=None
        out['paired_disagreement_pct']=None
        out['share_of_disagreements_no_opposite_pct']=None
    return safe(out)


def run(here):
    raw,meas=defaultdict(list),defaultdict(list)
    prior=dict(q("select s,epoch(earliest-t0)::integer from prior_drain join base using(s)").fetchall())
    for s,ct,wt,tube,st in q("""select s,epoch(ct-t0)::integer,
            epoch(wt-t0)::integer,tube,st from raw join base using(s) order by s,ct,wt,tube""").fetchall():
        raw[s].append(S(ct,wt,tube,st))
    for s,t,r,d,rh,dh in q("""select s,epoch(tt-t0)::integer,r is not null,d is not null,
            coalesce(r>200,false),coalesce(d>200,false) from readings join base using(s)
            order by s,tt""").fetchall():
        meas[s].append(Reading(t,r,d,rh,dh))
    ref=json.loads((here/'discordance.json').read_text())
    results={}
    for h in (24,72):
        groups={rule:Counter() for rule in RULES}
        for s,seq in meas.items():
            vals=[v for v in seq if v.t<h*H]
            if not vals: continue
            for rule in RULES:
                ok=eligible(vals,raw[s],prior.get(s,10**8),rule)
                if ok: summarize(groups[rule],ok)
        results[str(h)]={key:protected(g,ref[str(h)][key]) for key,g in groups.items()}
    (here/'paired.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
