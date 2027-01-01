"""Offline definition audit for synthetic records. Python 3.10+ standard library only."""
from __future__ import annotations
import argparse, collections, csv, json, random, re
from decimal import Decimal, InvalidOperation, localcontext
from fractions import Fraction as F
import tempfile
from html import escape
from pathlib import Path

VERSION = "2.0.0"
STATE = {0:"Unrecorded",1:"Observed reference",2:"Exposed"}
NAMES = ("high","reference")
SOURCES = ("A","B")
def require(ok, msg):
    if not ok:
        raise InputError(msg)
def unique(d):
    out={}
    for k,v in d:
        require(k not in out, "duplicate JSON key")
        out[k]=v
    return out
def typed(x):
    return type(x) is int
def ratio(a,b):
    return a/b if b else None
def show(x, n=3):
    return f"{x:.{n}f}" if x is not None else "—"
def pct(x):
    return show(x*100,2)+"%" if x is not None else "—"
def numeric(v):
    # Values with up to 12 whole and 6 fractional digits. Exact additions via Decimal.
    require(isinstance(v,str) and re.fullmatch(r"-?[0-9]{1,12}(?:\.[0-9]{1,6})?",v),"bad numeric value")
    return Decimal(v)
class InputError(ValueError):
    """Invalid synthetic fixture, no report created."""

def limits(bounds, label):
    require(isinstance(bounds,list) and len(bounds)==2 and numeric(bounds[0])<=numeric(bounds[1]),"specify two ordered values in "+label)
def bounded(value, bounds):
    v=numeric(value)
    if bounds is not None:
        require(numeric(bounds[0])<=v<=numeric(bounds[1]),"value outside declared numerical limits")
    return v

def config(c):
    require(isinstance(c,dict) and (set(c)-{"bounds"})=={"synthetic","coding","continuous","categorical","phase"} and c["synthetic"] is True,"require synthetic fixture and exact config")
    require(isinstance(c["coding"],dict) and set(c["coding"])==set(SOURCES) and all(v in ("three","binary_observed") for v in c["coding"].values()),"bad coding")
    require(isinstance(c["continuous"],list) and isinstance(c["categorical"],dict),"bad covariate schema")
    cov=c["continuous"]+list(c["categorical"])
    require(isinstance(c.get("bounds",{}),dict) and all(k in c["continuous"] for k in c.get("bounds",{})),"undeclared continuous variable in bounds")
    for k,v in c.get("bounds",{}).items():limits(v,"bounds")
    require(len(cov)<=100 and all(isinstance(k,str) for k in cov),"use at most 100 named covariates")
    require(len(cov)==len(set(cov)) and not (set(cov)&{"key","A","B"}),"duplicate covariates")
    require(all(isinstance(v,list) and 2<=len(v)<=24 and all(isinstance(k,str) for k in v) and len(set(v))==len(v) for v in c["categorical"].values()),"bad categorical levels")
    names=cov+[x for v in c["categorical"].values() for x in v]
    require(all(isinstance(v,str) and re.fullmatch("[A-Za-z][A-Za-z_0-9]{0,22}",v) for v in names),"schema labels must be short public names")
    p=c["phase"]
    if p is not None:
        require(isinstance(p,dict) and (set(p)-{"limits"})=={"end_s","block_s","offset_s","ties","rule","cut","k"},"bad phase schema")
        require(typed(p["end_s"]) and typed(p["block_s"]) and 0<p["block_s"]<=p["end_s"]<=999999999,"bad horizon")
        require(p["ties"] in ("min","max") and p["rule"] in ("sum_gt","count_ge","count_lt"),"bad rule")
        if "limits" in p:limits(p["limits"],"event limits")
        numeric(p["cut"])
        require(typed(p["k"]) and p["k"]>=1 and (p["rule"]!="sum_gt" or (p["k"]==1 and numeric(p["cut"])>=0)),"bad count")
        z=p["offset_s"]
        require(isinstance(z,list) and 0<len(z)<=86400 and all(typed(x) for x in z) and z==sorted(set(z)) and z[0]==0 and z[-1]<p["block_s"],"invalid offset grid")
    return ["key","A","B"]+cov
def valid_key(v):
    return isinstance(v,str) and re.fullmatch(r"[A-Za-z0-9_-]{1,40}",v)
def rows(path,fields):
    with Path(path).open("r",encoding="utf-8-sig",newline="")as f:
        r=csv.DictReader(f,strict=True)
        require(r.fieldnames==fields,"unexpected columns or order")
        for x in r:
            require(None not in x and all(v is not None for v in x.values()),"incomplete row")
            yield x
def encode(s,code):
    require(s in (("0","1","2") if code=="three" else ("0","1")),"bad state")
    return int(s)+(code=="binary_observed")
def ingest(c,people):
    fields=config(c)
    by={}
    for x in people:
        require(isinstance(x,dict) and set(x)==set(fields),"unexpected variables or missing column")
        k=x["key"]; require(valid_key(k) and k not in by,"duplicate or invalid key")
        t={s:encode(x[s],c["coding"][s]) for s in SOURCES}
        for v in c["continuous"]:
            t[v]=bounded(x[v],c.get("bounds",{}).get(v)) if x[v]!="" else None
        for v,levels in c["categorical"].items():
            require(x[v]=="" or x[v] in levels,"undeclared category")
            t[v]=x[v] or None
        by[k]=t
    require(by,"empty sample")
    return by

def groups(by,source):
    return {s:{k for k,v in by.items() if v[source]==s} for s in STATE}
def compare(by):
    a,b=[groups(by,v) for v in SOURCES];n=len(by)
    matrix=[[len(a[i]&b[j]) for j in STATE]for i in STATE]
    assert sum(map(sum,matrix))==n
    change={}
    for s,lab in [(2,"high"),(1,"reference")]:
        u=len(a[s]|b[s]);both=matrix[s][s]
        change[lab]=dict(nA=len(a[s]),nB=len(b[s]),both=both,union=u,exit=len(a[s]-b[s]),enter=len(b[s]-a[s]),
            switches=u-both,net_B_minus_A=len(b[s])-len(a[s]),agreement_on_union=ratio(both,u),
            retained_from_A=ratio(both,len(a[s])),retained_from_B=ratio(both,len(b[s])),
            switch_fraction_total=(u-both)/n)
    return matrix,change

def opportunity(m,c):
    n=sum(map(sum,m))
    s={}; available=all(v=="three" for v in c["coding"].values())
    for z,mat in zip(SOURCES,[m,list(zip(*m))]):
        measured=sum(map(sum,mat[1:]));high=sum(mat[2])
        s[z]=dict(n_observed=measured,coverage=measured/n,high_among_observed=ratio(high,measured),high_among_all=high/n)
    parts={"high_gap":(sum(m[i][2] for i in STATE)-sum(m[2]))/n,
           "common_measured_net":(m[1][2]-m[2][1])/n,
           "one_measured_net":(m[0][2]-m[2][0])/n}
    assert abs(parts["high_gap"]-parts["common_measured_net"]-parts["one_measured_net"])<1e-12
    common=m[1][1]+m[1][2]+m[2][1]+m[2][2]
    v=dict(n=n,common=common,A_observed_only=m[1][0]+m[2][0],B_observed_only=m[0][1]+m[0][2],neither=m[0][0],
           high_disagreement_when_both=m[1][2]+m[2][1],high_without_other=m[0][2]+m[2][0],
           net_split=parts,marginals=s,observation_resolution="explicit" if available else "binary_observed_assumed")
    p1,p2=(s[z]["high_among_observed"] for z in SOURCES)
    a,b=(s[z]["coverage"]for z in SOURCES)
    v["symmetric_split"]=None
    if available and None not in (p1,p2):
        a,b=(F(s[z]["n_observed"],n) for z in SOURCES)
        p1,p2=F(sum(m[2]),s["A"]["n_observed"]),F(sum(row[2] for row in m),s["B"]["n_observed"])
        v["symmetric_split"]={"coverage_component":float((b-a)*(p1+p2)/2),"conditional_mix_component":float((p2-p1)*(a+b)/2)}
        assert abs(sum(v["symmetric_split"].values())-parts["high_gap"])<1e-12
    return v

def signed_root(value):
    # Exact rational inputs; one common rounding operation for output.
    with localcontext() as ctx:
        ctx.prec=60
        x=(Decimal(abs(value.numerator))/Decimal(value.denominator)).sqrt()
        return float(-x if value<0 else x)

def moment(left,right,binary):
    def meanvar(x):
        n=len(x)
        if not n:return None,None
        xs=[F(y) for y in x]
        m=sum(xs)/n
        if n==1:return m,None
        return m,m*(1-m) if binary else sum((y-m)**2 for y in xs)/(n-1)
    l,vl=meanvar(left);r,vr=meanvar(right)
    status="ok";alert=False
    smd=None
    if vl is None or vr is None:status="insufficient"
    elif vl+vr==0:status="constant_same" if l==r else "constant_distinct"
    else:
        v=2*(r-l)*abs(r-l)/(vl+vr)
        smd=signed_root(v)
        alert=abs(v)>F(1,100)
    return dict(n_left=len(left),n_right=len(right),left=float(l)if l is not None else None,
                right=float(r) if r is not None else None,smd=smd,status=status,alert=alert)
def composition(by,c):
    aa,bb=(groups(by,z)for z in SOURCES)
    contrasts=[("high",aa[2],bb[2]),("reference",aa[1],bb[1])]
    for z,r in zip(SOURCES,[aa,bb]):
        if c["coding"][z]=="three":contrasts.append((z+"_recorded",r[0],r[1]|r[2]))
    heat=[]
    for contrast,one,two in contrasts:
        for name in c["continuous"]+list(c["categorical"]):
            vals=[[by[k][name]for k in sorted(y)]for y in (one,two)]
            def put(key,left,right,binary):
                heat.append(dict(variable=key,contrast=contrast,**moment(left,right,binary)))
            if any(None in y for y in vals):
                put(name+".missing",*[list(map(lambda t:int(t is None),y)) for y in vals],True)
            non=[[x for x in y if x is not None]for y in vals]
            if name in c["continuous"]:put(name,*non,False)
            else:
                for code in c["categorical"][name]:put(name+"="+code,*[[int(x==code)for x in y]for y in non],True)
    return heat

def collapse(c,by,events):
    p=c["phase"];out=collections.defaultdict(dict);tie=min if p["ties"]=="min" else max
    for x in events:
        require(isinstance(x,dict) and set(x)=={"key","second","value"} and valid_key(x["key"]) and x["key"] in by,"unknown series key")
        require(isinstance(x["second"],str) and re.fullmatch("[0-9]{1,9}",x["second"]),"bad time")
        sec=int(x["second"]);require(0<=sec<p["end_s"],"time outside observation")
        y=bounded(x["value"],p.get("limits"))
        require(y>=0 or "limits" in p,"negative event requires explicit signed limits")
        require(p["rule"]!="sum_gt" or y>=0,"nonnegative increments required")
        z=out[x["key"]];z[sec]=tie(z.get(sec,y),y)
    return out
def labels(series,p,off):
    hit=set();cut=numeric(p["cut"])
    for k,row in series.items():
        total=collections.Counter()
        for sec,y in row.items():
            block=(sec-off)//p["block_s"]
            if p["rule"]=="sum_gt":
                total[block]+=y
                change=total[block]>cut
            else:
                total[block]+=int(y<cut if p["rule"]=="count_lt" else y>=cut)
                change=total[block]>=p["k"]
            if change:
                hit.add(k);break
    return hit
def phase(c,by,ev):
    p=c["phase"]
    if p is None:
        require(ev is None,"no phase configured")
        return None
    require(ev is not None,"events missing")
    obs=collapse(c,by,ev);union=set();core=set(obs);curve=[]
    for t in p["offset_s"]:
        x=labels(obs,p,t);core &= x;union |= x
        if t==0:base=x
        curve.append(dict(offset_s=t,n=len(by),recorded=len(obs),high=len(x),high_fraction_total=len(x)/len(by),
            exit=len(base-x),enter=len(x-base),changed=len(x^base),jaccard=ratio(len(base&x),len(base|x))))
    return dict(n=len(by),recorded=len(obs),always=len(core),ever=len(union),intermittent=len(union-core),never_high_measured=len(obs)-len(union),
        unrecorded=len(by)-len(obs),curve=curve)
def strata(by,c):
    out=[]
    for var,levels in c["categorical"].items():
        for val in levels+([None] if any(row[var] is None for row in by.values()) else []):
            subset={key:row for key,row in by.items() if row[var]==val}
            if subset:
                matrix,change=compare(subset)
            else:
                matrix=[[0]*3 for i in range(3)]
                change=None
            out.append(dict(variable=var,level=val,n=len(subset),matrix=matrix,change=change))
    return out
def run(c,people,ev=None):
    with localcontext() as ctx:
        ctx.prec=50
        return _calculate(c,people,ev)
def _calculate(c,people,ev):
    by=ingest(c,people)
    m,ab=compare(by)
    return dict(version=VERSION,synthetic=True,config=c,n=len(by),matrix=m,change=ab,observation=opportunity(m,c),smd=composition(by,c),strata=strata(by,c),phase=phase(c,by,ev))

def generate(mode,n=3000,seed=69061):
    i=MODES.index(mode)
    c={"synthetic":True,"coding":{"A":"three","B":"three"},"continuous":["score"],"categorical":{"site":["east","west"]},
       "phase":{"end_s":86400,"block_s":21600,"offset_s":list(range(0,21600,900)),
            "ties":["max","min","max"][i],"rule":["sum_gt","count_lt","count_ge"][i],"cut":["80","65","38.5"][i],"k":[1,2,2][i]}}
    c["bounds"]={"score":["0","10"]}
    c["phase"]["limits"]=["0","120"]
    if i==2:c["coding"]={"A":"binary_observed","B":"binary_observed"}
    r=random.Random(seed+i)
    ppl=[];ev=[]
    for num in range(n):
        k="D"+str(num);site=r.choice(["east","west"]);severity=r.randint(0,10)
        row=dict(key=k,score=str(severity)if r.random()>.05 else "",site=site)
        if i==0:
            xs=[];tot=collections.Counter()
            if r.random()<.75:
                for j in range(r.randint(2,9)):
                    sec=r.randrange(86400);val=r.choice([12,21,25,29,37,50,85])
                    xs.append((sec,val))
                    ev.append(dict(key=k,second=str(sec),value=str(val)))
            # Authoritative labels use the tie-collapsed stream.
            uniq={}
            for t,val in xs:
                uniq[t]=max(uniq.get(t,0),val)
            for t,x in uniq.items():tot[t//21600]+=x
            row.update(A=str(1+int(max(uniq.values())>80)) if xs else "0",B=str(1+int(max(tot.values())>80)) if xs else "0")
        if i==1:
            for j,z in enumerate(SOURCES):
                prob=(.13+.072*severity)if j==0 else (.76 if site=="east"else .20)
                vals=[]
                if r.random()<prob:
                    for _ in range(5):
                        t=r.randrange(86400)
                        val=r.randint(60,97)-severity
                        vals.append(val)
                        if j==0:ev.append(dict(key=k,second=str(t),value=str(val)))
                row[z]=str(1+int(min(vals)<65))if vals else "0"
        if i==2:
            for j,z in enumerate(SOURCES):
                vals=[]
                for period in range(4):
                    for dt in [1000,3500]:
                        sec=period*21600+dt
                        val=360+r.randrange(27)+severity
                        vals.append(val)
                        if j==0:ev.append(dict(key=k,second=str(sec),value=f"{val//10}.{val%10}"))
                row[z]=str(int(max(vals)>=385))
        ppl.append(row)
    return c,ppl,ev

MODES=["increments","selective","paired"]


def smd_svg(h):
    contrasts=list(dict.fromkeys(x["contrast"] for x in h))
    if not h:return ""
    cols=list(dict.fromkeys(x["variable"]for x in h));base=max(280,90+12*max(map(len,cols)));w=max(570,base-55+125*len(contrasts));ht=110+34*len(cols)
    def t(x,y,s,col="#20394a",a="middle",size=13):
        return f'<text x="{x}" y="{y}" fill="{col}" text-anchor="{a}" font-size="{size}">{escape(s)}</text>'
    q=[f'<svg role="img" aria-label="Standardized differences by group and recording status" width="{w}" height="{ht}" viewBox="0 0 {w} {ht}" xmlns="http://www.w3.org/2000/svg" font-family="Segoe UI, Arial, sans-serif">',
       '<rect width="100%" height="100%" fill="white"/>',t(12,19,"Group composition and recording differences","#103954","start",15)]
    for i,col in enumerate(cols):q.append(t(12,75+i*34,col.replace('.missing',' missing').replace('=', ' = '),"#20394a","start",12))
    names=dict(high="Exposed",reference="Reference",A_recorded="Recorded A",B_recorded="Recorded B")
    for j,x in enumerate(contrasts):q.append(t(base+j*125,45,names[x]))
    for row in h:
        i=cols.index(row["variable"]);j=contrasts.index(row["contrast"])
        x=base+j*125;y=75+i*34;val=row["smd"]
        # Colormap only; the estimate itself is never clipped.
        if val is None:cl="#e4e7e8";label="—";fg="#29465e"
        else:
            color=(34,99,140)if val<0 else (158,67,9)
            k=min(1,abs(val)/.70)
            cl="#"+"".join(f"{int(251*(1-k)+a*k):02x}"for a in color);fg="#0e2230"if k<.69 else "#fff";label=(f"{val:+.3f}" if abs(val)<1000 else f"{val:+.2e}")
        q.extend([f'<rect x="{x-59}" y="{y-20}" width="118" height="29" rx="2" fill="{cl}" />',t(x,y,label,fg)])
    q.extend([t(12,ht-19,"Gray cells are undefined. Color saturates at an absolute difference of 0.70.","#50606d","start",11),'</svg>'])
    return "\n".join(q)
def curve_svg(z):
    rows=z["curve"]
    def text(x,y,s,a="middle",color="#143849",size=12):
        return f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{a}" fill="{color}" font-size="{size}">{escape(str(s))}</text>'
    w,h=785,288
    chart=[f'<svg role="img" aria-label="Cases and changes by time shift" xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Segoe UI, Arial, sans-serif">',
           '<rect width="100%" height="100%" fill="white"/>',text(10,22,"Changing the cut points with the same records",a="start",size=15)]
    for j,(k,label,color) in enumerate([("high","Number exposed","#126279"),("changed","People changing vs the original cut","#ae4f14")]):
        l=55+j*386;top=max(1,max(i[k] for i in rows))
        for val in sorted({0,top//2,top}):
            y=218-141*val/top
            chart.extend([f'<path d="M{l} {y}h314" stroke="#d7e1e6"/>',text(l-9,y+4,val,"end")])
        chart.append(text(l,53,label,"start",color,14))
        pts=[]
        for i,row in enumerate(rows):
            x=l+314*row["offset_s"]/max(1,rows[-1]["offset_s"]);y=218-141*row[k]/top
            pts.append(f"{x:.2f},{y:.2f}")
            if len(rows)<60:chart.append(f'<circle cx="{x}" cy="{y}" r="2.8" fill="{color}"/>')
            if i in (0,len(rows)-1):chart.append(text(x,241,row["offset_s"],"end" if i else "start"))
        chart.extend([f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{" ".join(pts)}"/>',text(l+150,264,"Shift in seconds")])
    chart.append('</svg>')
    return "\n".join(chart)

def writecsv(path,records):
    if not records:return
    with path.open("w",encoding="utf-8-sig",newline="")as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n");w.writeheader();w.writerows(records)
from .report import review

def save(out,r):
    out.mkdir(parents=True,exist_ok=False)
    (out/"results.json").write_text(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf8")
    (out/"review.html").write_text(review(r),encoding="utf8")
    if r["strata"]:
        rows_out=[]
        for s in r["strata"]:
            row=dict(variable=s["variable"],level=s["level"],n=s["n"])
            row.update({f"A{i}_B{j}":s["matrix"][i][j] for i in STATE for j in STATE})
            rows_out.append(row)
        writecsv(out/"strata.csv",rows_out)
    writecsv(out/"matrix.csv",[dict(A=i,B0=y[0],B1=y[1],B2=y[2])for i,y in enumerate(r["matrix"])])
    writecsv(out/"groups.csv",[dict(group=k,**val)for k,val in r["change"].items()])
    if r["smd"]:
        writecsv(out/"smd.csv",r["smd"]);(out/"smd.svg").write_text(smd_svg(r["smd"]),encoding="utf8")
    if r["phase"] is not None:
        writecsv(out/"phase.csv",r["phase"]["curve"]);(out/"phase.svg").write_text(curve_svg(r["phase"]),encoding="utf8")

def load_fixture(root):
    c=json.loads((root/"config.json").read_text(encoding="utf-8-sig"),object_pairs_hook=unique,
                 parse_constant=lambda x:require(False,"invalid JSON number"))
    fields=config(c)
    require((root/"events.csv").exists()==(c["phase"] is not None),"event file inconsistent with configuration")
    series=rows(root/"events.csv",["key","second","value"]) if c["phase"] is not None else None
    return run(c,rows(root/"paired.csv",fields),series)

def command():
    parser=argparse.ArgumentParser(description="Compare two phenotypes with synthetic fixtures. Inputs stay offline.")
    ps=parser.add_subparsers(dest="task",required=True)
    for k in ("demo","example","audit"):
        p=ps.add_parser(k)
        p.add_argument("--out",type=Path,required=True,help="a new folder")
        if k=="audit":p.add_argument("--fixtures",type=Path,required=True)
        if k=="example":p.add_argument("--pattern",choices=MODES,default=MODES[0])
    opt=parser.parse_args()
    try:
        require(not opt.out.exists() and not opt.out.is_symlink(),"select a new output folder")
        if opt.task=="audit":
            result=load_fixture(opt.fixtures)
        opt.out.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=opt.out.parent) as t:
            stage=Path(t)/"report"
            if opt.task=="demo":
                for name in MODES:
                    c,people,events=generate(name)
                    save(stage/name,run(c,people,events))
            elif opt.task=="example":
                stage.mkdir()
                c,people,events=generate(opt.pattern)
                (stage/"config.json").write_text(json.dumps(c,indent=2)+"\n",encoding="utf8")
                writecsv(stage/"paired.csv",[{v:r[v] for v in config(c)}for r in people])
                writecsv(stage/"events.csv",events)
            else:
                save(stage,result)
            require(not opt.out.exists() and not opt.out.is_symlink(),"select a new output folder")
            stage.rename(opt.out)
        print({"audit":"Done. Open review.html in the output folder.",
               "demo":"Done. Open selective/review.html in the output folder.",
               "example":"Done. The output folder contains a synthetic CSV template and its configuration."}[opt.task])
    except InputError as exc:parser.error(str(exc))
    except (ValueError,OSError,TypeError,InvalidOperation,KeyError,csv.Error,RecursionError,OverflowError) as exc:
        parser.error("check input files, declared formats and output path ("+type(exc).__name__+")")
