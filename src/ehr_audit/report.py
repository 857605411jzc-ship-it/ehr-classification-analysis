"""Self-contained HTML report. Uses native disclosure and form controls only."""
from html import escape
from . import STATE, ratio, show, pct, smd_svg, curve_svg, VERSION

STYLE="""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';form-action 'none';base-uri 'none'">
<title>Who changed groups? | Definition audit</title>
<style>
:root{--ink:#183747;--teal:#106c6a;--sub:#46606d;--surface:#fff;--soft:#eff5f6;--amber:#9b4619;--line:#cfdde1}
*{box-sizing:border-box}
body{font:16px/1.52 'Segoe UI',Arial,sans-serif;color:var(--ink);background:#f4f7f7;margin:0}
main{max-width:960px;margin:auto;padding:30px 40px 40px;background:var(--surface)}
h1,h2,h3,p{margin:0 0 .45em}h1{font:700 clamp(27px,4.3vw,40px)/1.12 Georgia,serif}
.kicker{color:var(--teal);font-weight:700;letter-spacing:.09em;text-transform:uppercase;font-size:.76rem;margin-bottom:10px}
h2{font-size:1.31rem;line-height:1.25}
h3{font-size:1.02rem;margin-top:16px}p{max-width:80ch}
section{border-top:1px solid var(--line);padding:22px 0 18px}
nav{display:flex;flex-wrap:wrap;gap:12px 22px;padding-bottom:18px}
nav a,summary{font-size:.91rem;color:var(--teal);font-weight:600}
nav a{text-underline-offset:3px}summary{cursor:pointer;padding:8px 0}
.tally{display:flex;flex-wrap:wrap;margin:22px 0 20px;padding-left:14px;border-left:4px solid var(--teal);gap:12px 34px}
.tally div{font-size:14px;color:var(--sub)}.tally b{display:block;color:var(--ink);font-size:1.6rem;font-weight:650;line-height:1.15}
.callout{color:var(--amber);font-weight:650}.note,footer{font-size:.9rem;color:var(--sub)}
.scroll{width:100%;overflow:auto;margin:10px 0}
table{border-collapse:collapse;min-width:420px;width:100%;font-variant-numeric:tabular-nums;font-size:.92rem}
th,td{padding:7px 10px;text-align:right;vertical-align:middle;border-bottom:1px solid var(--line)}
tr:nth-child(even){background:var(--soft)}th{background:var(--ink);color:white;font-weight:500}th:first-child,td:first-child{text-align:left}
svg{display:block;height:auto;max-width:100%}
.flow{width:100%;height:17px;display:flex;margin:12px 0;border-radius:4px;overflow:hidden}.flow span:nth-child(1),.key em:nth-child(1):before{background:#146d74}.flow span:nth-child(2),.key em:nth-child(2):before{background:#bc5d2a}.flow span:nth-child(3),.key em:nth-child(3):before{background:#71899c}
.key{display:flex;flex-wrap:wrap;gap:10px 20px;font-size:.92rem;margin-bottom:18px}
.key em{font-style:normal}.key em:before{display:inline-block;border-radius:2px;content:"";height:11px;width:11px;margin-right:6px}
label{display:flex;align-items:flex-start;padding:7px 0;gap:10px;cursor:pointer}input{accent-color:var(--teal);width:18px;height:18px;flex-shrink:0}
label:has(:checked){color:var(--teal)}footer{padding-top:8px}
@media(max-width:600px){main{padding:22px 15px}body{font-size:15px}.scroll svg{max-width:none;width:700px}}
@media print{body{background:white;font-size:11pt}main{padding:0}nav{display:none}table{font-size:10pt}
table,svg,.flow,label,tr{break-inside:avoid}h2,h3{break-after:avoid}.scroll{overflow:visible}}
</style></head><body><main>"""

def p(text,role=""):
    return '<p class="'+role+'">'+escape(text)+'</p>'
def table(rows,label):
    parts=['<div class="scroll" tabindex="0"><table aria-label="'+escape(label)+'">']
    for i,row in enumerate(rows):
        if i==0:parts.append("<thead>")
        tag="th" if i==0 else "td"
        parts.append("<tr>"+"".join(f'<{tag}>{escape(str(x))}</{tag}>'for x in row)+"</tr>")
        if i==0:parts.append("</thead><tbody>")
    return "".join(parts)+"</tbody></table></div>"
def details(title,content):
    return "<details><summary>"+escape(title)+"</summary>"+content+"</details>"
def flow(seq,side="A"):
    n=sum(seq)
    if n==0:return p("No observed reference group under "+side+". Retention cannot be estimated.","callout")
    out=['<div class="flow" aria-hidden="true">']
    for a in seq:out.append(f'<span style="width:{100*a/n:.7f}%"></span>')
    out.append('</div><div class="key">')
    for v,t in zip(seq,["Still reference","Now exposed","Unrecorded"]):
        out.append(f'<em>{t} <b>{v:,}</b> ({pct(v/n)})</em>')
    return "".join(out)+"</div>"

def review(r):
    n=r["n"];m=r["matrix"];g=r["change"];o=r["observation"];z=r["phase"];h=r["smd"];s=o["marginals"]
    ref=g["reference"];ex=g["high"]
    alerts=[row for row in h if row["alert"]]
    blocked=[row for row in h if row["status"]!="ok"]
    ans=[STYLE,'<div class="kicker">Synthetic example &nbsp; / &nbsp; Definition audit</div>',
        '<h1>Who changed groups?</h1>',
        p(f"Among {n:,} people, definition A classified {ex['nA']:,} as exposed and B classified {ex['nB']:,}. "
          f"In all, {ex['exit']:,} lost that classification and {ex['enter']:,} gained it."),
        '<div class="tally">'+''.join(f'<div><b>{v}</b>{lab}</div>' for v,lab in [
            (format(ex['switches'],','),'Changed exposure status'),
            (pct(ex['agreement_on_union']),'Exposed group overlap'),
            (pct(ref['agreement_on_union']),'Reference group overlap')])+'</div>',
        '<nav><a href="#reference">Reference group</a><a href="#observed">Measurement</a><a href="#balance">Composition</a><a href="#timing">Timing</a><a href="#check">Checklist</a></nav>',
        '<section id="reference"><h2>1 &nbsp; Who remained in the reference group?</h2>',
        p(f"A had {ref['nA']:,} observed people who did not meet the exposure rule. Under B, {m[1][1]:,} remained in that group, {m[1][2]:,} became exposed and {m[1][0]:,} lacked a record."),
        flow([m[1][1],m[1][2],m[1][0]]),
        details("Reverse the comparison, starting with B",p(f"Of {ref['nB']:,} people in the B reference group, the counts below show their status under A.")+
                flow([m[1][1],m[2][1],m[0][1]],"B")),
        table([["A to B",*STATE.values(),"Total"]]+[[STATE[i],*m[i],sum(m[i])]for i in STATE]+[["Total",*map(sum,zip(*m)),n]],"Rows refer to A and columns to B"),
        table([["Group","A","B","Left A","Joined B","Both / either","Overlap"]]+[[name,x["nA"],x["nB"],x["exit"],x["enter"],f'{x["both"]} / {x["union"]}',pct(x["agreement_on_union"])] for name,x in [("Exposed",ex),("Reference",ref)]],"Group turnover"),
        p("Rows show A, columns show B. Overlap divides the shared count by the number in either group. A dash means that the denominator is zero or the estimate is undefined.","note"),
        '</section><section id="observed"><h2>2 &nbsp; Was the measurement missing?</h2>',
        p(f"Of {ex['switches']:,} people whose exposure status changed, {o['high_without_other']:,} had a record on one side only. The other {o['high_disagreement_when_both']:,} had measurements under both definitions."),
        table([["Definition","Measured","Coverage","Exposed among measured","Exposed overall"]]+[[k,x["n_observed"],pct(x["coverage"]),pct(x["high_among_observed"]),pct(x["high_among_all"])]for k,x in s.items()],"Measurements and denominators")]
    if o["observation_resolution"]!="explicit":
        ans.append(p("The binary input assumes that everyone was measured. Confirm that zero really means an observed reference result.","callout"))
    parts=o["net_split"]
    ans.append(p("The overall difference (B minus A) was %+.2f percentage points. Those measured under both definitions contributed %+.2f points and those measured under one contributed %+.2f points."%tuple(100*parts[k] for k in ["high_gap","common_measured_net","one_measured_net"])))
    if o["symmetric_split"]:
        b=o["symmetric_split"]
        ans.append(details("Separate coverage from the exposure rate among those measured",
            p("An alternative decomposition gives %+.2f percentage points for the change in coverage and %+.2f points for the change in exposure among those measured. These terms sum to the same difference. Keep the two decompositions separate."%(100*b["coverage_component"],100*b["conditional_mix_component"]))))
    else:ans.append(p("The coverage decomposition requires explicit observation states and measured people under both definitions.","note"))
    ans.append('</section><section id="balance"><h2>3 &nbsp; Which measured characteristics changed?</h2>')
    if not h:ans.append(p("No baseline characteristics were supplied."))
    else:
        count=len(h)-len(blocked)
        msg=(f"{len(alerts)} of {count} estimable comparisons exceeded 0.10 in absolute standardized mean difference." if count else "None of the standardized differences could be estimated.")
        if blocked and count:msg+=f" {len(blocked)} could not be estimated."
        ans.append(p(msg,"callout" if alerts or not count else ""))
        ans.append(p("This threshold prompts a closer look. It does not establish clinical importance. Exposure and reference columns compare B with A. Recorded columns compare people with a measurement against those without one.","note"))
        if alerts:
            x=max(alerts,key=lambda v:abs(v["smd"]))
            ans.append(p("Largest shift in "+label(x["contrast"])+" for "+x["variable"].replace('.missing',' missing').replace('=', ' = ')+f' ({x["smd"]:+.3f}).'))
        if any(row["status"]=="constant_distinct" for row in h):
            ans.append(p("At least one pair of groups has different constant values. A standardized difference cannot express this separation.","callout"))
        ans.append('<div class="scroll" tabindex="0">'+smd_svg(h)+'</div>')
        ans.append(details("See all denominators and undefined values",table([["Comparison","Characteristic","Left n","Right n","SMD","Interpretation"]]+[
            [label(x["contrast"]),x["variable"],x["n_left"],x["n_right"],show(x["smd"]),meaning(x)]for x in h],"Standardized differences")))
    if r["strata"]:
        def stratum(x):
            entry=x["change"]
            return [x["variable"],x["level"] or "Not recorded",x["n"]]+[pct(entry[i]["agreement_on_union"]) if entry else "—" for i in ("high","reference")]
        ans.append(details("Inspect each declared category, including empty groups",
            table([["Characteristic","Level","People","Exposed overlap","Reference overlap"]]+[stratum(x)for x in r["strata"]],"Group overlap by category")))
    ans.append('</section><section id="timing"><h2>4 &nbsp; Does moving the cut point change the group?</h2>')
    if z is None:ans.append(p("No time series was supplied. Paired labels alone do not show sensitivity to time boundaries."))
    else:
        a=r["config"]["phase"];summary=z["curve"]
        rule=("A block sum must exceed "+a["cut"]+"." if a["rule"]=="sum_gt" else
            f'At least {a["k"]} distinct times in a block must have readings '+("below " if a["rule"]=="count_lt" else "at or above ")+a["cut"]+".")
        ans.extend([p(f'Across {len(summary):,} cut points, {z["ever"]:,} people ever qualified, {z["always"]:,} always qualified and {z["intermittent"]:,} moved in and out. The event stream covered {z["recorded"]:,} of {n:,} people.'),
        p(f'This separate experiment uses the same event stream at every shift. The window runs from zero to just before {a["end_s"]:,} seconds. Each block spans {a["block_s"]:,} seconds. Readings at the same time contribute their {"minimum" if a["ties"]=="min" else "maximum"}. '+rule,"note"),
        '<div class="scroll" tabindex="0">'+curve_svg(z)+'</div>',
        p("Each axis uses its own scale. Only the tested shifts are shown. Untested shifts may give different results.","note")])
        if len(summary)<=400:
            ans.append(details("Inspect movement from the original cut point",table([["Shift (s)","Exposed","Left","Entered","Changed","Overlap"]]+[
                [x["offset_s"],x["high"],x["exit"],x["enter"],x["changed"],pct(x["jaccard"])]for x in summary],"Movement by shift")))
        else:ans.append(p("See phase.csv for all tested shifts."))
    ans.append('</section><section id="check"><h2>5 &nbsp; Reference checks</h2>')
    questions=["Can I identify the bedside source and distinguish an observed reference from a missing measurement?",
               "Did I check who entered and left both groups, as well as their totals?",
               "Do measurement patterns differ across definitions or measured characteristics?",
               "Are the observation window, tie rule and cut points clinically defensible?",
               "What independent evidence could distinguish measurement validity from a prognostic association?"]
    ans+=[f'<label><input type="checkbox"><span>{q}</span></label>' for q in questions]
    ans.append('</section><footer>Version '+VERSION+' · Offline synthetic demonstration. Checklist marks are local to this page. This page has no external connections.</footer></main></body></html>')
    return "\n".join(ans)

def label(key):
    return dict(high="Exposed",reference="Reference",A_recorded="Recording under A",B_recorded="Recording under B")[key]
def meaning(x):
    if x["status"]=="ok":return "Review" if x["alert"] else "Within threshold"
    return {"constant_same":"Same constant","constant_distinct":"Different constants","insufficient":"Fewer than two values"}[x["status"]]
