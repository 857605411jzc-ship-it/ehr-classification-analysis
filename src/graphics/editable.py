"""Build editable tables from aggregate inputs."""
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP
import os, argparse, csv, hashlib, io, json, re, zipfile
from datetime import datetime, timezone
from docx import Document
from docx.shared import Mm,Pt,RGBColor
from docx.oxml import OxmlElement as E
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.table import WD_TABLE_ALIGNMENT as TableAlign,WD_CELL_VERTICAL_ALIGNMENT as Vertical
if not __debug__:raise RuntimeError('Checks are required')
repo=Path(os.environ['GRV_GRAPHICS_ROOT'])
ROOT=repo/'tables'
LOCK={'facts.csv':'d24ffad8ee48d8e0255d1eaefbf9817068fd33526ca19259b41d120d62c46caf',
      'disclosure.json':'6ffbdc1bad0fee63a3b1fe309522ea5a517328a619b33fff9bad252762b5a05a'}
def source(name):
    b=(ROOT/'inputs'/name).read_bytes()
    if hashlib.sha256(b).hexdigest()!=LOCK[name]:raise ValueError(f'Input integrity failure: {name}')
    return b.decode('utf-8-sig')
FACT={r['id']:r for r in csv.DictReader(io.StringIO(source('facts.csv')))}
PUB=json.loads(source('disclosure.json'))
assert len(FACT)==303
SEEN=set()
REFERENCES=[]
PART=''
def pick(k):
    if type(k)==int:k=f'G{k:03}' if k>0 else f'B3-{-k:04}'
    SEEN.add(k)
    return FACT[k]
def val(k):return D(pick(k)['value'])
def count(k):
    a=val(k)
    assert int(a)==a and a>=11,k
    return int(a)
def base(k):
    a=D(pick(k)['base'])
    assert int(a)==a and a>=11
    return int(a)
def f(q,dp=0):
    return format(D(q).quantize(D(1).scaleb(-dp),rounding=ROUND_HALF_UP),f'.{dp}f').replace('-','−')
def n(k):return str(count(k))
def raw(k,ft):
    a=pick(k)
    assert a['format']==ft
    return a['printed'].replace(',','')
def frac(k):
    a=pick(k)
    if a['format']=='f':
        s=raw(k,'f')
        v,m=map(int,s.split('/'))
    else:
        v,m=count(k),base(k)
        s=f'{v}/{m}'
    assert 11<=v<=m and m-v>=11
    return s
def rr(k):return n(k)+' ('+f(100*val(k)/base(k),1)+')'
def rrfrac(k):return frac(k)+' ('+f(100*val(k)/base(k),1)+'%)'
def ci(k,pct=False):
    def v(i):
        if pick(i)['format']:return raw(i,'P2' if pct else 'v2')
        return f(val(i)*(100 if pct else 1),2)
    z,a,b=map(v,[-k,-k-4,-k-5])
    u=lambda t:D(t.replace('−','-'))
    assert u(a)<=u(z)<=u(b)
    return z+' ('+a+' to '+b+')'
def attach(k):
    global PART
    PART=k
    SEEN.clear()
def grouped(s):
    """Format integer counts without changing decimals, year labels or field codes."""
    if re.fullmatch(r'\d{4}–\d{4}',s) and PART=='1':return s
    if 'PMID ' in s:return s
    def token(m):
        if m.group(1): return m.group()
        return format(int(m.group()),',')
    return re.sub(r'(itemid \d+|excludes \d+|rates for 2022|in 2023|(?<![\d,])\d+\.\d+)|(?<![\d.,])\d{4,}(?![\d,]|\.\d)',token,s)
def line(*cells):
    cells=[grouped(s)for s in cells]
    REFERENCES.append({'table':PART,'label':cells[0],'ids':' '.join(sorted(SEEN)),'display':' | '.join(cells)})
    SEEN.clear()
    return list(cells)
def intro(txt):return line(txt)
def n4(i):return f'N4-{i:03}'
def t1():
    hdr=line('Characteristic','All starts\nn = '+n(1),'24 h landmark\nn = '+n(3),'72 h landmark\nn = '+n(4))
    def series(k,dp):
        def t(j):
            a,b,c=[f(val(n4(j+d)),dp)for d in range(3)]
            return b+' ('+a+'–'+c+')'
        return [t(k+o)for o in (0,31,62)]
    def numeric(l,i):return line(l,*[rr(n4(i+d))for d in (0,31,62)])
    rows=[line('Age, years',*series(1,0)),numeric('Female',25),line('Time since ICU admission, h',*series(5,2))]
    rows.append(intro('Patient anchor period'))
    for i,t in enumerate(range(2008,2023,3)):
        rows.append(numeric(f'{t}–{t+2}',27+i))
    for label,k in [
        ('ICU before the first eligible start',0),('Medical or coronary care',5),('Cardiovascular',6),
        ('Surgical or trauma',7),('Neurological',8),('Other or mixed',9),
        ('Documented treatment or procedure',0),('Invasive ventilation',11),('Evidence of recent surgery',13),
        ('Vasopressor',14),('Sedative',15),('Opioid',16),('Charlson score from previous admissions',0),
        ('No prior coded history',28),('Score 0',29),('Score 1–2',30),('Score ≥3',31),
        ('Availability of baseline information',0),('Respiratory source present',12),('Medication source present',17),
        ('All four measures available',19)]:
        rows.append(line(label,*[rr(k+x) for x in (0,27,54)])if k else intro(label))
    rows.append(intro('Physiology before the first eligible start'))
    for k,label,dp in [(9,'Lowest mean arterial pressure, mmHg',0),(13,'Highest heart rate, beats/min',0),
                       (17,'Highest creatinine, mg/dL',1),(21,'Lowest platelet count, 10⁹/L',0)]:
        rows.append(line(label,*series(k,dp)))
        rows.append(line('Missing, n',*(['—']*3 if k<17 else [n(n4(k+3+o))for o in (0,31,62)])))
    assert len(rows)==39 and '10,762' in hdr[1]
    return [('' ,[68,34,34,34],hdr,rows,(1,2,3),())],[
        'Values are counts (%) or medians (interquartile ranges) of observed values. Percentages use column totals. The cohorts overlap. Anchor periods may differ from admission years.',
        'Measurements cover up to 24 h in the intensive care unit (ICU) before the first eligible formula start, before capping or imputation. Age and time since admission were complete. Dashes withhold linked counts to protect small cells.']
def t2():
    blocks=[]
    a=intro('A   Standardized risk (%) or difference (pp) by landmark')
    hdr=line('Landmark','72 h','','24 h','')
    rows=[line('Full cohort, n',n(4),'',n(3),''),
          line('Common support, n',n(154),'',n(160),''),
          line('Record and measure','Full cohort\ndeaths / n','Common support\nestimate (95% CI)','Full cohort\ndeaths / n','Common support\nestimate (95% CI)')]
    for s,m,j,t in [('Feeding residual',1,133,244),('Gastric tube output',36,135,246)]:
        rows.append(intro(s))
        rows.append(line('High',frac(-j),ci(m,True),frac(-t),ci(m+135,True)))
        rows.append(line('Measured ≤200 mL',frac(-j+1),ci(m+8,True),frac(-t+1),ci(m+143,True)))
        rows.append(line('Risk difference','—',ci(m+16),'—',ci(m+151)))
    rows.append(line('Difference in risk differences','—',ci(71),'—',ci(206)))
    blocks.append((a[0],[41,24.5,40,24.5,40],hdr,rows,(1,2,3,4),(11,)))
    b=intro('B   Same patients at the 72 h landmark, with support for both windows (n = '+n(173)+')')
    rows=[line('Difference in risk differences',ci(95),ci(87),ci(103))]
    blocks.append((b[0],[47,40,40,43],line('Measure, pp (95% CI)','First 24 h','First 72 h','72 h minus 24 h'),rows,(1,2,3),()))
    c=intro('C   Mutually exclusive groups in the full 72 h landmark cohort (n = '+n(4)+')')
    rows=[]
    for label,i in [('Both high',247),('Only feeding residual high',256),('Only gastric output high',266),('Neither high',276)]:
        def g(x,scale=1):return f(val(-i-x)*scale,1)
        rows.append(line(label,frac(-i),g(2,100)+' ('+g(3,100)+' to '+g(4,100)+')',g(6)+' ('+g(5)+'–'+g(7)+')'))
    blocks.append((c[0],[56,26,45,43],line('High readings (>200 mL)','Deaths / n','Crude risk, %\n(Wilson 95% CI)','Infusion hours\n(median and IQR)'),rows,(1,2,3),()))
    label=intro('D   Absolute change in the paired contrast among successful draws (pp)')
    rows=[]
    for name,i in [('72 h, re-estimate design',118),('72 h, 40 imputation cycles',121),('24 h, re-estimate design',229),('24 h, 40 imputation cycles',232)]:
        vals=[f(val(-i-k),4)for k in (1,2)]if i<220 else [raw(-i-k,'v4')for k in (1,2)]
        ok=n(-i)+'/'+str(base(-i))if i<220 else raw(-i,'f')
        rows.append(line(name,ok,*vals))
    blocks.append((label[0],[60,45,32,33],line('Stress test','Successful / planned','Median','Maximum'),rows,(1,2,3),(0,)))
    failures=[k for k in FACT if k.startswith('QC72-') and k!='QC72-FAIL']
    assert len(failures)==val('QC72-FAIL')==base(-118)-val(-118)
    assert all(pick(k)['stopped']=='joint' for k in failures)
    eff=[D(pick(k)['essJoint'])for k in failures]
    assert max(eff)<100
    foot=line('All '+f(val('QC72-FAIL'))+' failed draws passed the 72 h check alone. For joint support, the minimum effective sample size ranged from '+f(min(eff),2)+' to '+f(max(eff),2)+', below 100. Changes among successful draws cannot establish stability across all draws.')[0]
    return blocks,[
        'A. Death counts and denominators refer to the full landmark cohorts. Standardized risks use common support. B uses joint support at 72 h. Each model keeps unrecorded status separate. The contrast subtracts the gastric-output risk difference from the feeding-residual risk difference before rounding. Each risk difference compares high (>200 mL) with measured non-high (≤200 mL). The 72 h contrast in A is primary.',
        'C. Neither high includes people with no measurement. Infusion hours count time with positive formula flow once, even when intervals overlap.',
        'D. Each change compares a stress test with its matching main analysis. '+foot+' CI denotes confidence interval, pp percentage points and IQR interquartile range.']
def t3():
    blocks=[]
    def select(k):
        SEEN.add(k)
        return PUB['input'][k],PUB['bounds'][k]
    def interval(t):
        a,b=t
        return str(a)if a==b else f'{a}–{b}'
    def held(k):
        q,z=select(k)
        return interval(z['bounds'][q['keep']])
    prefix=next(k[:-1] for k,v in PUB['input'].items() if k.endswith('-0') and all(k[:-1]+str(j) in PUB['input'] for j in range(4)))
    d=PUB['input'][prefix+'0']
    assert d['N']==count(1)
    for i in range(3):
        assert d['counts'][f'r{i}']==sum(count(106+3*i+j)for j in range(3))
        assert d['counts'][f'c{i}']==sum(count(106+3*j+i)for j in range(3))
    m=d['counts']['r1'];c=d['counts']['c1']
    assert m==base(214) and c==base(215) and 2*c<m
    assert count(110)==count(127) and m+c-count(110)==base(127)
    head=intro(f'A   Where did the {m} adults in the feeding-residual reference group go?')
    hdr=line('Information added at each step','Adults retained','Adults now high','Adults with no output record','Extra cells needed')
    options=[]
    for i in range(4):
        q,z=select(prefix+str(i))
        assert z['direction']==0 and z['sign'][1]<0
        if i==0:s=f'Row and column totals only.\nOutput reference group, n = {c}'
        if i==1:
            assert count(114)==q['counts']['2,2']
            s=n(114)+' high in both sources'
        if i==2:
            a=f(100*val(127)/base(127),2)
            assert q['percent'][0][2]==a
            s=f'{a}% overlap between the two reference groups'
        if i==3:
            assert count(111)==q['counts']['1,2']
            assert z['bounds']==[[count(j)]*2 for j in (109,110,111)]
            s=n(111)+' now high by gastric output'
        options.append(line(s,*[interval(z['bounds'][j])for j in (1,2,0)],str(z['full'])))
    blocks.append((head[0],[61,31,23,29,26],hdr,options,(1,2,3,4),(2,3)))
    head=intro('B   How much can readers recover without individual records?')
    hdr=line('Study and unit','Starting group','What the counts establish','What to check')
    def extension(tab):
        with (repo/'extension'/'public'/tab).open(encoding='utf-8-sig')as fh:return list(csv.DictReader(fh))
    cases={r['id']:r for r in extension('verified/results.csv')}
    details={r['author']:r for r in extension('sources.csv')}
    def sec(k):
        SEEN.add(k)
        return cases[k]
    def ref(k):
        r=sec(k)
        assert int(r['retention_col'])==1
        return json.loads(r['reference'])
    def lim(k,field='retention',index=None):
        v=json.loads(sec(k)[field])
        return interval(v if index is None else v[index])
    numbers = {'Liu': 35, 'Steinmann': 36, 'Yimer': 37}
    def ident(author,unit):
        r=details[author]
        return author+' ('+r['year']+')\n'+unit+'\nPMID '+r['pmid']+f' [{numbers[author]}]'
    rows=[]
    with (repo/'index'/'source_list.csv').open(encoding='utf-8-sig')as inf:
        wr=next(r for r in csv.DictReader(inf) if r['citation'].startswith('Wisk LE'))
    early,late='Wisk-M','Wisk-strata'
    x,a=select(early);y,b=select(late)
    assert a['sign'][0]<0<a['sign'][1] and b['sign'][0]>0 and b['full']==1
    year=re.search(r'\b(20\d\d);',wr['citation'])[1]
    rows.append(line(f"Wisk ({year})\nRespondents\nPMID {wr['PMID']} [34]",
        f"Long COVID. The Jones rule classifies {x['N']-x['counts']['r0']} of {x['N']} as negative.",
        f"Also negative by Pagen, {held(early)}. With self-report strata (eTable 7), {held(late)}.",
        "More than half stayed negative. Ask for the exact count negative by both rules."))
    lk='Liu5-Results_counts';lf='Liu5-Results_plus_S5'
    k,ret,missing=ref(lf)
    assert lim(lk)==lim(lf)==str(ret) and sec(lk)['extra']=='1' and sec(lf)['extra']=='0'
    rows.append(line(ident('Liu','Outpatient notes'),
        f"Lung cancer screening. Structured fields mark {k+ret+missing} notes as ineligible.",
        f"The reported totals fix {ret} as still ineligible. Between {lim(lk,'bounds',0).replace('–',' and ')} could now qualify.",
        f"Check supplement Table 5. Text extraction classifies {k} as eligible and leaves {missing} unknown."))
    sk='Steinmann-T3_codes_only';sf='Steinmann-T3_plus_T4'
    k,ret,missing=ref(sf)
    assert sec(sk)['extra']=='1' and sec(sf)['extra']=='0'
    rows.append(line(ident('Steinmann','Person-quarters'),
        f"No inpatient RSV code in {k+ret+missing} person-quarters in 2023.",
        f"Table 3 allows {lim(sk)} with outpatient contact but no code. Table 4 fixes this at {ret}.",
        f"Separate {k} with an outpatient code from {missing} without an eligible outpatient contact."))
    y0='Yimer-M0';yf='Yimer-M2'
    k,ret,missing=ref(yf)
    assert sec(y0)['extra']=='2'and sec(yf)['extra']=='0'
    rows.append(line(ident('Yimer','Patients'),
        f"No primary care code for psoriatic arthritis in {k+ret+missing} patients.",
        f"Margins allow {lim(y0)} with a specialist visit but no disease evidence. Table 1 gives {ret}.",
        f"Separate {k} with specialist evidence from {missing} without a recorded visit at the linked clinic."))
    blocks.append((head[0],[32,42,48,48],hdr,rows,(),()))
    return blocks,[
       'A. The first 72 hours in the same '+format(d['N'],',')+' adults as Fig. 2. Each reference group had a reading and none >200 mL. Even the upper bound from the margins is below half of the original group. Column endpoints need not occur together.',
       'Extra cells count the fewest exact entries that guarantee all three destinations under every compatible table. Report the numbers retained and newly high when release is permitted. Never reconstruct a deliberately suppressed count.',
       'For reference totals r and c, the shared count equals (r + c)J/(1 + J), where J is the overlap as a fraction. A small rounding error ΔJ shifts the count by approximately (r + c)ΔJ/(1 + J)². The same precision can leave several possible counts in larger cohorts.',
       'B. Each comparison uses its own unit. The set illustrates what different reports permit. RSV denotes respiratory syncytial virus. PMID identifies the source in PubMed.']

INK='142D40'
MUTED='344C5C'
GREEN='006956'
AQUA='DFF2EA'
LIGHT='EDF2F5'
WHITE='FFFFFF'
BG='F5F8FA'
FOOT='314858'
SPECS={
    '1': ('Characteristics at the first eligible formula start',t1,9.15,11.55,1.35),
    '2': ('In-hospital mortality under two definitions of a high reading',t2,9.15,11.5,1.70),
    '3': ('How much of the original reference group can readers trace?',t3,9.6,12.1,3.15)
}
def node(parent,tag,**kw):
    e=E('w:'+tag)
    for k,v in kw.items():e.set(qn('w:'+k),str(v))
    parent.append(e)
    return e
def text(p,t,size,lead,bold=False,color=INK,align=Align.LEFT,top=0,bottom=0,keep=False):
    pf=p.paragraph_format
    pf.space_before=Pt(top);pf.space_after=Pt(bottom);pf.line_spacing=Pt(lead)
    pf.keep_together=True;pf.keep_with_next=keep;pf.widow_control=True
    p.alignment=align
    r=p.add_run(t)
    r.font.name='Arial';r.font.size=Pt(size);r.bold=bold
    r.font.color.rgb=RGBColor.from_string(color)
    return r
def standard_doc(label):
    doc=Document()
    s=doc.sections[0];s.page_width=Mm(210);s.page_height=Mm(297)
    s.top_margin=s.bottom_margin=Mm(16)
    s.left_margin=s.right_margin=Mm(20)
    s.header_distance=s.footer_distance=Mm(7)
    style=doc.styles['Normal'];style.font.name='Arial';style.font.size=Pt(10)
    doc.core_properties.author=''
    doc.core_properties.last_modified_by=''
    doc.core_properties.title=label
    doc.core_properties.comments=''
    doc.core_properties.created=doc.core_properties.modified=datetime(2000,1,1,tzinfo=timezone.utc)
    return doc
def write_doc(doc,file):
    b=io.BytesIO();doc.save(b)
    with zipfile.ZipFile(b)as z,zipfile.ZipFile(file,'w')as w:
        for p in sorted(z.namelist()):
            inf=zipfile.ZipInfo(p,(2000,1,1,0,0,0));inf.compress_type=zipfile.ZIP_DEFLATED
            w.writestr(inf,z.read(p))
def grid(doc,widths,header,rows,numcols,em,sz,lead,pad):
    assert sum(widths)==170
    t=doc.add_table(rows=len(rows)+1,cols=len(header))
    t.autofit=False;t.alignment=TableAlign.CENTER
    tpr=t._tbl.tblPr
    border=node(tpr,'tblBorders')
    for k in ['top','left','bottom','right','insideH','insideV']:
        node(border,k,val='single'if k=='bottom'else'nil',sz=6,color='96AAB6')
    cm=node(tpr,'tblCellMar')
    for k,v in [('top',pad),('bottom',pad),('left',3.2),('right',3.2)]:
        node(cm,k,w=int(20*v),type='dxa')
    for col,w in zip(t.columns,widths):col.width=Mm(w)
    band=0
    for i,items in enumerate([header]+rows):
        row=t.rows[i];tr=row._tr.get_or_add_trPr()
        node(tr,'cantSplit')
        landmark=header[0]=='Landmark'
        paired=landmark and i<=2
        if i==0 or (landmark and i<=3):node(tr,'tblHeader')
        for cell,w in zip(row.cells,widths):cell.width=Mm(w)
        single=len(items)==1
        if single:row.cells[0].merge(row.cells[-1])
        if paired:
            row.cells[3].merge(row.cells[4])
            row.cells[1].merge(row.cells[2])
        is_hdr=i==0 or items[0].startswith('Paired change') or (landmark and i==3)
        is_em=(i-1) in em
        if not is_hdr and not single:band+=1
        color=WHITE if is_hdr else GREEN if is_em or single else INK
        fill=INK if is_hdr else AQUA if is_em else LIGHT if single else WHITE if band%2 else BG
        for j,u in enumerate(items):
            if paired and j in (2,4):continue
            c=row.cells[j];node(c._tc.get_or_add_tcPr(),'shd',fill=fill)
            c.vertical_alignment=Vertical.CENTER
            p=c.paragraphs[0]
            if u=='Missing, n':p.paragraph_format.left_indent=Mm(3)
            emph=is_hdr or single or is_em or (not numcols and j==0)
            al=Align.CENTER if (paired or is_hdr) and j in numcols else Align.RIGHT if j in numcols else Align.LEFT
            text(p,u,sz,lead,emph,color,al,keep=is_hdr or single or paired)
    return t
def build_doc(key,out):
    attach(key)
    title,maker,sz,lead,pad=SPECS[key]
    label='Table '+key+'. '+title
    doc=standard_doc(label)
    text(doc.add_paragraph(style='Heading 1'),label,13.0,17.5,True,INK,bottom=6,keep=True)
    blocks,notes=maker()
    for j,(panel,widths,header,rows,numcols,em) in enumerate(blocks):
        if panel:
            text(doc.add_paragraph(style='Heading 2'),panel,10.4,13.0,True,GREEN,top=6 if j else 1,bottom=3.0,keep=True)
        grid(doc,widths,header,rows,numcols,em,sz,lead,pad)
    for j,t in enumerate(notes):text(doc.add_paragraph(),t,9.1,11.55,False,FOOT,top=6 if j==0 else 3)
    fpath=out/f'Table_{key}.docx'
    write_doc(doc,fpath)
    reread=Document(fpath)
    assert len(reread.tables)==len(blocks)
    for tab,(_,_,hdr,rows,_,_)in zip(reread.tables,blocks):
        assert len(tab.rows)==len(rows)+1
        for i,(r,expected) in enumerate(zip(tab.rows,[hdr]+rows)):
            if hdr[0]=='Landmark' and i<=2:
                assert [c.grid_span for c in r._tr.tc_lst]==[1,2,2]
                expected=[expected[0],expected[1],expected[1],expected[3],expected[3]]
            assert [c.text for c in r.cells]==(expected*len(r.cells) if len(expected)==1 else expected)
    assert [p.text for p in reread.paragraphs][-len(notes):]==notes
    return fpath

def run(out):
    out.mkdir(parents=True,exist_ok=True)
    for key in SPECS:
        build_doc(key,out)
    assert len(REFERENCES)>0 and all(r['table'] in SPECS for r in REFERENCES)
    with (out.parent/'rows.csv').open('w',encoding='utf-8-sig',newline='')as stream:
        w=csv.DictWriter(stream,fieldnames=list(REFERENCES[0]))
        w.writeheader()
        w.writerows(REFERENCES)
