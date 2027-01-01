"""Independent patient history, admission location, procedure and drug stream."""
from stream_large import *
from functools import lru_cache
def gz(n):
    return gzip.open(M/(n+'.csv.gz'),'rt',encoding='utf8',newline='')
def prefix(n,k):
    with gz(n) as f:
        next(f)
        for row in f:yield row.split(',',k)[:k]
def category(x):
    if not x:return None
    for j,patterns in enumerate((('Medical Intensive Care Unit','Coronary Care Unit'),
            ('Cardiac Vascular Intensive Care Unit',),('Surgical Intensive Care Unit','Trauma SICU'),('Neuro',)),1):
        if x.startswith(patterns):return j
    return 5
@lru_cache(maxsize=None)
def bits(v,c):
    a,b,d=c[:3],c[:4],c[:5]
    if v=='9':
        m=(a in ('410','412'),
           a=='428' or d in '39891 40201 40211 40291 40401 40403 40411 40413 40491 40493'.split() or '4254'<=b<='4259',
           a in ('440','441') or b in '0930 4373 4471 5571 5579 V434'.split() or '4431'<=b<='4439',
           '430'<=a<='438' or d=='36234',
           a=='290' or b in ('2941','3312'),
           '490'<=a<='505' or b in '4168 4169 5064 5081 5088'.split(),
           a=='725' or b in '4465 7100 7101 7102 7103 7104 7140 7141 7142 7148'.split(),
           a in ('531','532','533','534'),
           a in ('570','571') or b in '0706 0709 5733 5734 5738 5739 V427'.split() or d in '07022 07023 07032 07033 07044 07054'.split(),
           b in '2500 2501 2502 2503 2508 2509'.split(),
           b in '2504 2505 2506 2507'.split(),
           a in ('342','343') or b in '3341 3440 3441 3442 3443 3444 3445 3446 3449'.split(),
           a in ('582','585','586','V56') or b in '5880 V420 V451'.split() or '5830'<=b<='5837' or d in '40301 40311 40391 40402 40403 40412 40413 40492 40493'.split(),
           '140'<=a<='172' or '1740'<=b<='1958' or '200'<=a<='208' or b=='2386',
           b in ('4560','4561','4562') or '5722'<=b<='5728',
           a in ('196','197','198','199'),
           a in ('042','043','044'))
    else:
        assert v=='10'
        m=(a in ('I21','I22') or b=='I252',
           a in ('I43','I50') or b in 'I099 I110 I130 I132 I255 I420 I425 I426 I427 I428 I429 P290'.split(),
           a in ('I70','I71') or b in 'I731 I738 I739 I771 I790 I792 K551 K558 K559 Z958 Z959'.split(),
           a in ('G45','G46') or 'I60'<=a<='I69' or b=='H340',
           a in ('F00','F01','F02','F03','G30') or b in ('F051','G311'),
           'J40'<=a<='J47' or 'J60'<=a<='J67' or b in 'I278 I279 J684 J701 J703'.split(),
           a in ('M05','M06','M32','M33','M34') or b in 'M315 M351 M353 M360'.split(),
           a in ('K25','K26','K27','K28'),
           a in ('B18','K73','K74') or b in 'K700 K701 K702 K703 K709 K713 K714 K715 K717 K760 K762 K763 K764 K768 K769 Z944'.split(),
           b in 'E100 E101 E106 E108 E109 E110 E111 E116 E118 E119 E120 E121 E126 E128 E129 E130 E131 E136 E138 E139 E140 E141 E146 E148 E149'.split(),
           b in 'E102 E103 E104 E105 E107 E112 E113 E114 E115 E117 E122 E123 E124 E125 E127 E132 E133 E134 E135 E137 E142 E143 E144 E145 E147'.split(),
           a in ('G81','G82') or b in 'G041 G114 G801 G802 G830 G831 G832 G833 G834 G839'.split(),
           a in ('N18','N19') or b in 'I120 I131 N032 N033 N034 N035 N036 N037 N052 N053 N054 N055 N056 N057 N250 Z490 Z491 Z492 Z940 Z992'.split(),
           a in ('C43','C88') or any(lo<=a<=hi for lo,hi in [('C00','C26'),('C30','C34'),('C37','C41'),('C45','C58'),('C60','C76'),('C81','C85'),('C90','C97')]),
           b in 'I850 I859 I864 I982 K704 K711 K721 K729 K765 K766 K767'.split(),
           a in ('C77','C78','C79','C80'),a in ('B20','B21','B22','B24'))
    return sum(x<<i for i,x in enumerate(m))
def score(z):
    if z is None:return None
    b=[(z>>i)&1 for i in range(17)]
    return sum(b[:8])+max(b[8],3*b[14])+max(b[9],2*b[10])+max(2*b[13],6*b[15])+2*(b[11]+b[12])+6*b[16]
def profile():
    co=readco()
    p={x['pid']:x for x in co}
    stay={x['s']:x['pid'] for x in co}
    adm={x['hadm']:x['pid'] for x in co}
    z={j:{'pid':j} for j in p}
    for j,sex,age,anchor,era in prefix('hosp/patients',5):
        if j in p:
            t=datetime.fromisoformat(p[j]['ti'])
            z[j].update(age=int(age)+t.year-int(anchor),sex=sex,era=era,icu_hours=(datetime.fromisoformat(p[j]['t0'])-t).total_seconds()/3600)
    for _,_,s,icu in prefix('icu/icustays',4):
        if s in stay:z[stay[s]].update(icu=icu,u5=category(icu))
    hist=defaultdict(list)
    at={}
    for j,h,t,end in prefix('hosp/admissions',4):
        if j not in p:continue
        if p[j]['hadm']==h:at[j]=t
        elif end and end<p[j]['t0']:hist[j].append((h,end))
    prior={(j,h):(datetime.fromisoformat(at[j])-datetime.fromisoformat(t))<=timedelta(days=365)
           for j in hist for h,t in hist[j] if t<at[j]}
    assert all(h!=p[j]['hadm'] for j,h in prior)
    hset=defaultdict(set)
    for j,h in prior:hset[j].add(h)
    coded=defaultdict(set)
    flags={}
    with gz('hosp/diagnoses_icd') as f:
        rr=csv.reader(f);next(rr)
        for j,h,_,cd,v in rr:
            if (j,h) not in prior or not cd.strip() or v not in ('9','10'):continue
            coded[j].add(h)
            for idx in range(1+int(prior[j,h])):
                flags[j,idx]=flags.get((j,idx),0)|bits(v,cd)
    groups=defaultdict(list)
    pacu=set()
    with gz('hosp/transfers') as f:
        reader=csv.reader(f);next(reader)
        for _,h,key,_,unit,t,end in reader:
            if h not in adm or not t or not unit:continue
            j=adm[h];lo,hi=p[j]['ti'],p[j]['t0']
            if t>=hi:continue
            if unit=='PACU' and end and end<hi and 0<=(datetime.fromisoformat(lo)-datetime.fromisoformat(end)).total_seconds()<=86400:
                pacu.add(j)
            if (not end or (end>lo and end>t)):groups[j].append((t,int(key),unit,end))
    svc=defaultdict(list)
    with gz('hosp/services') as f:
        reader=csv.reader(f);next(reader)
        for _,h,t,_,unit in reader:
            if h in adm and unit and t and t<p[adm[h]]['t0']:svc[adm[h]].append((t,int('surg' in unit.lower() or unit=='ORTHO')))
    out=[]
    for x in co:
        j=x['pid'];cc=score(flags.get((j,0)))
        ward=sorted(groups[j])
        first=[k for k in ward if k[0]<=x['ti']]
        final=[k for k in ward if not k[3] or k[3]>=x['t0']]
        def latest(seg):
            z=[k[2]for k in seg if k[0]==seg[-1][0]]
            return (z[0] if len(set(z))==1 else None,len(z),int(len(set(z))>1))
        f_unit,f_n,f_conflict=latest(first)
        p_unit,p_n,p_conflict=latest(final)
        tlast=max((a for a,b in svc[j]),default='')
        sx={b for a,b in svc[j] if a==tlast}
        z[j].update(hist_n=len(hset[j]),coded_n=len(coded[j]),mask17=flags.get((j,0)),cci=cc,cci365=score(flags.get((j,1))),
              histcat=0 if cc is None else (1 if cc==0 else (2 if cc<=2 else 3)),
              pacu=int(j in pacu),surg_service=next(iter(sx)) if len(sx)==1 else None,
              from_unit=f_unit,pre_unit=p_unit,
              pre_u5=category(p_unit) or 5,last_seen=ward[-1][2] if ward else None,
              on_entry=len(first),at_start=len(final),ward_n=len(ward),
              from_u5=category(f_unit) or 5,exact_entry=sum(k[0]==x['ti'] for k in ward),
              entry_latest_n=f_n,entry_conflict=f_conflict,pre_latest_n=p_n,pre_conflict=p_conflict,
              first_seen=int(any(w[2]==z[j]['icu'] for w in ward)),
              first_class_seen=int(any(category(w[2])==z[j]['u5'] for w in ward)),
              start_matches_entry=int(bool(f_unit and f_unit==p_unit)),
              any_change=int(len({w[2] for w in ward})>1),
              any_class_change=int(len({category(w[2]) for w in ward})>1))
        out.append(z[j])
    save('profile_py',out)
def therapy():
    co=readco()
    dx={x['s']:(x['pid'],x['ti'],*window(x)) for x in co}
    terms=['received','operated','invasive','vent_src','pressor','sedative','opioid','med_src']
    out={x['pid']:{'pid':x['pid'],**{k+su:0 for su in ('','_nn')for k in terms}} for x in co}
    with gz('icu/d_items') as f:eligible={x['itemid'] for x in csv.DictReader(f) if x['category']=='Medications' and x['linksto']=='inputevents'}
    vas=set('221906 221289 221749 221662 222315 229617 229630 229631 229632 229709 229764'.split())
    sed=set('222168 225150 229420 221668 221385'.split())
    opi=set('221744 225942 225972 221833 225154 225973'.split())
    for proc in (True,False):
        name='icu/procedureevents' if proc else 'icu/inputevents'
        with gz(name) as f:
            header=next(csv.reader(f))
            idx=header.index('statusdescription')
            for ln in f:
                if ln[18:26] not in dx:continue
                a=next(csv.reader([ln]))
                s,st,ed,wt,k=a[2],a[4],a[5],a[6],a[7]
                j,ti,lo,hi=dx[s]
                if not(st and ed and wt and st<hi and ed>ti and ed>st and wt<hi and a[idx] and a[idx]!='Rewritten'):continue
                hits=[]
                if proc:
                    if k=='225469':hits.append('received')
                    if k=='225478' and ed<=hi:hits.append('operated')
                    if ed>lo and k in ('225792','225794'):
                        hits.append('vent_src')
                        if k=='225792':hits.append('invasive')
                elif ed>lo and k in eligible:
                    infusion=finite(a[10])>0 and a[idx]!='Bolus'
                    if infusion or finite(a[8])>0:
                        hits.append('med_src')
                        if k in vas and infusion:hits.append('pressor')
                        if k in sed:hits.append('sedative')
                        if k in opi:hits.append('opioid')
                for hit in hits:
                    out[j][hit]=1
                    if wt>=st:out[j][hit+'_nn']=1
    save('therapy_py',list(out.values()))
if __name__=='__main__':
    guard(lambda:[{'profile':profile,'therapy':therapy}[arg]() for arg in sys.argv[1:]])
