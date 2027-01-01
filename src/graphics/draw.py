"""Render figures from aggregate inputs."""
import gc
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as Q
import csv, argparse,hashlib,json,os,tempfile,sys
if not __debug__:raise SystemExit("Enable Python assertions to check all displays.")
_temp=tempfile.TemporaryDirectory()
os.environ['MPLCONFIGDIR']=_temp.name
os.environ['SOURCE_DATE_EPOCH']='946684800'
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch
from PIL import Image,ImageChops
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,
 'svg.fonttype':'path','svg.hashsalt':'classification','axes.unicode_minus':True,'text.hinting':'none'})
I='#142D40';M='#425869';R='#00689E';O='#B64612';T='#006956';F='#EDF2F5';G='#BFCDD5';W='#FFFFFF';L='#DFF2EA';B='#E2F1FA';A='#FCEDDF'
repo=Path(os.environ['GRV_GRAPHICS_ROOT'])
root=repo/'figures'
labels=[]; geometry=[]; paths={}
def records(name):
 src=repo/'extension'/name
 paths['extension/'+name]=hashlib.sha256(src.read_bytes()).hexdigest()
 return list(csv.DictReader(src.open(encoding='utf-8-sig')))

def data(name,h):
 b=(root/'inputs'/name).read_bytes()
 if hashlib.sha256(b).hexdigest()!=h:raise ValueError('Wrong aggregate input: '+name)
 return json.loads(b)
E=data('empirical.json','d7dd9ad7493c09db3d4671d51550889148d16b6e4942de269c8d429290b96b87')
S=data('theory.json','bdd2612a4c51f8e26a7973f7fc8a8f3f973fa7d55d422a5f4072f09ab234b82c')
used={};cur=''
def value(i,key='value'):
 k=i if isinstance(i,str)else ('G%03d'%i if i>0 else 'B3-%04d'%-i)
 used[cur].add(k);return D(E[k][key])
def n(i):
 v=value(i);assert v==int(v)
 return int(v)
def den(i):return int(value(i,'base'))
def pc(i):return 100*value(i)/den(i)
def fmt(x,k=0,sign=False):
 v=D(str(x)).quantize(D(1).scaleb(-k),rounding=ROUND_HALF_UP)
 return format(v,('+'if sign else '')+f',.{k}f').replace('-','−')
def num(i):return fmt(n(i))
def ci(i):
 a,b,c=[value(-j)for j in (i,i+4,i+5)]
 assert b<a<c
 return (float(a),float(b),float(c),fmt(a,2,True)+' ('+fmt(b,2)+' to '+fmt(c,2)+')')
def inp(tab):
 used[cur].update(f'{tab}.{i}'for i in range(len(S[tab])))
 return S[tab]
def pct(q):return float(100*Q(q))
def begin(tag):
 global cur
 cur=tag;used.setdefault(tag,set())
class Page:
 def __init__(self,w,h):
  self.w,self.h=w,h
  self.fig=plt.figure(figsize=(w/25.4,h/25.4),facecolor=W,dpi=170)
  self.ax=self.fig.add_axes([0,0,1,1]);self.ax.set(xlim=(0,w),ylim=(h,0));self.ax.set_axis_off()
  self.texts=[]
 def box(self,x,y,w,h,col=F,border='none',lw=.6,z=1):
  assert w>=0 and h>=0 and 0<=x<=x+w<=self.w+.001 and 0<=y<=y+h<=self.h+.001
  self.ax.add_patch(Rectangle((x,y),w,h,facecolor=col,edgecolor=border,linewidth=lw,zorder=z))
 def line(self,x,y,X,Y,c=G,lw=.65,ls='-',z=2):
  self.ax.plot([x,X],[y,Y],color=c,lw=lw,ls=ls,solid_capstyle='butt',zorder=z)
 def arrow(self,x,y,X,Y,c=M):
  self.ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=8,shrinkA=0,shrinkB=0,color=c,linewidth=.8,zorder=2))
 def tx(self,x,y,s,z=8,c=I,b=False,a='left',mask=False):
  t=self.ax.text(x,y,str(s),fontsize=z,color=c,weight='bold'if b else 'normal',ha=a,va='center',linespacing=1.23,zorder=7,bbox=dict(facecolor=W,edgecolor='none',pad=.4)if mask else None)
  self.texts.append(t)
 def mid(self,x,y,s,z=8,c=I,b=False,mask=False):self.tx(x,y,s,z,c,b,'center',mask)
 def end(self,x,y,s,z=8,c=I,b=False):self.tx(x,y,s,z,c,b,'right')
 def panel(self,x,y,ch,s):
  self.box(x,y-2.5,5,5,I);self.mid(x+2.5,y,ch,8.2,W,True);self.tx(x+7,y,s,9.1,I,True)
 def dot(self,x,y,c,m='o',ms=5.8,hollow=False):
  self.ax.plot(x,y,ls='',marker=m,mfc=W if hollow else c,ms=ms,mec=c if hollow else W,mew=.85 if hollow else .55,zorder=5)
 def qa(self):
  issues=[]
  for dpi in [170,600]:
   self.fig.set_dpi(dpi)
   self.fig.canvas.draw();r=self.fig.canvas.get_renderer();b=self.fig.bbox;seen=[]
   for t in self.texts:
    a=t.get_window_extent(renderer=r)
    if a.x0<0 or a.y0<0 or a.x1>b.x1 or a.y1>b.y1:issues.append('clip '+t.get_text())
    for u,v in seen:
     if min(a.x1,u.x1)-max(a.x0,u.x0)>0 and min(a.y1,u.y1)-max(a.y0,u.y0)>0:issues.append('pair '+v+' / '+t.get_text())
    seen.append((a,t.get_text()))
  self.fig.set_dpi(170)
  return sorted(set(issues))
 def export(self,out):
  name=out/f'Fig{cur}_{self.w}mm'
  issues=self.qa()
  if issues:raise ValueError((name.name,issues))
  geometry.append([cur,self.w,self.h,min(t.get_fontsize()for t in self.texts),len(self.texts),len(issues)])
  for t in self.texts:
   labels.append([cur,self.w,*t.get_position(),t.get_fontsize(),t.get_text()])
  assert min(t.get_fontsize()for t in self.texts)>=7.5
  self.fig.savefig(name.with_suffix('.pdf'),metadata={'CreationDate':None,'Title':'Figure '+cur})
  self.fig.savefig(name.with_suffix('.svg'),metadata={'Date':None,'Title':'Figure '+cur})
  self.fig.savefig(name.with_suffix('.png'),dpi=600)
  with Image.open(name.with_suffix('.png'))as png:
   rgb=png.convert('RGB')
   rgb.save(name.with_suffix('.tif'),compression='tiff_lzw',dpi=(600,600))
   dpi=png.info['dpi']
   png.close()
   with Image.open(name.with_suffix('.tif'))as tif:
    for y in range(0, tif.height, 256):
     box=(0,y,tif.width,min(tif.height,y+256))
     assert ImageChops.difference(rgb.crop(box),tif.crop(box)).getbbox() is None
    rgb.close()
    assert all(abs(d-600)<.1 for d in dpi+tif.info['dpi'])
    assert all(abs(px-mm*600/25.4)<=1 for px,mm in zip(tif.size,(self.w,self.h)))
  plt.close(self.fig)
  print(name.name,len(self.texts),'labels. Dimensions, DPI, pixel equality and label geometry passed.',flush=True)

def f1(w):
 wide=w==170; p=Page(w,134 if wide else 176)
 mid=w/2
 def step(x):return 'F4-%02d'%x
 p.panel(3,5,'A','Who entered the cohort?')
 p.end(w-3,5,'MIMIC-IV v3.1',7.9,M)
 parts=[(num(step(1)),'ICU stays',num(step(2))+' people'),
        (num(step(9)),'Positive-volume segments',num(step(7))+' of '+num(step(6))+' products retained'),
        (num(step(11)),'Stays with a segment','Before checking start times')]
 for i,(v,lab,sub)in enumerate(parts):
  if wide:
   x=27+58*i
   p.box(x-24,12,48,22);p.mid(x,17.4,v,12,I,True)
   p.mid(x,24,lab,8.2,I,True);p.mid(x,29.4,sub,7.8,M)
   if i<2:p.arrow(x+24.5,23,x+33.5,23)
  else:
   y=12+19*i
   p.box(3,y,79,15);p.mid(19.5,y+7.5,v,10.8,I,True)
   p.tx(35,y+4.9,lab,8.1,I,True);p.tx(35,y+10.2,sub,7.75,M)
   if i<2:p.arrow(mid,y+15,mid,y+18.6)
 if wide:
  p.line(143,34,143,37,M);p.line(mid,37,143,37,M)
 y=41 if wide else 70
 p.arrow(mid,y-4,mid,y,M)
 p.box(3,y,w-6,17,I)
 p.mid(mid,y+5.3,'First eligible formula start per adult',8.7,W,True)
 p.mid(mid,y+12,num(1),12.7,W,True)
 p.mid(mid,y+22,'The record comparison includes all eligible starts.',8.1,M)
 y+=32
 p.panel(3,y,'B','Who entered the risk comparisons?')
 for x,a,b,h in [(w*.254,3,160,24),(w*.746,4,154,72)]:
  wid=73 if wide else 37
  c=M if h==24 else T
  assert n(1)>n(a)>=n(b)
  p.box(x-wid/2,y+6,wid,16,L if h==72 else F)
  p.mid(x,y+10.5,f'In ICU beyond {h} h',8.2,c,True);p.mid(x,y+17,num(a),11.6,I,True)
  p.arrow(x,y+22,x,y+26,c)
  p.box(x-wid/2,y+26,wid,15,W,c)
  p.mid(x,y+30.5,'Common support',7.9,c,True);p.mid(x,y+36.7,num(b),11.1,I,True)
 assert n(173)<=n(154)
 p.arrow(w*.746,y+41,w*.746,y+45,T)
 if wide:
  p.box(90.3,y+45,73,14,L)
  p.mid(w*.746,y+49,'Both windows at the 72 h landmark',8,T,True)
  p.mid(w*.746,y+55.1,num(173),10.7,I,True)
  p.tx(7,y+49,'The two landmark cohorts overlap.',8,I,True)
  p.tx(7,y+55,'Both charting and saving precede each cutoff.',7.8,M)
 else:
  p.box(3,y+45,w-6,14,L)
  p.mid(mid,y+49,'Both windows at the 72 h landmark',8,T,True)
  p.mid(mid,y+55.1,num(173),10.7,I,True)
  p.mid(mid,y+64.5,'The two landmark cohorts overlap.',8,I,True)
  p.mid(mid,y+69.5,'Both charting and saving precede each cutoff.',7.8,M)
 return p

def f2(w):
 wide=w==170;p=Page(w,186 if wide else 234)
 p.tx(3,5,'Feeding residual',8.6,R,True)
 p.mid(w/2,5,'vs',7.7,M)
 p.end(w-3,5,'Gastric output',8.6,O,True)
 p.mid(w/2,11,num(1)+' adults   •   Highest reading in each source (mL)',7.6,M)
 step=10 if wide else 8.6
 for i,offset in enumerate([86,106]):
  x=(3+85*i)if wide else 3; y=19 if wide else 18+44*i
  p.panel(x,y,'AB'[i],['24 hours','72 hours'][i])
  p.end(x+78,y,'Gastric output',8.1,O,True)
  p.tx(x,y+7,'Residual',7.8,R,True)
  vals=[[n(offset+3*u+v)for v in range(3)]for u in range(3)]
  assert sum(map(sum,vals))==n(1)
  for j,txt in enumerate(['Absent','≤200','>200']):
   p.mid(x+29.5+19.5*j,y+7,txt,8,O,True)
   p.end(x+16.5,y+15+step*j,txt,8,R,True)
   for k in range(3):
    hit=j==k and k>0
    p.box(x+20+19.5*k,y+15-step/2+.3+step*j,19,step-.6,T if hit else G if j==k else B if i and j==1 else F)
    p.mid(x+29.5+19.5*k,y+15+step*j,fmt(vals[j][k]),9.6,W if hit else I,hit or (i and j==1))
  if i:p.box(x+19.4,y+15+step/2-.35,59.2,step+.7,'none',R,1,4)
 y=64 if wide else 102
 p.mid(w/2,y,'Absent = no record. A recorded zero is measured.',7.55,M)
 p.line(3,y+5,w-3,y+5)
 y+=12
 p.panel(3,y,'C','Overlap at 72 hours')
 pos=[51,84,118,153] if wide else [25,42,57,75]
 for x,lab,c in zip(pos,['Residual only','Both','Output only','Overlap']if wide else['Residual','Both','Output','Overlap'],[R,T,O,I]):
  p.mid(x,y+8,lab,7.8,c,True)
 for dy,start,lab in [(15,129,'High'),(26,126,'Reference'if wide else'≤200')]:
  p.tx(3,y+dy,lab,8.1,I,True)
  q=36 if wide else 17; length=96 if wide else 48
  assert sum(n(start+i)for i in range(3))==den(start+1)
  for j,c in enumerate([R,T,O]):
   p.mid(pos[j],y+dy,num(start+j),9.1 if wide else 8.5,c,True)
   a=length*n(start+j)/den(start+1);p.box(q,y+dy+2.9,a,1.7,c);q+=a
  p.mid(pos[3],y+dy,fmt(pc(start+1),2)+'%',9.8 if wide else 8.35,I,True)
 if wide:
  p.mid(w/2,y+35,'Overlap is the intersection divided by the union of the two groups in each row.',7.8,M)
  y+=46
 else:
  p.mid(w/2,y+34,'Overlap = shared / union. Outer counts are exclusive.',7.5,M)
  y+=43
 # Strong visual priority for the original reference row. Cards deliberately ordered by clinical destination.
 m=vals[1];ref=sum(m)
 assert ref==n(126)+n(127) and m[1]==n(127) and vals[2][2]==n(122)
 assert n(121)==n(124)+n(125) and n(119)==den(122)
 p.box(2,y-5,w-4,28 if wide else 37,I)
 p.box(4,y-2.5,5,5,W);p.mid(6.5,y,'D',8.3,I,True)
 p.tx(11,y,'Where did the '+fmt(ref)+' patients go?',8.5,W,True)
 if wide:
  p.end(w-6,y,'Feeding residual ≤200 mL by 72 h',7.7,W)
 else:
  p.mid(w/2,y+6,'Feeding residual ≤200 mL by 72 h',7.8,W)
  y+=7
 for j,(v,lab,col,cc)in enumerate([(m[1],'Retained',L,T),(m[2],'High output',A,O),(m[0],'No record',F,I)]):
  wid=(w-10)/3;xx=4+j*(wid+1)
  p.box(xx,y+4,wid,16 if wide else 18,col)
  p.mid(xx+wid/2,y+9.5,fmt(v),12.3,cc,True)
  p.mid(xx+wid/2,y+16,lab,8.1 if wide else 7.6,cc,True)

 # Short, matched-laboratory comparisons use aggregate admission counts.
 comp=records('clinical/overall.csv')
 smd=records('clinical/smd.csv')
 assert len(comp)==4 and len(smd)==20
 gap=max(abs(D(i['signed_SMD_B_minus_A']))for i in smd)
 keep=[next(i for i in comp if(i['source'],i['marker'])==key)for key in [('EICU','lactate'),('MIMIC','glucose')]]
 y+=30 if wide else 30
 p.panel(3,y,'E','Same test, different windows')
 if wide:
  p.end(w-3,y,'Post-registration comparisons of adult admissions',7.7,M)
  p.mid(w/2,y+6.5,'ICU entry as time zero. [0, 24) vs [−6, 18) h. Each ratio gives shared reference admissions / union.',7.65,M)
  y+=14
  start=58
  runbar=85
 else:
  p.tx(3,y+6,'Adult admissions. ICU entry = 0 h. Exploratory.',7.5,M)
  p.tx(3,y+11,'[0, 24) vs [−6, 18) h. Reference overlap uses the union.',7.5,M)
  y+=18
  start=35
  runbar=30
 for i,(test,r) in enumerate(zip(['eICU lactate','MIMIC-IV glucose'],keep)):
  y0=y+i*7.2;inc=int(r['stayed']);cnt=int(r['reference']);union=cnt+int(r['B_ref'])-inc
  assert inc+int(r['crossed'])+int(r['absent'])==cnt
  val=fmt(100*D(inc)/union,2);assert r['Jaccard_pct']==val
  p.tx(3,y0,test,8.1,I,True)
  if wide:p.end(start-2,y0,fmt(inc)+' / '+fmt(union),7.7,M)
  p.box(start,y0-1.6,runbar,3.2,F)
  p.box(start,y0-1.6,runbar*inc/union,3.2,T)
  p.end(w-3,y0,val+'%',8.75,T,True)
 if wide:
  p.mid(w/2,y+15.1,'Across four comparisons and five baseline indicators, the largest absolute standardized difference was '+fmt(gap,4)+'.',7.65,M)
 else:
  p.tx(3,y+14.4,'Largest absolute standardized difference across',7.55,M)
  p.tx(3,y+19.1,'five baseline indicators and four comparisons: '+fmt(gap,4)+'.',7.55,M)
 return p

def f3(w):
 wide=w==170;p=Page(w,159 if wide else 214)
 p.panel(3,5,'A','Tube status before a value >200 mL')
 p.mid(w/2,12,'Charted and saved in prior 12 h, excluding final hour.',7.5,M)
 p.mid(w/2,17,num(240)+' simultaneous first highs set aside.',7.7,M)
 assert n(230)+n(235)+n(240)==n(119)
 for j,(i,c,lab)in enumerate([(230,R,'Residual first'),(235,O,'Output first')]):
  y=25+j*(16 if wide else 22)
  a=[n(i+2),n(i+1)-n(i+2),n(i)-n(i+1)]
  assert min(a)>=11
  if wide:
   p.tx(3,y,lab,8.4,c,True);p.tx(3,y+5,'n = '+num(i),8,M)
   x=31;hh=y-2
   spots=[31,78,130]
  else:
   p.tx(3,y,lab,8.4,c,True);p.end(w-3,y,'n = '+num(i),8,M)
   x=3;hh=y+3
   spots=[3,31,58]
  length=w-x-3
  for k,v in enumerate(a):
   bg=[T,M,G][k];ww=v/n(i)*length
   p.box(x,hh,ww,4.3,bg);x+=ww
   p.box(spots[k],hh+7,2.3,2.3,bg)
   p.tx(spots[k]+3.3,hh+8.1,['Drainage ','Other ','Unknown '][k]+fmt(v),8 if wide else 7.5,T if not k else I,True)
 y=55 if wide else 66
 p.line(3,y,w-3,y);y+=7
 p.panel(3,y,'B','In-hospital death after 72 h')
 p.mid(w/2,y+7,'High (>200 mL) versus measured reference (≤200 mL)',7.8,M)
 if wide:
  p.tx(3,y+14,'Standardized to '+num(154)+' adults',8.05,T,True)
  p.end(w-3,y+14,'Risk difference in percentage points (95% CI)',8,M)
 else:
  p.mid(w/2,y+13,'Standardized to '+num(154)+' adults at the 72 h landmark',7.75,T,True)
  p.mid(w/2,y+19,'Risk difference in percentage points (95% CI)',7.75,M)
 y+=19 if wide else 24
 x=lambda a:(40 if wide else 6)+(float(a)+8)*(3.26 if wide else 3.01)
 assert abs(value(-17)-value(-52)-value(-71))<D('1e-10')
 assert den(-71)==n(154)
 for j,(v,lab,c,m) in enumerate([(17,'Feeding residual',R,'o'),(52,'Gastric output',O,'s'),(71,'Paired difference',T,'D')]):
  dy=y+(6+12*j if wide else 9+17*j)
  if j==2:
   p.box(x(-2),dy-3.4,x(2)-x(-2),6.8,L)
   for t in [-2,2]:p.line(x(t),dy-3.4,x(t),dy+3.4,T,.7,'--')
  for t in [-8,0,8,16]:p.line(x(t),dy-3.4,x(t),dy+3.4,M if t==0 else G,.7 if t==0 else .5)
  a,l,h,txt=ci(v)
  assert -8<=l<a<h<=16
  p.line(x(l),dy,x(h),dy,c,1.35)
  for q in [l,h]:p.line(x(q),dy-1.2,x(q),dy+1.2,c,.95)
  p.dot(x(a),dy,c,m,6.6)
  p.tx(3,dy if wide else dy-6.4,lab,8.2,c,True);p.end(w-3,dy if wide else dy-6.4,txt,8.2,c,True)
 for t in [-8,-2,0,2,8,16]:
  p.mid(x(t),dy+6.6,fmt(t),7.5,T if abs(t)==2 else M,abs(t)==2)
 if wide:
  p.mid(w/2,dy+13,'Residual minus output. The interval extends beyond both edges of the prespecified ±2-point band.',8,T,True)
  y=dy+18
 else:
  p.mid(w/2,dy+13,'Residual minus output. The interval crosses',7.7,T,True)
  p.mid(w/2,dy+18,'both edges of the prespecified ±2-point band.',7.7,T,True)
  y=dy+23
 p.line(3,y,w-3,y);p.panel(3,y+6,'C','Two checks on timing')
 if wide:p.end(w-3,y+6,'Percentage points (95% CI)',7.9,M)
 for j,(title,desc,k,v)in enumerate([('24 h landmark','Residual minus output',160,206),('72 h landmark','72 h minus 24 h in the same people',173,103)]):
  yy=y+13+j*(10 if wide else 16)
  assert den(-v)==n(k)
  p.tx(3,yy,(title+'   •   n = ' if wide else title[:4]+'  •  n = ')+num(k),7.95,I,True)
  if wide:
   p.tx(53,yy,desc,7.75,M);p.end(w-3,yy,ci(v)[3],8,I,True)
  else:
   p.tx(3,yy+5.1,desc,7.65,M);p.end(w-3,yy,ci(v)[3],7.95,I,True)
 if not wide:p.tx(3,y+42,'Percentage points (95% CI) at each landmark.',7.5,M)
 return p

def f4(w):
 wide=w==170;p=Page(w,144 if wide else 234)
 ref=inp('switch')[0]; worlds=sorted(inp('worlds'),key=lambda r:r['world'])
 trials=inp('trials'); paired=inp('paircheck')
 assert Q(ref['JH'])==1 and ref['RHobs']==ref['DHobs']
 assert len(worlds)==2 and worlds[0]['rho']==worlds[1]['rho']
 assert all(worlds[0][v+'_RD']==worlds[1][v+'_RD'] for v in 'RD')
 for i,r in enumerate(worlds):assert (Q(r['R_recorded'])>Q(r['D_recorded']))==(i==0)
 rho=sorted(set(r['rho']for r in trials),key=Q)
 assert len(rho)==2
 curves=[]; pairs=[]
 for s in rho:
  curves.append(sorted([r for r in trials if r['rho']==s and r['n']=='10762'],key=lambda r:Q(r['beta'])))
  a,b=[next(r for r in trials if r['rho']==s and r['rule']==rule and r['n']=='250000')for rule in ['target','proxy']]
  c=next(r for r in paired if r['rho']==s)
  assert a['beta']==b['beta']==c['beta'] and a['mask']==b['mask']==c['mask']=='selective'
  assert int(a['both_and_inside_n'])-int(b['both_and_inside_n'])==int(c['target_only'])-int(c['other_only'])
  assert Q(c['delta'])==Q(int(c['target_only'])-int(c['other_only']),int(a['valid']))
  pairs.append((a,b))
 for row in trials:
  assert row['mask']=='selective' and int(row['empty'])==0 and row['valid']==a['valid']
  for k in ['both','both_and_inside']:assert Q(row[k])==Q(int(row[k+'_n']),int(row['valid']))
 assert len(curves[0])==7 and [u['beta']for u in curves[0]]==[u['beta']for u in curves[1]]
 def panel(i,t,sub):
  x,y=([(3,0),(88,0),(3,52),(88,52)]if wide else [(3,0),(3,48.5),(3,97),(3,151)])[i]
  p.panel(x,y+5,'ABCD'[i],t)
  p.tx(x,y+11,sub,7.55,M)
  return x,y
 if wide:
  p.line(3,52,w-3,52);p.line(85,2,85,142)
 else:
  for yy in [48.5,97,151]:p.line(3,yy,w-3,yy)
 X,Y=panel(0,'Same high group, new reference','Only the recording of non-high values changes.')
 x=lambda a:X+15+(a-8)*3.4
 for t in [10,15,20,25]:
  p.line(x(t),Y+15.5,x(t),Y+38,G,.45);p.mid(x(t),Y+41,t,7.5,M)
 for i,r in enumerate('RD'):
  y=Y+21+12*i
  l,h=[pct(ref[r+z+'obs']) for z in 'LH']
  assert abs(h-l-pct(ref[r]))<1e-9
  p.tx(X,y,'Rule '+str(i+1),7.8,I,True)
  p.line(x(l),y,x(h),y,G,2.1)
  p.dot(x(l),y,T,'s');p.dot(x(h),y,I)
  p.mid(x(l),y+3.6,fmt(l,2),7.8,T,True,True)
  p.mid(x(h),y+3.6,fmt(h,2),7.8,I,True,True)
  p.mid((x(l)+x(h))/2,y-3.6,fmt(pct(ref[r]),2)+' pp',8,I,True,True)
  if i==0:
   p.mid(x(l)-.8,y-3.6,'Reference',7.5,T,True,True)
   p.mid(x(h),y-3.6,'High',7.5,I,True,True)
 p.mid(X+39.5,Y+46,'Event risk (%)    •    pp = percentage points',7.6,I)
 vals=[fmt(pct(worlds[0][k+'_RD']),2)for k in 'RD']
 X,Y=panel(1,'Same records, reversed rankings',f'Risk differences in both worlds   {vals[0]} vs {vals[1]} pp')
 x=lambda a:X+17+(a-46)*1.06
 for t in [50,60,70,80,90,100]:
  p.line(x(t),Y+15.5,x(t),Y+38,G,.45);p.mid(x(t),Y+41,t,7.5,M)
 for i,row in enumerate(worlds):
  y=Y+22.5+12*i
  pts=[pct(row[r+'_recorded'])for r in 'RD']
  p.tx(X,y,'World '+str(i+1),7.8,I,True)
  p.line(x(pts[0]),y,x(pts[1]),y,G,2.1)
  for v,c,m,label in zip(pts,[R,O],['o','s'],['1','2']):
   p.dot(x(v),y,c,m)
   p.mid(x(v),y-3.5,'Rule '+label+'   '+fmt(v,1),7.75,c,True,True)
 p.mid(X+39.5,Y+46,'Balanced accuracy among those measured (%)',7.65,I)
 height=72 if wide else 53
 X,Y=panel(2,'Positive associations with a proxy',f'Runs with both 95% CIs >0   •   n = {int(curves[0][0]["n"]):,}')
 x=lambda a:X+12+(a+4)*2.7
 y=lambda a:Y+height-11-(height-28)*a/100
 for t in [0,25,50,75,100]:
  p.line(X+11,y(t),X+78,y(t),G,.5)
  p.end(X+9,y(t),str(t)+'%',7.5,M)
 for r in curves[0]:
  a=pct(r['beta'])
  p.mid(x(a),y(0)+3.6,fmt(a),7.5,M)
 for i,(line,c,mark,ls)in enumerate(zip(curves,[I,T],['o','s'],['-','--'])):
  xs=[x(pct(r['beta']))for r in line]
  ys=[y(pct(r['both']))for r in line]
  p.ax.plot(xs,ys,color=c,lw=1.15,ls=ls,zorder=3+i)
  for j,(xx,yy)in enumerate(zip(xs,ys)):p.dot(xx,yy,c,mark,5.8 if not i else 3.1,bool(i))
  ly=y(0)-10.3+i*5.6
  if i==0:p.box(X+35,ly-2.6,43,11.1,W,z=3)
  p.line(X+37,ly,X+45,ly,c,1.1,ls,z=4)
  p.dot(X+41,ly,c,mark,5.3 if not i else 3.7,bool(i))
  p.tx(X+47,ly,'Correlation ρ = '+line[0]['rho'],7.6,c,True)
 p.mid(X+40,y(0)+8.6,'Extra risk from the other condition (pp)',7.7,I)

 if wide:
  p.tx(X,Y+76,'C uses selective recording and unadjusted risks.',7.55,M)
  p.tx(X,Y+81.4,'Both fits in D use the same baseline distribution.',7.5,M)
  p.tx(X,Y+86.9,'Both baseline markers depend on both conditions.',7.5,M)
 mc=records('synthetic/results/mc.csv')
 def find(e,rho,s,q,model):
  row,=[r for r in mc if all(D(r[k])==D(str(v)) for k,v in zip(('target_pp','rho','selection','ratio'),(e,rho,s,q)))and r['model']==model]
  assert int(row['decision_disagreements'])==0
  return row
 def rate(row,rule,dp=2):
  freq=D(row[rule+'_strict_n'])/D(row['B'])*100
  assert fmt(freq,5)==fmt(row[rule+'_strict_pct'],5)
  return fmt(freq,dp)+'%'
 main,sat=[find(8,.4,1,2,j)for j in ('add','sat')]
 near=find(8,.4,1,1.5,'sat')
 weak=find(5,.2,.5,3,'sat')
 ba,=[s['BA_complete']for s in records('synthetic/results/coefficients.csv') if s['channel']=='adversarial' and D(s['rho'])==D(weak['rho']) and D(s['selection'])==D(weak['selection'])]
 b=fmt(D(ba)*100)
 assert main['n']==sat['n']==near['n']==weak['n']
 assert main['B']==sat['B']==near['B']==weak['B']
 phase,=[r for r in records('synthetic/results/phase.csv') if r['target_pp']=='10' and D(r['rho'])==D(main['rho'])and D(r['selection'])==0]
 r0,r1=phase['proxy_only'][1:-1].split(',')
 assert phase['proxy_only'].startswith('(')and phase['proxy_only'].endswith(']')
 X,Y=panel(3,'Agreement depends on adjustment',f"Paired CI also in ±2 pp. {fmt(main['B'])} runs of {fmt(main['n'])}.")
 p.tx(X,Y+16,'Strong selection, ρ = '+fmt(main['rho'],1)+', target +'+fmt(main['target_pp'])+' pp, q = '+fmt(main['ratio'],1)+'.',7.55,M)
 p.box(X,Y+20,79,6.5,I)
 for k,z in enumerate(['Fit on same data','Direct','Proxy']):
  if not k:p.tx(X+1.4,Y+23.25,z,7.9,W,True)
  else:p.mid(X+20+22.5*k,Y+23.25,z,7.95,W,True)
 for j,(r,desc)in enumerate([(main,'Main effects'),(sat,'All interactions')]):
  y=Y+31+9*j
  p.box(X,y-4.2,79,8.4,F);p.tx(X+1.4,y,desc,7.95,I,True)
  for k,z in enumerate(['direct','proxy']):
   x0=X+42.5+22.5*k
   active=int(r[z+'_strict_n'])>0
   if active:p.box(x0-10.8,y-4.2,21.6,8.4,L if not k else A)
   p.mid(x0,y,rate(r,z),9.6, (O if k else T)if active else M,True)
 def dnote(at,s,z=7.5,c=M,b=False):
  dy={48:46.6,53:50.65,57:54.7,60.5:59.6,66:63.55,71.2:67.7,76.3:71.7,81.8:76.25,86.9:80.25}
  p.tx(X,Y+(at if wide else dy[at]),s,z,c,b)
 dnote(48,'Main effects may misfit. Full logit is saturated.',7.5,M)
 dnote(53,'q = other / target risk increment (linear risk model).',7.5,M)
 if not wide:dnote(57,'Both baseline markers depend on both conditions.')
 p.line(X,Y+(56.5 if wide else 57),X+79,Y+(56.5 if wide else 57))
 dnote(60.5,'Full interactions in selected scenarios',7.85,I,True)
 dnote(66,f"q = {fmt(near['ratio'],1)}   proxy {rate(near,'proxy')}, proxy only {fmt(near['proxy_only_pct'],2)}%.",7.55,T,True)
 dnote(71.2,f"At +{fmt(phase['target_pp'])} pp, ρ = {fmt(phase['rho'],1)}, fixed recording, only the proxy",7.5,M)
 dnote(76.3,f"passes in the population for q in ({fmt(r0,3)}, {fmt(r1,3)}].",7.5,M)
 dnote(81.8,f"At +{fmt(weak['target_pp'])} pp, ρ = {fmt(weak['rho'],1)}, mid selection, q = {fmt(weak['ratio'])}, a rule with",7.5,M)
 dnote(86.9,f"{b}% balanced accuracy passes in {rate(weak,'adversarial')} of runs.",7.5,I,True)
 return p


plots={'1':f1,'2':f2,'3':f3,'4':f4}
def run(out):
 out.mkdir(parents=True,exist_ok=True)
 for label,fn in plots.items():
  begin(label)
  for width in [85,170]:
   p=fn(width);p.export(out);del p;gc.collect()
 for name,hd,arr in [('labels',['figure','width_mm','x_mm','y_mm','points','label'],labels),
                     ('geometry',['figure','width_mm','height_mm','minimum_pt','labels','collisions_or_clipping'],geometry),
                     ('figure_sources',['figure','source_keys','extension'],[[k,' '.join(sorted(v)), ' '.join(sorted(q for q in paths if (k=='2' and 'clinical/' in q) or (k=='4' and 'synthetic/' in q)))]for k,v in used.items()])]:
  with open(out.parent/(name+'.csv'),'w',encoding='utf8',newline='')as stream:
   w=csv.writer(stream);w.writerow(hd);w.writerows(arr)
