"""Process variable definitions."""
from commons import *
RULES=[('R','r510'),('R','r511'),('r510','r511'),('D','dNoP'),('R','C'),('D','C'),('C','cNoE'),
       ('R','rGE200'),('R','r250'),('R','r500'),('D','d250'),('D','d500'),('R','r300'),('R','day200'),('R','day300'),
       ('R','ge300'),('r300','day300'),('day300','ge300'),('day300','raw300'),('R','first'),('day200','day300')]
COMPARISONS={'RD':('R','D'),'RC':('R','C'),'DC':('D','C'),'RD.both':('R','D')}
ALT={'only510':('r510','D'),'only511':('r511','D'),'withoutPACU':('R','dNoP'),'singleGE200':('rGE200','D'),'both250':('r250','d250'),
     'both500':('r500','d500'),'useDay200':('day200','D'),'useDay300':('day300','D'),
     'useGE300':('ge300','D'),'useSingle300':('r300','D'),'useRaw300':('raw300','D'),'useFirst':('first','D'),
     'noCross':('R','D'),'noPrior':('R','D'),'noDistal':('R','D')}
for h in (0,1,6,'Any'):ALT['near'+str(h)]=('nearR','nearD')
BASE_METRICS='F J S leftHigh rightHigh leftDoc rightDoc net coverageNet'.split()
ALL_METRICS=BASE_METRICS+' union both onlyL onlyR seenGap missingGap seenNet missingNet leftRepeat rightRepeat referenceJ'.split()+['n'+str(i)+str(j)for i in range(3)for j in range(3)]
OTHER='prob probMinusR firstMinusProb fakeDays fakePeople fakeAllDays fakeAllPeople fakeDayOuter fakePersonOuter fakeDayGain fakePersonGain fakeDayChange fakePersonChange'.split()
def map_outputs(g):
 defs=[]
 def one(family,tag,measure,keyA,keyB,unit='pp',sign='new minus reference'):
  defs.append((family,tag,measure,keyA,keyB,unit,sign))
 for item in ('R','D','C'):
  for method in ('median','total'):
   one('window_records',item,method,'72.'+item+'.'+method,'24.'+item+'.'+method,'readings')
 for pair in COMPARISONS:
  for t in ALL_METRICS:one('window',pair,t,'72.'+pair+'.'+t,'24.'+pair+'.'+t)
 if not g:
  for x,y in RULES:
   tag=x+'-'+y
   for m in ('F','J','S','leftHigh','rightHigh','net','coverageNet','onlyL','onlyR','both','union'):
    one('window_definition',tag,m,'72.'+tag+'.'+m,'24.'+tag+'.'+m)
  for tag in [*ALT]:
   for m in BASE_METRICS:
    one('window_variant',tag,m,'72.'+tag+'.'+m,'24.'+tag+'.'+m)
  for m in OTHER:
   one('window_aux','R',m,'72.'+m,'24.'+m)
  for h in (72,24):
   st=str(h)+'.'
   for pr in COMPARISONS:
    for t in ('net','coverageNet','seenNet','missingNet'):
     one('paired_rates',pr,t,st+pr+'.'+t,None)
   for a,b in RULES:
    tag=a+'-'+b
    for t in ('net','coverageNet','onlyL','onlyR','F','J','S','both','union'):
     one('definition',tag,t,st+tag+'.'+t,None,'pp'if 'net'in t.lower()else'%', 'second minus first' if 'net'in t.lower()else'level')
    for t in ('leftHigh','rightHigh'):
     one('definition',tag,t,st+tag+'.'+t,None,'%','level')
   for tag in ALT:
    base='RD.both'if tag.startswith('near')else'RD'
    for t in BASE_METRICS:one('effect_on_RD',tag,t,st+tag+'.'+t,st+base+'.'+t)
   for t in OTHER:
    isdelta=t in ('probMinusR','firstMinusProb','fakeDayGain','fakePersonGain','fakeDayChange','fakePersonChange')
    one('opportunity','R',t,st+t,None,'pp'if isdelta else'%','paired difference'if isdelta else'level')
   for t in ('probN','probDeltaN'):
    one('expected_yield','R',t,st+t,None,'persons','level'if t=='probN'else'paired difference')
   for i in ('near0','near1','near6','nearAny'):
    for t in ('N','F','J','S','leftHigh','rightHigh','onlyL','onlyR','both'):
     one('nearest',i,t,st+i+'.'+t,None,'persons'if t=='N'else'%','level')
 return defs
