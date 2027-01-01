"""Ordering of first threshold crossings, linked on the same deduplicated readings."""
from phen import *
from summarize import dump
def run():
    q=connect().execute
    q(f"create table g as select *,case when peak>300 then 1 when peak>200 then 2 else 3 end a from read_csv_auto('{(P/'phen_sql.csv').as_posix()}',sample_size=-1) where daily>300")
    cond=['true','trg=peak_t','trg<peak_t','dmax>300','ptr<=200','ntr>=4','nd>=4','dmed between 60 and 150','nd>=4 and dmed between 60 and 150','nd=sm','peakrol>500','tf=1','td=1','tx is not null','greatest(em,app)=1','trg<86400','peak_t//86400>trg//86400','tu=1','trg=rf','peak_t is null or peak_t>trg','sm>=nd/2','td=1 and tf=1','trg<rf','trg>rf','pos>=4']
    expr=['nd','dmax','dmed','ntr','atr','spansec/3600','feedsec/3600','peak','atx','pos']
    labels='n same300 later300 firstday300 immediateLow n4up n4 median60 both60 all60 roll feed drain observed vomit day0 futureday feedonly first200 sumonly half bothfd before200 after200 pos4'.split()
    assert len(cond)==len(labels)
    q('create temp table ids as select pid from g')
    py=[]
    for row in csvrows('phen_py'):
        if not row['daily'] or Dec(row['daily'])<=300:continue
        x={k:float(v) if v else None for k,v in row.items()}
        py.append(x)
    result=[]
    for k in range(4):
        t=[x for x in py if not k or k==(1 if x['peak']>300 else 2 if x['peak']>200 else 3)]
        out=[]
        for x in t:
            tr=x['trg'];peak=x['peak_t'];high=x['rf'];m=60<=x['dmed']<=150
            out.append([1,tr==peak,peak is not None and peak>tr,x['dmax']>300,x['ptr']<=200,x['ntr']>=4,x['nd']>=4,m,x['nd']>=4 and m,x['sm']==x['nd'],x['peakrol']>500,x['tf']==1,x['td']==1,x['tx']!=None,bool(x['em'] or x['app']),tr<86400,peak!=None and peak//86400>tr//86400,x['tu']==1,tr==high,peak==None or peak>tr,2*x['sm']>=x['nd'],x['td']==x['tf']==1,high!=None and tr<high,high!=None and tr>high,x['pos']>=4])
        nums=list(map(sum,zip(*out)))
        qtr=[stat.median(x[f.split('/')[0]]/(3600 if '/' in f else 1) for x in t) for f in expr]
        sql=q('select '+','.join(['coalesce(countif('+v+'),0)' for v in cond]+['median(('+v+')::double)' for v in expr])+' from g'+(' where a='+str(k) if k else '')).fetchone()
        assert list(sql[:len(nums)])==nums,[(labels[i],x,nums[i]) for i,x in enumerate(sql[:len(nums)]) if x!=nums[i]]
        assert all(abs(x-y)<1e-8 for x,y in zip(sql[len(nums):],qtr))
        r=dict(group=k,**dict(zip(labels,nums)),**dict(zip([a.split('/')[0]+'_med' for a in expr],qtr)))
        print(r);result.append(r)
    dump('cross',result)
if __name__=='__main__':check();run()
