"""Subgroup diagnostics. Each subgroup is analyzed separately; no simultaneous across-group claim."""
from summarize import *
def main():
    setup()
    import scipy.special as sp
    q=connect().execute
    def upper_inc(k,n):
        if not k:return 0.0
        q(f"create or replace temp table vals as select i, lgamma({n}+1.)-lgamma(i+1.)-lgamma({n}-i+1.) as lp from range({k}) t(i)")
        lo,hi=0.,1.
        for i in range(44):
            a=(lo+hi)/2
            p=q(f"select sum(exp(lp+i*ln({a:.17e})+({n}-i)*ln(1.-{a:.17e}))) from vals").fetchone()[0]
            if p>.975:lo=a
            else:hi=a
        b=sp.betaincinv(k,n-k+1,0.025)
        comp(lo,b)
        return float(b)
    rs=[]
    for x in rows(C/'process.csv'):
        if x['group'] not in ['All','NonSurg','CoreNoPost'] and not x['group'].startswith(('U','NotU')):continue
        m,j,n,l,rd=map(lambda k:int(x[k]),['Dfirst','Ddrain','Rfirst','Robs','Rdrain'])
        lo=100*(upper_inc(j,m)+upper_inc(l-rd,n)-1)
        rs.append(dict(group=x['group'],worst=float(x['bound']),lower=lo))
    dump('bounds',rs);print([(x['group'],round(x['lower'],3)) for x in rs])
if __name__=='__main__':check();main()
