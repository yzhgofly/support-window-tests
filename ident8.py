"""Fixed design. No site data. All rows for one trial share the same path and errors."""
import math,os,random,statistics
assert os.environ.get('GITHUB_ACTIONS')=='true'
from math import log,exp
# Each hold can harden old cohorts independently. Exact K=1.
for E1,E2,r in [(2,3.5,0),(3,3.875,.2)]:
    assert 1.5<=E1<=4 and 2<=E2<=4 and (1-r)*(E1+E2)==5.5
print("paired hold",3.5,5.5,8,1-5.5/8)
def paths(seed,n,kind):
    g=random.Random(seed)
    R=g.uniform
    for _ in range(n):
        p,q=R(.2,3),R(.2,3)
        gs=[R(0,3) for i in range(12)]
        k=R(.2,4)
        if kind=='slow': gs=[0.]*12
        if kind=='fast': gs=[10.]*12
        u=[(j/12)**p for j in range(13)]
        m=[.1+(j/12)**q for j in range(13)]
        rows=[]
        for i in (4,8,11,12):
            h=k*sum((u[j]-u[j-1])*(m[i]-(m[i]-m[j])*exp(-gs[j-1]*(i-j)/12)) for j in range(1,i+1))
            rows.append(tuple(v*(1+R(-.03,.03)) for v in (h,m[i],u[i])))
        yield rows
def scores(z):
    a,b,c=z[-3:]
    h,m,u=c
    P,M,U=b
    kn=B=C=0.
    for x,y,w in z[:-1]:
        kn=max(kn,x/1.03/(y/.97*w/.97))
        B=max(B,x/1.03+kn*y/1.03*max(0,u/1.03-w/.97))
        C=max(C,x/1.03*max(1,u/1.03/(w/.97)))
    # C is the independent strain-only certificate. Combine with the old one.
    ratio=P/h
    L=ratio*u/U
    den=1. if not a[2]<U<u else (U-a[2])
    # signed cross-product normalized by terminal h/M; reversed strains abstain
    curve=((P/M+(P/M-a[0]/a[1])*(u-U)/den)*m/h-1) if a[2]<U<u else -1.e6
    return [B*.97/h,max(B,C)*.97/h,ratio,ratio*m/M,curve,L,L*math.sqrt(m/M),L*m/M]
names=['old','union','pressure','hM','slope','hU','half','full']
def point(rows,step,loss):
    z=rows if step==4 else [rows[0],rows[1],rows[3]]
    return scores(z[:-1]+[(z[-1][0]*(1-loss),*z[-1][1:])])
def cols(data,step,loss):
    return list(zip(*(point(x,step,loss) for x in data)))
def cut(c,f):
    return sorted(c,reverse=True)[int(len(c)*f)]
def hits(c,t):return sum(x>t for x in c)
N=10000
cal=list(paths(81001,N,'base'))
print('order',names)
for s in (3,4):
    cal0=cols(cal,s,0)
    for kind,seed in [('base',81002),('slow',81003),('fast',81004)]:
        data=list(paths(seed,N,kind))
        a=cols(data,s,0)
        b=cols(data,s,.2)
        assert max(a[1])<=1+1e-12
        print('strict',s,kind,[hits(t,1) for t in b[:2]])
        for f in ([.01,.05] if kind=='base' else [.01]):
            ts=[cut(t,f) for t in a]
            assert all(hits(x,t)==int(N*f) for x,t in zip(a,ts))
            print('equal',s,kind,f,[hits(x,t) for x,t in zip(b,ts)])
            tc=[cut(t,f) for t in cal0]
            print('frozen',s,kind,f,[hits(x,t) for x,t in zip(a,tc)],[hits(x,t) for x,t in zip(b,tc)])
            if kind=='base' and f==.01:
                for r in (.1,.4):
                    print('equal',s,kind,f,r,[hits(x,t) for x,t in zip(cols(data,s,r),ts)])
                for j in (2,3,5,7):
                    dif=[int(x>tc[6])-int(y>tc[j]) for x,y in zip(b[6],b[j])]
                    print('paired-frozen',s,j,sum(dif),round(1.96*statistics.stdev(dif)*math.sqrt(N),2))
                print('thresholds',s,[round(x,6) for x in tc])
