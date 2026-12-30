"""External transfer audit. Manual approximations from published plots, not raw observations."""
import os,random,math
assert os.environ.get('GITHUB_ACTIONS')=='true'
from math import log,exp
# Zhang et al. doi:10.1155/2021/5946148 figs 16-17. 225:15:360 m.
# doi:10.3390/s17051044 figs 11,14, days 10,16,20,24,26,35,42,45,50,57.
panels=[
('J-M',[2,3.6,4.1,5.8,9.1,11.6,12.1,12,12.1,12.1],[21,44,65,81,92,100,103,104,106,107],.2,2),
('J-U',[1.8,3.3,3.8,5.2,8.3,9.6,10,10,10.1,10.1],[6,25,48,64,74,82,87,88,89,89],.2,2),
('J-L',[1.7,3.4,4,5.5,8.7,10,10,10.1,10.2,10],[14,33,51,67,77,85,90,91,91,91],.2,2),
('T',[.077,.194,.198,.181,.201,.248,.345,.378,.365,.382],[283,304,318,330,334,343,347,349,351,353],.005,6)]
# log U = x, log(U/h) = y. Negative cycle iff no positive solution.
def bad(H,U,d,e,t):
    edges=[]
    for i,(h,u) in enumerate(zip(H,U)):
        a=2*i+1;b=a+1
        assert h>d and u>e
        edges.extend([(0,a,log((u+e)/(1-t))),(a,0,-log((u-e)/(1+t))),
                     (b,a,log((h+d)/(1-t))),(a,b,-log((h-d)/(1+t)))])
        if i: edges.extend([(a,a-2,0),(b-2,b,0)])
    v=[0.]*(2*len(H)+1)
    for _ in v:
        changed=False
        for a,b,w in edges:
            if v[b]>v[a]+w+1e-11:
                v[b]=v[a]+w
                changed=True
        if not changed:return False
    return True
for name,H,U,d,e in panels:
    for t in [0,.03,.05]:
        print('FIELD',name,t,[bad(H[i:],U[i:],d,e,t) for i in [0,2,4]],
            'drop',any((h-d)/(1+t)>(k+d)/(1-t) for j,h in enumerate(H) for k in H[j+1:]),
            'earliest',next((i for i in range(2,11) if bad(H[:i],U[:i],d,e,t)),None))
    print('wide',name,bad(H,U,2*d,2*e,.03))
# Recognition across an unknown onset; all methods scan all earlier prefixes.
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
        for i in range(4,13):
            h=k*sum((u[j]-u[j-1])*(m[i]-(m[i]-m[j])*exp(-gs[j-1]*(i-j)/12)) for j in range(1,i+1))
            rows.append(tuple(v*(1+R(-.03,.03)) for v in (h,m[i],u[i])))
        yield rows

def scan(z):
    old=union=pr=full=0
    for j,(h,m,u) in enumerate(z):
        k=0
        for x,y,w in z[:j]:
            k=max(k,x/1.03/(y/.97*w/.97))
            old=max(old,(x/1.03+k*y/1.03*max(0,u/1.03-w/.97))*.97/h)
            union=max(union,old,x/1.03*max(1,u/1.03/(w/.97))*.97/h)
        if j:
            x,y,w=z[j-1]
            pr=max(pr,x/h)
            full=max(full,x*m*u/(h*y*w))
    fail=bad([x[0] for x in z],[x[2] for x in z],0,0,.03)
    return old,union,max(union,2*fail),pr,full
for kind,seed in [('base',82001),('slow',82002),('fast',82003)]:
    sample=list(paths(seed,5000,kind))
    g=random.Random(seed+100)
    starts=[g.randint(5,12) for x in sample]
    for steps in [(4,8,12),(4,8,11,12),(4,7,10,12),(4,6,8,10,12),tuple(range(4,13))]:
        for mode in ['null','jump','ramp']:
            def adjust(i,start,h,m,u):
                f=0 if mode=='null' or i<start else 1 if mode=='jump' else (i-start+1)/(13-start)
                return (h*(1-.2*f),m,u)
            C=list(zip(*(scan([adjust(i,start,*z[i-4]) for i in steps]) for start,z in zip(starts,sample))))
            if mode=='null':
                assert max(C[2])<=1+1e-10
                ts=[sorted(x,reverse=True)[50] for x in C]
                continue
            print('SCAN',kind,''.join(str(i) for i in steps),mode,[sum(y>1+1e-10 for y in x) for x in C[:3]],[sum(y>ts[j] for y in C[j]) for j in (0,1,3,4)])

# New seeds. Control alarm per path using the most adverse interval, not per window.
def multi(z):
    def item(i,j):
        h,m,u=z[i]; H,M,U=z[j]
        return log(h*M*U/(H*m*u))
    full=[item(j-1,j) for j in range(1,len(z))]
    vals=[item(i,j) for j in range(1,len(z)) for i in range(j)]
    slope=[]
    for (a,b,c),(h,m,u),(H,M,U) in zip(z,z[1:],z[2:]):
        if c<u<U:slope.append((h/m+(h/m-a/b)*(U-u)/(u-c))*M/H-1)
    return max(full),max(vals),max(slope,default=-1e6),max(log(x[0]/x[2])-log(y[0]/y[2]) for x,y in zip(z,z[1:])),max(full)+max(vals)
def calc(data,mode,steps):
    return list(zip(*(multi([(z[i-4][0]*(1-.2*(0 if i<s or mode==0 else 1 if mode==1 else (i-s+1)/(13-s))),*z[i-4][1:]) for i in steps]) for z,s in data)))
def draw(seed,kind):
    g=random.Random(seed+200)
    return [(x,g.randint(5,12)) for x in paths(seed,10000,kind)]
def qt(a):return [sorted(c,reverse=True)[100] for c in a]
def count(a,t):return [sum(x>y for x in c) for c,y in zip(a,t)]
for steps in [(4,8,11,12),tuple(range(4,13))]:
    tc=qt(calc(draw(83000,'base'),0,steps))
    for i,kind in enumerate(['base','slow','fast']):
        data=draw(83001+i,kind)
        a=calc(data,0,steps)
        ts=qt(a)
        assert count(a,ts)==[100]*5
        for mode in (1,2):
            c=calc(data,mode,steps)
            print('MULTI',len(steps),kind,mode,count(c,ts),count(a,tc),count(c,tc))
# Sensitivity to an unrecorded initial displacement.
for name,H,U,d,e in panels:
    print('GAP',name,[bad(H,[x-b for x in U],d,e,.03) for b in (0,-5,-20,-50)])

# Planned follow-up: use the first two points as a reference, not the loss time.
# Penalize extrapolation by the L1 norm of the forecast contrast.
def trend(z,steps):
    t=[log(i) for i in steps]
    Y=[log(h) for h,m,u in z]
    R=[log(h/(m*u)) for h,m,u in z]
    def score(V,s):
        return max(((V[j]-V[i])*(t[k]-t[j])/(t[j]-t[i])+V[j]-V[k])/(2+2*(t[k]-t[j])/(t[j]-t[i]))
                   for i,j,k in s)
    seq=[(i,j,k) for k in range(2,len(z)) for j in range(1,k) for i in range(j)]
    return [score(Y,seq),score(R,seq),max(R[j]-R[j+1] for j in range(len(z)-1)),
            max(Y[j]-Y[j+1] for j in range(len(z)-1))]
def test(draws,mode,steps):
    cs=[]
    for z,s in draws:
        y=[]
        for i in steps:
            h,m,u=z[i-4]
            f=0 if mode==0 or i<s else 1 if mode==1 else (i-s+1)/(13-s)
            y.append((h*(1-.2*f),m,u))
        cs.append(trend(y,steps))
    return list(zip(*cs))
def oth(seed):
    g=random.Random(seed)
    for i in range(10000):
        h=0;u=0;m=.1;z=[]
        k=g.uniform(.2,4)
        for j in range(1,13):
            v=g.uniform(.02,.15)
            dm=g.uniform(0,.16)
            h+=k*(m*v+dm*(.5*v+g.random()*u))
            m+=dm;u+=v
            if j>=4:z.append(tuple(x*g.uniform(.97,1.03) for x in (h,m,u)))
        yield z,g.randint(5,12)
for steps in [(4,8,11,12),tuple(range(4,13))]:
    tc=qt(test(draw(84000,'base'),0,steps))
    for i,kind in enumerate(['base','slow','fast','irregular']):
        data=draw(84001+i,kind) if i<3 else list(oth(84004))
        a=test(data,0,steps)
        ts=qt(a)
        assert count(a,ts)==[100]*4
        for mode in (1,2):
            c=test(data,mode,steps)
            print('TREND',len(steps),kind,mode,count(c,ts),count(a,tc),count(c,tc))

# Independent positive-product elimination in linear time (no logs / no graph).
def linear(boxes):
    A=B=C=0.
    for l,r,s,t in boxes:
        A=max(A,l)
        C=max(C,s,A*B)
        B=max(B,C/r)
        if A>r+1e-10 or C>t+1e-10:return True
    return False
def box(H,U,d,e,t):
    return [((u-e)/(1+t),(u+e)/(1-t),(h-d)/(1+t),(h+d)/(1-t)) for h,u in zip(H,U)]
def check(H,U,d,e,t):
    b=box(H,U,d,e,t)
    val=linear(b)
    assert val==bad(H,U,d,e,t)
    return val
g=random.Random(85001)
rejected=0
for rep in range(20000):
    n=g.randint(2,15)
    U=[i+1+g.uniform(-.45,.45) for i in range(n)]
    H=[u*g.uniform(.8,1.2) for u in U]
    rejected+=check(H,U,.1,.1,g.uniform(0,.2))
print('LINEAR',20000,rejected)
from fractions import Fraction as F
def exact(H,U,d,e,t):
    num=lambda y:F(str(y))
    A=B=C=F(0)
    for l,r,s,v in box(list(map(num,H)),list(map(num,U)),num(d),num(e),t):
        A=max(A,l)
        C=max(C,s,A*B)
        B=max(B,C/r)
        if A>r or C>v:return True
    return False
for name,H,U,d,e in panels:
    limits=[]
    for mtest in [lambda t:linear(box(H,U,d,e,float(t))),lambda t:bad(H,U,d,e,float(t)),lambda t:exact(H,U,d,e,t)]:
        lo=F(0);hi=F(95,100)
        for _ in range(42):
            mid=(lo+hi)/2
            if mtest(mid):lo=mid
            else:hi=mid
        limits.append(float(hi))
    print('LIMIT',name,limits)
    assert max(limits)-min(limits)<1e-8
# test a nontrivial four-point example in which every pair is compatible
import itertools
boxes=[(l,r,s,t) for l in range(1,5) for r in range(l,5) for s in range(1,6) for t in range(s,6)]
for rep in range(100000):
    z=g.choices(boxes,k=4)
    if linear(z) and all(not linear(pair) for pair in itertools.combinations(z,2)):
        print('WITNESS',z)
        break
