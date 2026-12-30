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
