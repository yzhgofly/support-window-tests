"""Read-off approximations (not instrument tables). Rashed et al. CDC 215377 figures 12/13/14.
LC change in kN and MPBX horizontal displacement mm. Only a lateral support proxy.
Site 1: 14 16 18 20 22; Site 2: 131 133 135 137 139 140 141. No sensor colocation assumed."""
from audit9 import *
from itertools import product
from fractions import Fraction as F
def fail(box,a,b):
    A=B=C=0
    for l,r,s,t in box:
        A=max(A,l+b)
        C=max(C,s+a,A*B)
        B=max(B,C/(r+b))
        if A>r+b+1e-10 or C>t+a+1e-10:return True
    return False
def gap(box,a):
    if not fail(box,a,0):return 0
    l=0;r=10000
    if fail(box,a,r):return 'gt10000'
    for _ in range(50):
        m=(l+r)/2
        if fail(box,a,m):l=m
        else:r=m
    return round(r,4)
def box(h,u,d,e,z=.03):
    return [((x-e)/(1+z),(x+e)/(1-z),(y-d)/(1+z),(y+d)/(1-z)) for x,y in zip(u,h)]
one={'in':([1.8,2.1,2.4,2.5,3.2],[.96,1.28,2.68,3.08,3.44]),
     'out':([1.4,1.9,3.1,4,7.2],[.85,1.06,1.55,2.19,2.46])}
forces=[[10,14,20.6,22.5,25.2,26,39],[9.5,14,23,26,29.5,31,47.6],[2.8,4,4.3,5.4,6.7,7,10.8],[2.8,3.9,5.9,6.7,7.7,8.3,15.6]]
moves=[[4.1,10.0,17.8,20.5,23.2,25.2,49],[1.9,2.6,3.5,8.4,10.2,11.6,38.2],[2,2.7,7,9.2,10.4,11.7,34],[.15,.55,1.9,2.8,3.2,3.3,5.7]]
for name,(h,u) in one.items():
    for w in [1,2]:
        z=box(h,u,.2*w,.06*w)
        print('FIELD S1',name,w,[gap(z,a) for a in [0,2,5]])
for w in [1,2]:
    summary=[]
    for i,j in product(range(4),repeat=2):
        # Drop ID 131 and 133 for ALL channels to maintain positive lower bounds.
        z=box(forces[i][2:],moves[j][2:],.4*w,.5*w)
        summary.append([gap(z,a) for a in [0,2,5]])
        if w==1:print('FIELD S2',5+i,1+j,summary[-1])
    for k in range(3):
        print('RANGE S2',w,k,[sum(isinstance(a[k],(int,float)) and a[k]<=b for a in summary) for b in [0,5,20,50]])
# Independent check of the favorable corner and exact recurrence on a finite positive integer grid
import random
g=random.Random(95101)
def feasible(z,a,b):
    frontier={(F(0),F(0))}
    # enumerate finite grid in log base 2 for powers of two, where all graph weights are integers
    for l,r,s,t in z:
        frontier={(F(u),F(h,u)) for u in [1,2,4,8] if l<=u<=r for h in [1,2,4,8] if s<=h<=t
                  if any(p<=u and q<=F(h,u) for p,q in frontier)}
    return bool(frontier)
total=0
for rep in range(6000):
    z=[tuple(sorted(g.choices([1,2,4,8],k=2))+sorted(g.choices([1,2,4,8],k=2))) for _ in range(g.randint(2,6))]
    assert fail(z,0,0)!=feasible(z,0,0)
    good=any(not fail(z,a,b) for a,b in product(range(4),range(5)))
    assert good!=fail(z,0,4)
    total+=good
print('VERIFY corner and exact grid',total,6000)
# Independent synthetic test, including fifth loading mechanism unseen by training
def fifth(seed,n=N):
    g=np.random.default_rng(seed)
    k=g.uniform(.2,4,(n,1))
    du=g.lognormal(-3,.8,(n,12));dm=g.lognormal(-3,.8,(n,12))
    u=du.cumsum(1);m=.1+dm.cumsum(1)
    f=g.uniform(0,1,(n,1))
    h=k*(du*(m-.5*dm)+(u-du)*dm*f).cumsum(1)
    b=g.uniform(0,.5,(n,1))*u[:,3:4]
    noisy=lambda x:x*g.uniform(.97,1.03,x.shape)
    s=g.integers(5,13,(n,1))
    return noisy(h[:,3:]),noisy(m[:,3:]),noisy(u[:,3:]-b),noisy(k),np.maximum(0,(np.arange(4,13)-s+1)/(13-s)),b
def physical(H,M,X,K):
    # Statistic only: max predicted/observed end load over windows
    # Compare pressure, h/U, pre-calibrated K times lower rectangular sum vs trapezoid.
    dx=np.diff(X)
    left=(M[:,:-1]*dx).cumsum(1)
    mid=((M[:,:-1]+M[:,1:])*.5*dx).cumsum(1)
    def stat(S):
        Z=np.column_stack([np.zeros(len(H)),S])*K
        return np.max((np.maximum.accumulate(H-Z,1)[:,:-1]+Z[:,1:])/H[:,1:],1)
    return np.column_stack([stat(left),stat(mid)])
def draw9(seed,i,n):
    return fifth(seed,n) if i==4 else make(seed,i,n)
def rank9(data,clf,f):
    h,m,x,k,r,b=data
    H=h*(1-.2*f)
    a,Z=features(H,m,x)
    return np.column_stack([a,clf.decision_function(Z),physical(H,m,x,k)])
# Split conformal, 999 new healthy paths, 10th upper order statistic. Twenty independent calibrations.
clf=model([block(91000+i,i) for i in range(4)])
threshold=np.max([cut(rank9(draw9(92000+i,i,N),clf,0)) for i in range(4)],0)
for j in range(5):
    data=draw9(96000+j,j,N)
    r=data[4]
    cs=[rank9(data,clf,f) for f in [0,r,r>0]]
    print('NEW fixed',j,*[counts(x,threshold) for x in cs])
    print('NEW equal',j,*[counts(x,cut(cs[0])) for x in cs])
    trials=[]
    for rep in range(20):
        t=np.sort(rank9(draw9(97000+100*j+rep,j,999),clf,0),axis=0)[-10]
        trials.append([counts(x,t) for x in cs])
    trials=np.array(trials)
    print('ADAPT mean %',j,(trials.mean(0)/40).round(3).tolist())
    print('ADAPT range FP %',j,(trials[:,0].min(0)/40).tolist(),(trials[:,0].max(0)/40).tolist())
    if j==4:
        for f in [0,r,r>0]:print('STRESS fifth',strict(data[0]*(1-.2*f),*data[1:4]).sum(0).tolist())
