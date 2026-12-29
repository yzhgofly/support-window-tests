"""Random monotone hardening, arbitrary cohort activation and three noisy checkpoints."""
import os,random,math
assert os.getenv("GITHUB_ACTIONS")=="true"
def score(tol,loss):
    rng=random.Random(513)
    counts=[0]*4
    for _ in range(2000):
        # Nonlinear, varying activation. Each increment retains stiffness between past and current.
        p=rng.uniform(.2,3)
        q=rng.uniform(.2,3)
        gamma=[rng.uniform(0,3) for i in range(12)]
        K=rng.uniform(.2,4)
        u=[(i/12)**p for i in range(13)]
        M=[.1+(i/12)**q for i in range(13)]
        rows=[]
        for i in [4,8,12]:
            H=K*sum((u[j]-u[j-1])*(M[j]+(1-math.exp(-gamma[j-1]*(i-j)/12))*(M[i]-M[j])) for j in range(1,i+1))
            if i==12:H*=1-loss
            rows.append([(x*(1+rng.uniform(-tol,tol))) for x in [H,M[i],u[i]]])
        l=[[x/(1+tol) for x in r] for r in rows]
        h=[[x/(1-tol) for x in r] for r in rows]
        def bound(y):
            k=0
            b=0
            for j in range(2):
                k=max(k,l[j][0]/(h[j][1]*h[j][2]))
                b=max(b,l[j][0]+k*l[j][1]*max(0,l[2][2]-h[j][2]))
            return b>y+1e-10
        # Conservative drop diagnostic; central normalized decline; concave normalized path.
        y=[x/m for x,m,v in rows]
        w=[v for x,m,v in rows]
        events=[bound(h[2][0]),l[1][0]>h[2][0],y[2]<y[1],None if not w[0]<w[1]<w[2] else (y[2]-y[1])/(w[2]-w[1])<(y[1]-y[0])/(w[1]-w[0])-1e-10]
        for a,val in enumerate(events):counts[a]+=int(bool(val))
    if loss==0:assert counts[0]==0
    print('TEST',tol,loss,*counts)
for t in (0,.01,.03,.05):
    for v in (0,.1,.2,.4):score(t,v)
# Counterexample z=1-exp(-t). Use actual pressure at each checkpoint.
Kmin=B=0.
for z in [.25,.5,.75,.9375,.99]:
    u=2*z-z*z
    H=z*z-2*z**3/3
    if Kmin:
        B=max(t[0]+t[1]*(u-t[2]) for t in prev)
        assert B<=H+1e-12
    else:prev=[]
    Kmin=max(Kmin,H/(u*z))
    prev.append((H,Kmin*z,u))
    print('TRACE',z,H/u,H/z,H,B,Kmin)
