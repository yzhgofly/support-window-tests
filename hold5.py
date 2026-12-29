"""Controlled two rectangular increments; idealized check, not field data."""
import os,random,contextlib,io
assert os.getenv("GITHUB_ACTIONS")=="true"
with contextlib.redirect_stdout(io.StringIO()):
    from history5 import bounds
def trial(tol,alpha,loss,rng,drift=0.0):
    # Prescribed piecewise path. During hold u_x=1. No preload.
    m1,m2,u1,u3=1,2,1,2
    h1=1
    h2=1+alpha
    h3=(h2+2)*(1-loss)*(1-drift)
    def sensor(x):
        y=x*(1+rng.uniform(-tol,tol))
        return y/(1+tol),y/(1-tol)
    (a,b),(c,d),(e,f),(g,h),(j,k),(l,n),(x,y)=map(sensor,(m1,m2,u1,u3,h1,h2,h3))
    dl=max(g-f,0)
    lo=l+j*(c/b)*max(0,g/f-1)
    # Loose independent feature intervals using identical observations and known holds
    P=bounds([(a*e,b*f,a*e,b*f,j,k),(a*e,b*f,c*e,d*f,l,n),(a*e+c*dl,b*f+d*(h-e),c*g,d*h,x,y)])
    assert P is not None
    # Lower envelope given nonnegative slopes and exact hold. Only use it for joint null.
    return int(y<lo-1e-10),int(y<P[0]-1e-10),int(y<l-1e-10)
for tol in (0,.01,.03,.05):
    for loss in (0,.1,.2,.4):
        out=[]
        for alpha in (0,.5,1):
            rng=random.Random(502)
            counts=list(map(sum,zip(*(trial(tol,alpha,loss,rng) for _ in range(200)))))
            if loss==0: assert not any(counts)
            out.extend(counts)
        print('HOLD',tol,loss,*out)
assert trial(.03,.5,.2,random.Random(502))==trial(.03,.5,0,random.Random(502),.2)
# Observable pressure change over a hold identifies total fraction if hold conditions hold.
for a in (0,.5,1):
    h1,h2=1,1+a
    assert abs((h2/h1-1)/(2-1)-a)<1e-12
print('CHECK hold fraction and pressure drift')
