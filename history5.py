"""Synthetic falsification checks, dimensionless. No mine input.
Direct shear parameters: Buildings 16 (2026), doi:10.3390/buildings16050913,
Tables 5,6. Four matched conditions with reported residual parameters.
CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ . Recomputed at 50 kPa.
"""
import os,math,random,itertools
assert os.getenv("GITHUB_ACTIONS")=="true"
# p,q are constant nonnegative load coefficients. Linear program in two variables.
# Enumerate vertices of outer feasible set with bounded positive feature errors.
def bounds(rows):
    constr=[(-1,0,0),(0,-1,0)]
    for il,iu,sl,su,hl,hu in rows[:-1]:
        constr.extend([(il,sl,hu),(-iu,-su,-hl)])
    v=[]
    for (a,b,c),(d,e,f) in itertools.combinations(constr,2):
        det=a*e-b*d
        if abs(det)<1e-14:continue
        p,q=(e*c-b*f)/det,(a*f-c*d)/det
        if all(x*p+y*q<=z+1e-11 for x,y,z in constr):v.append((p,q))
    if not v:return None
    l,h,x,y,lo,hi=rows[-1]
    return min(p*l+q*x for p,q in v),max(p*h+q*y for p,q in v),hi
def exact(z):
    u=2*z-z*z
    return z*z-2*z**3/3,z*u
def path(m,alpha,loss,tol,rng=None,drift=0):
    # Each block contains m subdivisions, continuous monotone M and u.
    zz=[0]+[(j+i/m)/4 for j in (0,1,2) for i in range(1,m+1)]
    def obs(x):return x*(1+(rng.uniform(-tol,tol) if rng else 0))
    def interval(x):return x/(1+tol),x/(1-tol)
    w=[interval(obs(z)) for z in zz]
    u=[interval(obs(2*z-z*z)) for z in zz]
    # Monotonicity tightens pointwise intervals.
    def tighten(v):
        return [(max(i[0] for i in v[:k+1]),min(i[1] for i in v[k:])) for k in range(len(v))]
    w,u=tighten(w),tighten(u)
    rows=[]
    for k in (m,2*m,3*m):
        # Minimize left sum: at min terminal displacement, maximize intermediates.
        ul=[min(t[1],u[k][0]) for t in u[:k+1]]
        uh=[t[0] for t in u[:k]]+[u[k][1]]
        il=sum(w[i-1][0]*(ul[i]-ul[i-1]) for i in range(1,k+1))
        iu=sum(w[i][1]*(uh[i]-uh[i-1]) for i in range(1,k+1))
        sl,su=w[k][0]*u[k][0],w[k][1]*u[k][1]
        I,S=exact(zz[k])
        assert il<=I+1e-12 and iu>=I-1e-12 and sl<=S+1e-12 and su>=S-1e-12
        h=((1-alpha)*I+alpha*S)*((1-loss)*(1-drift) if k==3*m else 1)
        rows.append((il,iu,sl,su,*interval(obs(h))))
    return bounds(rows)
for z in (.25,.5,.75,.9375):
    I,S=exact(z)
    print('COUNTER',z,S/z,I/z,I,S)
for m in [1,4,16,64]:
    for tol in [0,.01,.03,.05]:
        L=[]
        for alpha in [0,.5,1]:
            lo,hi,h=path(m,alpha,0,tol)
            assert lo<=h+1e-10
            L.append(round(1-lo/h,5))
        print('BOUND',m,tol,*L)
for tol in [0,.01,.03,.05]:
    for loss in [0,.1,.2,.4]:
        counts=[]
        for alpha in [0,.5,1]:
            rng=random.Random(502)
            n=0
            for i in range(200):
                lo,hi,h=path(16,alpha,loss,tol,rng)
                n+=int(lo>h+1e-10)
            counts.append(n)
        if loss==0: assert not any(counts)
        print('TEST',tol,loss,*counts)
assert path(16,.5,.2,.01)==path(16,.5,0,.01,drift=.2)
print('CHECK drift-equivalent')
# Rank failure: M=u gives I=S/2; adding a hold and doubling M changes rank.
for name,pts in [('ramp',[(.125,.25),(.5,1)]),('hold',[(.5,1),(.5,2)])]:
    print('CAL',name,pts[0][0]*pts[1][1]-pts[0][1]*pts[1][0])
for jrc,day,c,phi,cr,pr in [(0,1,10.30,27.92,.34,27.50),(0,7,41.37,42.55,13,35.13),(1.76,1,21.98,31.35,1.91,29.81),(1.76,7,53.69,45.51,23.75,36.07)]:
    P=c+50*math.tan(math.radians(phi))
    R=cr+50*math.tan(math.radians(pr))
    print('REAL',jrc,day,round(P,4),round(R,4),round(1-R/P,5))
