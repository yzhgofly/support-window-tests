from audit9 import *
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

def mixed(seed,n):
    # sixth family: unequal increments and correlated errors shared by channels within each time
    g=np.random.default_rng(seed)
    du=g.uniform(.01,.16,(n,12));dm=g.uniform(0,.16,(n,12))
    du[:,1::2]*=.1;dm[:,::2]*=.2
    u=du.cumsum(1);m=.1+dm.cumsum(1)
    k=g.uniform(.2,4,(n,1))
    h=k*(du*(m-.5*dm)+(u-du)*dm*g.uniform(0,1,(n,12))).cumsum(1)
    b=g.uniform(0,.5,(n,1))*u[:,3:4]
    common=g.uniform(-.015,.015,(n,9))
    noisy=lambda x:x*(1+common+g.uniform(-.015,.015,x.shape))
    s=g.integers(5,13,(n,1))
    return noisy(h[:,3:]),noisy(m[:,3:]),noisy(u[:,3:]-b),k*g.uniform(.97,1.03,(n,1)),np.maximum(0,(np.arange(4,13)-s+1)/(13-s)),b
def pack(data,f):
    h,m,x,k,r,b=data;H=h*(1-.2*f)
    base,Z=features(H,m,x)
    score=clf.decision_function(Z)
    return np.column_stack([score,physical(H,m,x,k)[:,1],base[:,3]])
clf=model([block(91000+i,i) for i in range(4)])
# Fresh independent path draws, tied scores treated conservatively
for i in range(6):
    draw=lambda s,n: mixed(s,n) if i==5 else draw9(s,i,n)
    data=draw(110000+i,N)
    h,m,x,k,r,b=data
    Z=[pack(data,f) for f in [0,r]]
    # Fair comparisons at empirical 1% on independent test set. Rank normalized union by external calibration.
    C=pack(draw(111000+i,4000),0)
    def ranked(V):
        # use smooth standardized max using a scale set by training reference median and 99th percentile
        med=np.median(C[:,:2],axis=0)
        scale=np.sort(C[:,:2],axis=0)[-41]-med
        assert np.all(scale>0)
        return np.column_stack([V,((V[:,:2]-med)/scale).max(1)])
    n,z=map(ranked,Z)
    t=cut(n)
    a=n>t;c=z>t
    print('PAIR equal',i,a.sum(0).tolist(),c.sum(0).tolist())
    for nn in (199,999):
        rr=[]
        for rep in range(25):
            base=ranked(pack(draw(112000+100*i+rep,nn),0))
            t=np.sort(base,axis=0)[-((nn+1)//100)]
            rr.append([(n>t).mean(0),(z>t).mean(0)])
        res=np.array(rr)*100
        print('PAIR rank',i,nn,res.mean(0).round(3).tolist(),'fp4',res[:,0,3].min(),res[:,0,3].max())
    # Replace missed displacement bound using stricter or more conservative assumptions
    for factor in (.25,1.1,3.):
        def record(H):
            A=B=C=0;bad=np.zeros(N,bool)
            for j in range(9):
                A=np.maximum(A,x[:,j]/1.03+factor*x[:,0])
                C=np.maximum(np.maximum(C,H[:,j]/1.03),A*B)
                B=np.maximum(B,C/(x[:,j]/.97+factor*x[:,0]))
                bad|=C>H[:,j]/.97+1e-10
            return bad.sum()
        print('GRID',i,factor,record(h),record(h*(1-.2*r)))
