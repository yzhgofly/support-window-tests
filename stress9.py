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
for i in range(6):
    draw=lambda s,n: mixed(s,n) if i==5 else draw9(s,i,n)
    data=draw(99000+i,N)
    r=data[4]
    Z=[pack(data,f) for f in [0,.5*r,r,r>0]]
    def evals(X):
        def flags(x):
            a=x>np.sort(X,0)[-10]
            b=x[:,:2]>np.sort(X,0)[-5,:2]
            return np.column_stack([a,b.any(1)])
        return np.array([flags(z).mean(0) for z in Z])
    trials=np.stack([evals(pack(draw(100000+100*i+j,999),0)) for j in range(20)])
    print('COMBO',i,(trials.mean(0)*100).round(3).tolist(),'jointFP',(100*trials[:,0,3].min()).round(3),(100*trials[:,0,3].max()).round(3))
    h,m,x,k,r,b=data
    print('PAIR strict',i,*[strict(h*(1-.2*f),m,x,k).sum(0).tolist() for f in [0,.5*r,r,r>0]])
    # Same observed K, wider assumed uncertainty bounds 10%, 20%. Adjust observations so existing division by 1.03 implements the proper interval.
    for tol in [.10,.20]:
        kk=data[3]*1.03/(1+tol)
        print('BAND',i,tol,strict(h*(1-.2*r),m,x,kk)[:,-1].sum())
