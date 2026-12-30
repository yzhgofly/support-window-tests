"""Synthetic audit only. No site labels. Assumed common displacement offset BEFORE multiplicative noise on the recorded increment (X=U-b, Xobs=X*(1+noise))."""
import os
assert os.getenv('GITHUB_ACTIONS')=='true'
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier as Boost
N=4000
def make(seed,mode,n=N,err=.03):
    g=np.random.default_rng(seed)
    R=lambda lo,hi:g.uniform(lo,hi,(n,1))
    t=np.arange(1,13)/12
    u=t**R(.2,3);m=.1+t**R(.2,3);k=R(.2,4)
    du=np.diff(u,axis=1,prepend=0)
    gamma=g.uniform(0,3,(n,12))
    if mode==1:gamma[:]=0
    if mode==2:gamma[:]=10
    h=np.zeros_like(m)
    for j in range(12):
        h[:,j:]+=du[:,j:j+1]*(m[:,j:]-(m[:,j:]-m[:,j:j+1])*np.exp(-gamma[:,j:j+1]*(t[j:]-t[j])))
    if mode==3:
        du=g.uniform(.02,.15,(n,12));dm=g.uniform(0,.16,(n,12))
        u=np.cumsum(du,1);m=.1+np.cumsum(dm,1)
        h=np.cumsum(du*(m-.5*dm)+(u-du)*dm*g.random((n,12)),1)
    h*=k
    b=R(0,.5)*u[:,3:4]
    noise=lambda :g.uniform(1-err,1+err,(n,9))
    H=h[:,3:]*noise();M=m[:,3:]*noise();X=(u[:,3:]-b)*noise()
    K=k*R(.97,1.03)
    s=g.integers(5,13,(n,1))
    ramp=np.maximum(0,(np.arange(4,13)-s+1)/(13-s))
    return H,M,X,K,ramp,b
def strict(H,M,X,K):
    # Lower strain, upper strain, lower modulus; tighten by monotonicity
    L=np.maximum.accumulate(X/1.03,axis=1)
    R=np.minimum.accumulate((X/.97)[:,::-1],axis=1)[:,::-1]
    W=np.maximum.accumulate(M/1.03,axis=1)
    def exclude(c):
        B=C=0
        bad=np.zeros(len(H),bool)
        for i in range(9):
            C=np.maximum(np.maximum(C,H[:,i]/1.03),(L[:,i]+c)*B)
            B=np.maximum(B,C/(R[:,i]+c))
            bad|=(C>H[:,i]/.97+1e-10)
        return bad
    upper=1.1*X[:,0]
    naive=exclude(0)
    safe=exclude(upper)
    assert not (safe & ~naive).any()
    # Every candidate under the null obeys the following independent lower bounds on K.
    kp=np.max((H/1.03)/((M/.97)*(R+upper[:,None])),1)
    ka=np.maximum(kp,K[:,0]/1.03)
    old=safe.copy();free=safe.copy();anchor=safe.copy()
    for j in range(1,9):
        E=L[:,j]
        total=0
        for i in reversed(range(j)):
            total=total+W[:,i]*(np.minimum(E,R[:,i+1])-np.minimum(E,R[:,i]))
            gap=H[:,j]/.97-H[:,i]/1.03
            old|=gap+1e-10<kp*W[:,i]*np.maximum(0,E-R[:,i])
            free|=gap+1e-10<kp*total
            anchor|=gap+1e-10<ka*total
    assert not (old & ~free).any()
    return np.stack([naive,safe,old,free,anchor],1)
def features(H,M,X):
    # ratios and relative increments only; no time of onset, K, simulation labels or offset
    Y=np.log(H);Z=np.log(M);T=np.log(X)
    D=Y-Z-T
    t=np.log(np.arange(4,13))
    A=[]
    for k in range(2,9):
        for j in range(1,k):
            for i in range(j):
                a=(t[k]-t[j])/(t[j]-t[i])
                A.append(((1+a)*Y[:,j]-a*Y[:,i]-Y[:,k])/(2+2*a))
    Q=np.max(A,axis=0)
    base=np.stack([Q,-np.min(np.diff(D),1),-np.min(np.diff(Y-T),1),-np.min(np.diff(Y),1)],1)
    y=np.diff(Y);z=np.diff(Z);x=np.diff(T)
    return base,np.column_stack([base,y,z,x,y-z-x,y-x,Y[:,0]-Y[:,-1],Z[:,0]-Z[:,-1],T[:,0]-T[:,-1]])
def block(seed,m,err=.03):
    h,M,X,K,r,b=make(seed,m,err=err)
    assert np.all(b[:,0]<=1.1*X[:,0]+1e-10) or err>.03
    out=[]
    for idx,f in enumerate([0,r,r>0]):
        H=h*(1-.2*f)
        if seed>=93000:
            test=strict(H,M,X,K)
            if idx==0 and err<=.03:assert not test[:,1:].any()
            print("BOUND",seed,m,idx,test.sum(0).tolist())
        out.append(features(H,M,X))
    return out
def model(train):
    X=np.vstack([b[i][1] for b in train for i in range(3)])
    y=np.tile(np.repeat([0,1,1],N),len(train))
    return Boost(max_iter=90,max_leaf_nodes=15,learning_rate=.1,random_state=911,early_stopping=False).fit(X,y)
def scores(clf,b):
    return [np.column_stack([a,clf.decision_function(x)]) for a,x in b]
def cut(x):return np.sort(x,axis=0)[-41]
def counts(x,t):return (x>t).sum(0).tolist()
if __name__=='__main__':
    tr=[block(91000+i,i) for i in range(4)]
    ca=[block(92000+i,i) for i in range(4)]
    te=[block(93000+i,i) for i in range(4)]
    for hold in range(4):
        ids=[i for i in range(4) if i!=hold]
        clf=model([tr[i] for i in ids])
        t=np.max([cut(scores(clf,ca[i])[0]) for i in ids],0)
        z=scores(clf,te[hold])
        print('HELD',hold,'equal',*[counts(x,cut(z[0])) for x in z],'frozen',*[counts(x,t) for x in z])
    clf=model(tr)
    t=np.max([cut(scores(clf,b)[0]) for b in ca],0)
    for i,b in enumerate(te):
        z=scores(clf,b)
        print('POOL',i,*[counts(x,t) for x in z])
    for i in (0,3):block(94000+i,i,.06)
