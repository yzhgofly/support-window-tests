"""Supplementary external transfer and model-diagnostic tests.
C: Kasap et al. doi 10.1155/2022/6993068 Fig 5d. Read from page raster at 1450 px height.
No original chart distributed. Deltas are bounded reading scenarios, not sampling noise.
"""
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    from age_v4 import A,B,B4,n,os,math,st,itertools
assert os.getenv('GITHUB_ACTIONS')=='true'
C=[tuple((660.5-u)*140/192.5 for u in row) for row in
   [(581,560,501),(640,637,626),(629,620,601),(598,586,564)]]
def g(x,t):
    return (-math.expm1(-x/t))**n
def model(a,b,c,r):
    if r<=1:return 1
    if r>=(b/a)**n:return (c/b)**n
    lo,hi=-20.,25.
    for _ in range(70):
        mid=(lo+hi)/2
        if g(b,math.exp(mid))/g(a,math.exp(mid))<r:lo=mid
        else:hi=mid
    t=math.exp(mid)
    return g(c,t)/g(b,t)
def row(t,y):
    a,b,c=t
    u,v,w=y
    r=v/u
    k=math.log(c/b)/math.log(b/a)
    q=[g(c,tau)/g(b,tau) for tau in [14,4.04]]+[1,r**k,model(a,b,c,r)]
    # Added exploratory comparisons. Signed increments retained, no post-hoc clipping.
    q+= [1+(1-1/r)*(c**p-b**p)/(b**p-a**p) for p in [.5,1]]
    q+= [1+(1-1/r)*k]
    return [x-w/v for x in q]
for name,obs,t,err in [('A',A,(7,14,28),(.05,2,2)),('B',B,(7,14,28),(8,8,5)),('C',C,(3,14,56),(1.5,1.5,1.5)),('B4',B4,(7,14,28),(8,8,8))]:
    corners=[]
    for i,z in enumerate(obs):
        a,b,c=t
        k=math.log(c/b)/math.log(b/a)
        versions=[tuple(x+s*d for x,s,d in zip(z,sign,err)) for sign in itertools.product((-1,1),repeat=3)]
        factor=lambda u,v,w: (w/v)/(v/u)**k
        gap=[factor(*e) for e in versions]
        corners.append([row(t,e) for e in versions])
        print('SERIES',name,i,*[round(x,4) for x in [*z,factor(*z),min(gap),max(gap),*[e*z[1]+z[2] for e in row(t,z)]]])
    for j in range(8):
        errors=[row(t,z)[j] for z in obs]
        diff=[[abs(e[j])-abs(e[0]) for e in group] for group in corners]
        stats=[st.mean(map(abs,errors)),st.mean(errors),st.mean(abs(e)*z[1]/z[2] for e,z in zip(errors,obs)),st.mean(map(min,diff)),st.mean(map(max,diff))]
        print('SCORE',name,j,*[round(x,6) for x in stats])
