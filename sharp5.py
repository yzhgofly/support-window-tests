"""Discrete feasibility: independent check by recursively enumerating allowed stored loads.
Dimensionless small integer grid, fixed K=1. Full enumeration, zero start.
"""
import itertools,os,math
assert os.environ.get('GITHUB_ACTIONS')=='true'
n=good=0
for U in itertools.combinations_with_replacement((1,2,3),3):
    for M in itertools.combinations_with_replacement((1,2,3),3):
        # Each unit may retain its previous stiffness or increase to the current value.
        # New units start between the preceding and current material moduli.
        states={((),())}
        for i,(u,m) in enumerate(zip(U,M)):
            nxt=set()
            for old,H in states:
                low=old+((M[i-1] if i else 0),)*(u-len(old))
                for vals in itertools.product(*(range(s,m+1) for s in low)):
                    nxt.add((tuple(sorted(vals)),H+(sum(vals),)))
            states=nxt
        observed={x for _,x in states}
        for h in itertools.product(*(range(m*u+2) for u,m in zip(U,M))):
            feas=all(y<=m*u for y,m,u in zip(h,M,U)) and all(h[i+1]-h[i]>=M[i]*(U[i+1]-U[i]) for i in [0,1])
            assert (h in observed)==feas
            good+=feas
            n+=1
print('CHECK exact',n,good,n-good)
# Non-identifiability and slack: h_j can be reproduced by slip or sensor scale.
# Stress-test three point data with a shared, not interval-wise, K.
for h in [(1,3,3.5),(1,2,3),(1,2,4)]:
    m=(1,2,2)
    u=(1,1,2)
    low=max(y/(x*z) for x,y,z in zip(m,h,u))
    high=(h[2]-h[1])/2
    print('BOUND',h,low,high,low<=high)
