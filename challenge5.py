"""Post-review deterministic falsification. Prescribed (M,U)=(1,1),(2,1),(2,2),(3,2).
General compatibility uses M_initial=1 at zero U.
"""
import os
assert os.getenv('GITHUB_ACTIONS')=='true'
def trial(label,h):
    a,b,c,d=h
    p=b/a-1
    q=(d-c)/(2*a)
    e3=c-b-2*a
    e4=(d-c)-2*(b-a)
    print('CHECK',label,*[round(x,6) for x in [a,b,c,d,p,q,e3,e4]],'outside',not 0<=p<=1,'simple_3',abs(c-3*a)>1e-9,'diff_3',abs(e3)>1e-9,'hold_4',abs(e4)>1e-9)
    return e3,e4
for alpha in [0,.5,1]:
    assert trial('null'+str(alpha),[1,1+alpha,3+alpha,3+3*alpha])==(0,0)
assert trial('change',[1,1.5,3.5,4])==(0,-.5)
# Terminal drop observationally equivalent under changing geometry, instrument gain, or loss.
for name in ['loss','Kchange','gain','relaxation']:
    trial(name,[1,1.5,2.8,3.6])
trial('hold_relax_new_load_intact',[1,1.25,3.25,4.25])
trial('hold_weaken_all',[1,1.25,3.25,4.25][:2]+[1.25+2*.8,1.25+2*.8+.8])
trial('hold_weak_hidden',[1,1.25,3.25,3.75])
trial('constant_zero_bias',[1.01,1.51,3.51,4.51])
# Constant true modulus during two load phases. Mistakenly impute monotone growth.
trial('false_modulus',[1,1,2,2])
# Noiseless observations, pure incremental law and positive offset. Detect only at stage 3.
for u in [.001,.01,.1,1.]:
    m=2.
    y1=u+.001
    y2=u+.001
    y3=u+m*(1-u)+.001
    B=y2+y1*m*(1/u-1)
    Bguard=y2-.001+(y1-.001)*m*(1/u-1)
    assert Bguard<=y3+.001+1e-10
    print('BOUND',u,round(y1/u,6),round(B-y3,6),round(Bguard-y3-.001,6))
# Verification of simultaneous interval hold exclusion at 3% relative noise:
# assume independently known hold amplitudes; test h4 - h3 = 2*(h2 - h1).
import random
for case,H in [('stable',[1,1.5,3.5,4.5]),('shift',[1,1.5,3.5,4]),('relax',[1,1.25,3.25,4.25]),('hidden',[1,1.25,3.25,3.75])]:
    for eps in [.01,.03,.05]:
        rng=random.Random(504)
        count=0
        for _ in range(200):
            y=[v*(1+rng.uniform(-eps,eps)) for v in H]
            lo,hi=([t/(1+s*eps) for t in y] for s in [1,-1])
            count+=int(lo[3]-hi[2]-2*(hi[1]-lo[0])>1e-10 or hi[3]-lo[2]-2*(lo[1]-hi[0])< -1e-10)
        print('TEST',case,eps,count)
        if case in ('stable','hidden'):assert count==0
