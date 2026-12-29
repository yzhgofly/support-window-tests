"""Post hoc study-level stress test, not a fresh independent validation.
Minimax additive regret, equal loss units (error normalized by 2nd observation).
"""
import io,contextlib,itertools,os,statistics as st
assert os.getenv('GITHUB_ACTIONS')=='true'
with contextlib.redirect_stdout(io.StringIO()):
    from age5 import A,B,C,D,E,predict
    from age_extend import B4
for flag,Bused in [('main',B),('alt',B4)]:
    db={}
    for key,data,a,b,c in [('A',A,7,14,28),('B',Bused,7,14,28),('C',C,3,14,56),('D',D,3,7,28),('E',E,3,7,28)]:
        db[key]=[(predict(a,b,c,r[1]/r[0]),r[-1]/r[1]) for r in data]
    names=('ref','hyp','pow','inv','last')
    pairs=list(itertools.combinations(names,2))
    pred=[(i,j,k/10) for i,j in pairs for k in range(11)]
    def err(d,p):
        i,j,w=p
        return [(1-w)*v[i]+w*v[j]-z for v,z in db[d]]
    def loss(d,p):
        return st.mean(map(abs,err(d,p)))
    best={d:min(loss(d,(n,n,0)) for n in names) for d in db}
    for held in db:
        train=[d for d in db if d!=held]
        def obj(p):
            diff=[loss(d,p)-best[d] for d in train]
            return max(diff),st.mean(diff),p
        chosen=min(pred,key=obj)
        e=err(held,chosen)
        print('LOSS',flag,held,*chosen,*[round(y,6) for y in (st.mean(map(abs,e)),st.mean(e),loss(held,('ref','ref',0)),best[held])])
