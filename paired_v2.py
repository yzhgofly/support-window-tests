"""Frozen paired diagnostics. No fitting. Run on GitHub-hosted Linux only."""
import os, csv, math, collections as co
assert os.getenv("GITHUB_ACTIONS")=="true"
d=co.defaultdict(dict)
for r in csv.DictReader(open("paired_grid.csv")):
    key=tuple(float(r[k]) for k in "E D H e w F dt".split())
    i=int(r["split"]),int(r["mask"])
    assert i not in d[key]
    d[key][i]=[float(r[k]) for k in ("t70","t80","t85")]
assert len(d)==4*(126+3)*2 and all(len(v)==4 for v in d.values())
def decision(v,j,W):
    def order(s):
        a,b=v[s,1][j],v[s,2][j]
        a=a if a<=W else math.inf
        b=b if b<=W else math.inf
        if a==b==math.inf:return "?"
        if abs(a-b)<=1e-6:return "="
        return "V" if a<b else "L"
    return order(0)+order(1)
for E in (200,400,800,1800):
    for j,W in [(0,1460),(1,1460),(2,365),(2,730),(2,1460)]:
        ct=co.Counter();diff=0
        for k,v in d.items():
            if k[0]!=E or k[1]!=.85 or k[-1]!=.05:continue
            a=decision(v,j,W)
            ct[a]+=1
            diff+=a!=decision(d[k[:-1]+(.025,)],j,W)
        assert sum(ct.values())==126
        print("PAIR",E,j,W,dict(ct),"changed",diff)
    for D in (0,.425,.85,1.7):
        v=d[E,D,1500,.68,.55,3,.025]
        print("BASE",E,D,decision(v,2,1460),[round(v[i][2],3) for i in sorted(v)])
# Published target ratios computed from the reported table means, no fit.
# Tanjung, Ahmed & Ahmed (2025), https://doi.org/10.3390/app152413205
# Tables 3-6, CC BY 4.0, transposed means only. CTRL retained once.
y=[[389,371,359],[321,403,398],[347,442,378],[316,309,438],[353,410,332],
   [353,442,442],[241,367,367],[222,400,381],[230,374,368],
   [339,442,511],[243,367,440],[302,381,412],[272,368,391]]
f=lambda age:(-math.expm1(-age/14))**1.35
errors=[]
for t,j in [(7,0),(14,1)]:
    pred=f(t)/f(28)
    observed=[v[j]/v[2] for v in y]
    err=[pred-v for v in observed]
    errors+=err
    print("AGE",t,pred,min(observed),max(observed),sum(z<0 for z in err),sum(err)/13)
print("SHAPE MAE RMSE",sum(map(abs,errors))/26,math.sqrt(sum(z*z for z in errors)/26))
