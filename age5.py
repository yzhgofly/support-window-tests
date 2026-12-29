"""Out-of-source transfer. Numerical observations (MPa), CC BY 4.0, transcribed from:
D Li et al. Materials 2025 Table 5 doi:10.3390/ma18174193 T1-T18
E Applied Sciences 2023 Table 2 doi:10.3390/app13095293
natural then sandblasted; 0,10,20,30 degrees each.
License: https://creativecommons.org/licenses/by/4.0/ . No article figures.
"""
import os, math, statistics as st, contextlib,io
assert os.getenv("GITHUB_ACTIONS")=="true"
with contextlib.redirect_stdout(io.StringIO()):
    from age_extend import A,B,C,model,g
D=[(691.53,414.36,375.33),(586.42,551.95,750.34),(576.45,696.75,644.52),(268.05,360.89,420.56),
(424.33,359.50,605.60),(618.58,560.53,1106.68),(355.55,410.07,531.19),(457.66,394.47,873.87),
(471.85,427.96,696.44),(358.50,422.61,509.92),(551.98,559.37,714.01),(754.05,638.45,762.39),
(421.39,494.40,522.44),(437.50,575.85,505.93),(462.97,707.93,674.23),(265.55,365.61,428.35),
(340.33,451.42,471.28),(438.96,477.89,430.58)]
E=[(100.86,172.75,219.48,223.74),(99.64,126.44,192.61,204.56),(85.15,92.33,116.97,124.74),
(97.69,107.66,171.49,190.31),(132.32,177.39,227,245.38),(129.57,174.92,219.29,235.67),
(93.17,125.42,156.22,174.36),(87.23,99.97,143.44,171.12)]
def predict(a,b,c,r):
    ref=g(c,14)/g(b,14)
    if r<=1:h=1
    elif r>=b/a:h=c/b
    else:
        T=a*b*(r-1)/(b-a*r)
        assert abs((b/a)*(a+T)/(b+T)-r)<1e-10
        h=(c/b)*(b+T)/(c+T)
    return dict(ref=ref,mix=math.sqrt(ref*h),hyp=h,pow=r**(math.log(c/b)/math.log(b/a)),inv=model(a,b,c,r),last=1)
for label,data,ages in [('D',D,[3,7,28]),('E',E,[3,7,14,28]),('A',A,[7,14,28]),('B',B,[7,14,28]),('C',C,[3,14,56])]:
    a,b=ages[:2]
    for j,c in enumerate(ages[2:],2):
        out=[predict(a,b,c,v/u) for u,v,*_ in data]
        print('SET',label,c,len(data),'decline',sum(t[1]<=t[0] for t in data),'lateDrop',sum(t[j]<t[1] for t in data))
        for i,(t,p) in enumerate(zip(data,out)):
            print('ROW',label,c,i+1,*[round(x,5) for x in [t[0],t[1],t[j],*[v*t[1] for v in p.values()]]])
        for key in out[0]:
            e=[p[key]-t[j]/t[1] for t,p in zip(data,out)]
            m=[st.mean(map(abs,e)),st.mean(e),st.mean(abs(x)*t[1]/t[j] for x,t in zip(e,data)),sum(abs(x)<abs(p['ref']-t[j]/t[1]) for x,p,t in zip(e,out,data))]
            print('ERR',label,c,key,*[round(x,6) for x in m])
