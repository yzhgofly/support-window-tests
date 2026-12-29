"""All empirical inputs are approximate chart readings except explicit text values.
A: Zhao et al. Minerals 2021 doi:10.3390/min11101107 Fig 5b; 7d from text.
B: Zhao et al. Sci Rep 2026 doi:10.1038/s41598-026-37254-y Fig 5c; 28d from text.
B4: same source Fig 4c for discrepancy audit only; do not pool.
"""
import os,math,statistics as st,itertools,csv,sys
assert os.getenv("GITHUB_ACTIONS")=="true"
n=1.35
# B5 axis y=523.5 to 308.5 px, 0 to 800 MPa. B4 y=533 to 320 px.
# Recompute from raw graphical coordinates for traceability.
A=[(a,(1095-b)*350/1034,(1095-c)*350/1034) for a,b,c in
   [(12.5,1042,985),(23.6,981,744),(64.2,862,566),(106.5,542,114)]]
B=[((523.5-a)*800/215,(523.5-b)*800/215,c) for a,b,c in
   [(475,472,210),(465,460,360),(456,442,580),(408,365,630)]]
B4=[tuple((533-y)*800/213 for y in row) for row in
    [(485,490,478),(466,471,437),(437,453,406),(413,421,352)]]
def F(t):return (1+math.exp(-14/t))**n
def calc(a,b,c):
    r=b/a
    x=max(0,min(1,r**(1/n)-1))
    q=(1+x*x)**n
    return [v*b for v in (F(14),F(4.04),1,r,q,math.sqrt(max(1,r)))]
def score(rows):
    for j in range(6):
        err=[(calc(*z)[j]-z[2]) for z in rows]
        yield (st.mean(abs(e)/z[1] for z,e in zip(rows,err)),st.mean(abs(e)/z[2] for z,e in zip(rows,err)),st.mean(e/z[1] for z,e in zip(rows,err)))
for name,rows,delta in [('A',A,(.05,2,2)),('B',B,(8,8,5)),('B4',B4,(8,8,8))]:
    brackets=[]
    for i,(a,b,c) in enumerate(rows):
        r=b/a
        variations=[tuple(t+s*d for t,s,d in zip((a,b,c),signs,delta)) for signs in itertools.product((-1,1),repeat=3)]
        brackets.append(variations)
        print("DATA",name,i,*[round(z,4) for z in [a,b,c,r,c/b,*calc(a,b,c)]],
              "IN" if 1<r<2**n else "OUT","band",int(1<=c/b<=r))
    scores=list(score(rows))
    for j,s in enumerate(scores):
        # Worst and best sampled corners; not an experimental confidence interval.
        ranges=[[abs(calc(*z)[j]-z[2])/z[1] for z in sample] for sample in brackets]
        print("LOSS",name,j,*[round(v,6) for v in (*s,st.mean(map(min,ranges)),st.mean(map(max,ranges)))])
print("CHECK",F(14),F(4.04))
