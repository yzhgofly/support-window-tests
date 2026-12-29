"""Exploratory transfer test. Run only on public GitHub-hosted Linux."""
import os, math, ast, pathlib, csv, collections
assert os.environ.get("GITHUB_ACTIONS")=="true"
P=pathlib.Path
old=P("paired_v2.py").read_text()
def literal(k):
    return next(ast.literal_eval(x.value) for x in ast.parse(old).body if isinstance(x,ast.Assign) and getattr(x.targets[0],"id",None)==k)
y=literal("y")
assert len(y)==13
def curve(a,t):
    return (-math.expm1(-a/t))**1.35
def preds(t,start):
    return [(curve(i,t)-curve(start,t))/(curve(28,t)-curve(start,t)) for i in (7,14)]
def score(obs,hat):
    err=[hat[j]-r[j] for r in obs for j in range(2)]
    return sum(map(abs,err))/len(err), math.sqrt(sum(e*e for e in err)/len(err))
obs=[[a/c,b/c] for a,b,c in y]
def fit(data):
    return min((j/100 for j in range(50,6001)),key=lambda t:score(data,preds(t,0))[1])
tau=fit(obs)
print("FIT tau",tau,"control removed",fit(obs[1:]))
for t in (14,tau):
    print("TRAIN",t,preds(t,0),score(obs,preds(t,0)))
# Published mean rates relative to day 3. doi:10.3390/min14040433, Fig.8a and text
test=[[4*a/(25*c),11*b/(25*c)] for a,b,c in [(5.35,5.11,4.27),(10.11,5.35,3.73)]]
for t in (14,tau):
    print("TEST",t,"observations",test,"predicted",preds(t,3),"MAE RMSE",score(test,preds(t,3)))
    for temp,row in zip((20,40),test):
        print("TEMP",temp,t,score([row],preds(t,3)))
src=P("model.cpp").read_text()
assert src.count("-(t-F)/14")==1
P("age_model.cpp").write_text(src.replace("-(t-F)/14",f"-(t-F)/{tau:.2f}"))
P("age_grid.cpp").write_text(P("paired_v2.cpp").read_text().replace('"model.cpp"','"age_model.cpp"'))
P("age_report.py").write_text(old.split("# Published target")[0])
