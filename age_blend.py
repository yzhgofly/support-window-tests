import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    from age_extend import A,B,C,B4,row,st,os
assert os.getenv('GITHUB_ACTIONS')=='true'
# Exploratory after inspecting all series. Hold out complete sources.
def fold(bsource):
    sets={k:[row(t,y) for y in data] for k,data,t in [('A',A,(7,14,28)),('B',bsource,(7,14,28)),('C',C,(3,14,56))]}
    for out in sets:
        def scores(k,i,j,w):
            e=[(1-w)*v[i]+w*v[j] for v in sets[k]]
            return st.mean(map(abs,e)),st.mean(e)
        def criterion(p):
            x=[scores(k,*p)[0] for k in sets if k!=out]
            return max(x),st.mean(x),p
        best=min(((i,j,m/10) for i in range(8) for j in range(i+1,8) for m in range(11)),key=criterion)
        print('HOLD',out,best,'MAE,bias',*scores(out,*best),'fixed',*scores(out,0,0,0))
for d in [B,B4]:
    print('MAIN' if d is B else 'ALTERNATE')
    fold(d)
