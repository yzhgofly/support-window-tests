import os,runpy,hashlib,math
assert os.getenv("GITHUB_ACTIONS")=="true"
def read(name,expected):
    assert hashlib.sha256(open(name,'rb').read()).hexdigest()==expected
    os.replace(name,'paired_grid.csv')
    data=runpy.run_path("age_report.py")
    os.replace('paired_grid.csv',name)
    return data['d'],data['decision']
old,dec=read('original.csv','8a456dc1f160b45ac9bf45fa8d847a4fc7323eb4af03260a1433f3fb6f6f958f')
new,_=read('updated.csv','419b2cd1081efb7a5078032ff646d0668043b2d70538b5ef37903867ea81a745')
assert old.keys()==new.keys()
for e in (200,400,800,1800):
    keys=[k for k in old if k[0]==e and k[1]==.85 and k[-1]==.025]
    assert len(keys)==126
    for j in range(3):
        for w in (365,730,1460):
            changed=[k for k in keys if dec(old[k],j,w)!=dec(new[k],j,w)]
            print("COMPARE",e,j,w,len(changed))
    diffs=[abs(old[k][x][2]-new[k][x][2]) for k in keys for x in old[k] if math.isfinite(old[k][x][2]+new[k][x][2])]
    print("TIMES",e,len(diffs),max(diffs))
