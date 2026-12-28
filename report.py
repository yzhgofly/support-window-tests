import csv,math,statistics as st, json
from collections import Counter
from pathlib import Path
rows=[{k:(v if k=='set' else float(v)) for k,v in row.items()} for row in csv.DictReader(open("cases.csv"))]
def observed(a,k='t85',W=1460):return a[k]<=W
def write(n,data):
 with open(n+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,data[0].keys()); w.writeheader();w.writerows(data)
key=lambda a:tuple(a[k] for k in ('H','e','w','fill','mask'))
def get(g,split,dt):
 return {key(a):a for a in rows if a['set']==g and a['split']==split and a['step']==dt}
def table(D,W,k):
 counts=Counter()
 for x in D:
  if x[-1]:continue
  a,b,c,d=[D[x[:-1]+(j,)] for j in range(4)]
  y,z=observed(c,k,W),observed(d,k,W)
  counts['joint_known' if y and z else 'both_unknown' if not y and not z else 'lateral_only_known' if y else 'combined_only_known']+=1
  if y and z:counts['combined_later' if d[k]>c[k]+1e-6 else 'lateral_later' if c[k]>d[k]+1e-6 else 'tie']+=1
  counts['none_event']+=observed(a,k,W)
  counts['vertical_event']+=observed(b,k,W)
  counts['lateral_event']+=y
  counts['combined_event']+=z
 return counts
def pair(a,b):
 assert a.keys()==b.keys()
 dif=[abs(a[i]['t85']-b[i]['t85']) for i in a if observed(a[i]) and observed(b[i])]
 return dict(paired=len(dif),median=st.median(dif) if dif else None,maximum=max(dif,default=None),changed365=sum(observed(a[i],W=365)!=observed(b[i],W=365) for i in a),changed1460=sum(observed(a[i])!=observed(b[i]) for i in a))
def check(D,g,dt):
 out=[]
 for m in (0,1,2,3,4):
  L=[a for a in D.values() if (m==4 or a['mask']==m) and not observed(a,W=365)]
  for method in ['margin','instant']:
   yes=[a for a in L if a[method]>1e-7]
   out.append(dict(group=g,dt=dt,mask=m,test=method,eligible=len(L),later_events=sum(observed(a) for a in L),positive=len(yes),damage_grew=sum(a['end_damage']-a['d365']>1e-8 for a in yes),false_events=sum(observed(a) for a in yes),unresolved_without_event=sum(not observed(a) and a[method]<=1e-7 for a in L)))
 return out
report=[];comp=[];bounds=[]
for g,n in [('grid',126),('interlaced',32)]:
 old,new,fine=get(g,0,.05),get(g,1,.05),get(g,1,.025)
 assert len(new)==len(old)==len(fine)==4*n
 for code,a,b in [('law',old,new),('step',new,fine)]:
  for m in range(4):
   comp.append(dict(group=g,test=code,mask=m,**pair({x:r for x,r in a.items() if x[-1]==m},{x:r for x,r in b.items() if x[-1]==m})))
   if code=='law' and m<2:assert all((a[x]['t85']==b[x]['t85'] or math.isnan(a[x]['t85']) and math.isnan(b[x]['t85'])) for x in a if x[-1]==m)
 for tag,D in [('shared',old),('split',new),('fine',fine)]:
  for k in ['t70','t80','t85']:
   for W in [365,730,1460]:
    t=table(D,W,k)
    report.append(dict(group=g,model=tag,event=k,window=W,n=n,**{k:t[k] for k in 'joint_known both_unknown lateral_only_known combined_only_known combined_later lateral_later tie none_event vertical_event lateral_event combined_event'.split()}))
 bounds+=check(new,g,.05)+check(fine,g,.025)
for a in rows:
 for lo,hi in [('t70','t80'),('t80','t85')]:
  if observed(a,hi):assert a[lo]<=a[hi]
 assert a['residual']<1e-7
write('paired',report);write('checks',comp);write('arrest',bounds)
write('central',[a for a in rows if a['set'] in ('legacy','clock_only','interpolate','placement','steps','reference')])
extra=[a for a in rows if a['set']=='sensitivity']
assert len(extra)==108
sens=[]
for key1 in ['modulus','dilation','gv','gh']:
 for val in sorted(set(a[key1] for a in extra)):
  L=[a for a in extra if a[key1]==val]
  sens.append(dict(factor=key1,value=val,n=len(L),by365=sum(observed(a,W=365) for a in L),by1460=sum(observed(a) for a in L)))
write('factor',sens)
loss=[a for a in rows if a['set']=='remove']
out=dict(rows=len(rows),residual=max(a['residual'] for a in rows),remove=len(loss),events_after_loss=sum(observed(a) for a in loss))
Path('summary.json').write_text(json.dumps(out))
print(out)
