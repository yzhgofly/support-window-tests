import csv,math,statistics as st
def read(name):
 return list(csv.DictReader(open(name+'.csv')))
def key(a):
 return tuple(float(a[k]) for k in ('H','e','w','mask'))+(float(a.get('F',a.get('fill'))),)
data=read('matched')
base={key(a):float(a['t85']) for a in data if a['branch']=='0'}
assert len(base)==316
def known(v):return v<=1460
def save(name,L):
 with open(name+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,L[0].keys());w.writeheader();w.writerows(L)
out=[]
for g in ('0','1'):
 for mask in ('2','3'):
  for off in ('7','14','28'):
   for b in ('1','2','3','4'):
    a=[x for x in data if (x['group'],x['mask'],x['offset'],x['branch'])==(g,mask,off,b) and float(x['anchor'])>0 and float(x['plastic'])>1e-14]
    x=[base[key(r)] for r in a];y=[float(r['t85']) for r in a]
    out.append(dict(group=g,mask=mask,offset=off,branch=b,n=len(x),baseline=sum(map(known,x)),new=sum(map(known,y)),gained=sum(not known(i) and known(j) for i,j in zip(x,y)),lost=sum(known(i) and not known(j) for i,j in zip(x,y)),median_scale=st.median(float(v['scale']) for v in a)))
save('landmarks',out)
save('typical',[x for x in data if key(x)==(1500,.68,.55,3,3)])
rows=read('cases')
loss=[x for x in rows if x['set']=='remove']
print('loss changes',sum(float(x['end_damage'])>float(x['d365'])+1e-8 for x in loss))
out=[]
for g in ('grid','interlaced'):
 def sample(b):return {key(x):x for x in rows if x['set']==g and x['split']==str(b) and x['step']=='0.05'}
 old=sample(0);new=sample(1)
 for k in old:
  if k[3]<2:continue
  x=base[k];y=float(old[k]['t85'])
  assert (math.isnan(x) and math.isnan(y)) or abs(x-y)<1e-6
 for m in [2,3]:
  keys=[k for k in old if k[3]==m]
  for W in (365,730,1460):
   x=[float(old[k]['t85'])<=W for k in keys];y=[float(new[k]['t85'])<=W for k in keys]
   out.append(dict(group=g,mask=m,W=W,gained=sum(not i and j for i,j in zip(x,y)),lost=sum(i and not j for i,j in zip(x,y)),threshold_changes=sum((float(new[k]['t70'])<=W)!=(float(new[k]['t85'])<=W) for k in keys)))
save('directions',out)
