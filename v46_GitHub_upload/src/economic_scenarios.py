"""Cost scenarios and exploratory national outcomes for Tables S4 and S5."""
import numpy as np
import pandas as pd
import engine35a as m

# Cao et al., Additional file 1, Table S3. Published national direct costs.
pr=np.array([62349,53892,43437,18168,91356],dtype=float)*1.06007

def save(rows,name,columns):
    m.save(name,pd.DataFrame(rows,columns=columns.split()))

rows=[];events=[]
for cal in [False,True]:
 for name,f,r in [('Base',1,.05),('Costs x0.5',.5,.05),('Costs x1.5',1.5,.05),('Discount 3%',1,.03),('Cao',1,.05)]:
  v=m.draw(0)
  for i in range(9,13):v['CO%02d'%i]*=f
  tr=[]
  x=m.calc(v,cal=cal,discount=r,state_trace=tr).iloc[0]
  E,starts,_,_=m.pool(v);w=E[0]/E.sum()
  vint=np.zeros((2,2,83));adj=bud=0;ev=np.zeros((2,2))
  ca=np.array([.0034,.0141,.0711])*(.0555411050720734 if cal else 1)
  price=np.full(83,pr[3]);price[:3]=pr[:3];price[9]=pr[4]
  for i,(X,Y,*_) in enumerate(tr):
   b=X[:,:,0,:7].copy();b[:,:,:4]+=X[:,:,0,7:]
   inc=b[:,:,3:6]@ca;death=(b[:,:,4]*.0077+b[:,:,5]*.0858)*(.0328850063049514 if cal else 1)+b[:,:,6]*.486
   end=np.roll(vint*(1-.486),1,axis=2);end[:,:,0]=inc
   assert np.allclose(end.sum(2),Y[:,:,0,6],atol=1e-12,rtol=0)
   diff=lambda a:a[1]-a[0]
   c0=diff(vint@(price-v['CO12'][0]));c1=diff(end@(price-v['CO12'][0]))
   adj+=np.sum(w*(m.S[0,:,i,None]*(m.age[:,None]+i<100)*c0+m.S[0,:,i+1,None]*c1))*.5/(1+r)**(i+.5)
   for t in range(max(0,15-i)):
    W=starts[t][0]
    ev+=np.stack([inc,death])@(W.T@m.S[t,:,i+1])
    if i+t<5:bud+=.5*np.sum(W*(m.S[t,:,i,None]*(m.age[:,None]+i<100)*c0+m.S[t,:,i+1,None]*c1))
   vint=end
  if name=='Base':
   for l,ab in zip(['HCC','Liver deaths'],ev):events.append([int(cal),l,*ab,ab[0]-ab[1]])
  cost=x.cost+(adj if name=='Cao' else 0)
  rows.append([int(cal),name,cost,x.qaly,cost/x.qaly if cost>0 else 'Dominant',x.budget_bn+(bud/1e9 if name=='Cao' else 0)])
save(rows,'economics','cal scenario cost qaly ICER bn')
save(events,'exploratory','cal outcome usual drug fewer')
