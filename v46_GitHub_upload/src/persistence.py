import engine35a as m
import numpy as np
import pandas as pd
original=m.timing
def timing(d,mode):
 base,tail,cap=mode.split(':')
 t=original(d,base)
 if tail:
  h=-np.log(1-float(tail))
  t=t[:1]+[(np.full_like(t[0][0],np.exp(-h)),np.full_like(t[0][0],-np.expm1(-h)/h))]*81
 if cap:
  k=int(cap)
  t=[(a if j<k-1 else a*0,b if j<k else b*0) for j,(a,b) in enumerate(t)]
 return t
m.timing=timing
D=m.draw(0)
ref=pd.read_csv(next(m.here.glob('02_*.csv')))
cases=['fit::','fit:0.2:','fit:0.1:','continuous::','china::','china:0.2:','china:0.1:','fit::2','fit::5','fit::10','diabetes::','exp::']
rows=[];curves=[]
for mode in cases:
 t=timing(D,mode)
 st=np.r_[1.,np.cumprod([a[0] for a,b in t])]
 assert np.all(np.diff(st)<=0)
 for i,y in enumerate(st[:11]):curves.append([mode,i,y])
 r=m.calc(D,mode=mode).iloc[0]
 yr=m.calc(D,mode=mode,annual=True)[0]
 np.testing.assert_allclose([yr[:5,2].sum()/1e9,yr[:,0].sum(),yr[:,1].sum(),yr[:5,5].sum()],[r.budget_bn,r.F4_2040,r.LRE_2040,r.starts5])
 if mode in cases[:2]+[cases[i] for i in [3,4,10,11]]:
  assert np.isclose(ref.F4_10,r.F4_10,rtol=1e-9).any()
  q=ref.loc[np.isclose(ref.F4_10,r.F4_10,rtol=1e-9)].iloc[0]
  for c in ['F4_10','LRE_10','budget_bn','ICER','qaly','cost','F4_2040','LRE_2040']:np.testing.assert_allclose(r[c],q[c],rtol=1e-8)
 rows.append(dict(mode=mode,year2=st[2],year5=st[5],**r))
df=pd.DataFrame(rows)
assert np.isclose(df.starts5,df.starts5[0]).all()
np.testing.assert_allclose(df.loc[9,['F4_10','LRE_10']].astype(float),df.loc[0,['F4_10','LRE_10']].astype(float))
assert df.loc[7,'F4_10']<df.loc[8,'F4_10']<df.loc[9,'F4_10']
assert np.all(np.diff(df.F4_10[:4])>0)
df.to_csv(m.here/'persistence.csv',index=False)
pd.DataFrame(curves,columns=['mode','year','fraction']).to_csv(m.here/'curves.csv',index=False)
print(df[['mode','S52','weeks','year5','F4_10','LRE_10','ICER','budget_bn']].round(4).to_string(index=False))

