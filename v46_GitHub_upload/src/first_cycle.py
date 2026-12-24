"""Independent first-cycle comparisons for Supplementary Table S3."""
from scipy.integrate import quad
from scipy.optimize import brentq
import numpy as np
import pandas as pd
import engine35a as m

d=m.draw(0)
states=[]
m.calc(d,state_trace=states)
p=lambda k:d[k][0]
q=1-m.mortality(55,2026);H=-np.log(77/358)
S=lambda t,k:np.exp(-H*(t/72)**k)
k=brentq(lambda v:(quad(lambda t:S(t,v),0,72)[0]-72*77/358)/(281/358)-20.1,.1,3)
e=quad(lambda t:S(t,k),0,52)[0]/52
ann=lambda x:1-(1-x)**(52/72)
rr=ann(.206)/ann(.356)
X,Y=states[0];checks=[]
for j in [0,1]:
 for a in [0,1]:
  delta=[ann(.386)-ann(.186),ann(.36)-ann(.24)][j]
  def hand(ex):
   b=.081+a*delta*ex;f=[.1413,.095][j]*(1-a*ex*(1-rr));ca=.0034*j
   z=np.zeros(7);z[1+j:4+j]=[b,1-b-f-ca,f];z[6]=ca
   return z
  z=hand(e);on=hand(1)[:4]*a*S(52,k)
  test=Y[a,j,0,:7].copy();test[:4]+=Y[a,j,0,7:]
  c=np.array([p('CO09')]*3+[p('CO09')+2*p('CO08'),p('CO10')+2*p('CO08'),p('CO11'),p('CO12')])
  c_model=np.r_[c,c[:4]]
  u=np.array([p('UT01')]*4+[p('UT02'),p('UT03'),p('UT04')]);ex=a*e*(1+q)/2
  u_model=np.r_[u,u[:4]]
  cost=(c[j+2]+q*z@c)/2+ex*(16696.68+361.2150285368777)
  util=(.773+q*z@u)/2+.03*ex-a*.231*.04
  exp=X[a,j,0,7:].sum()* float(m.timing(d,"fit")[0][1][0])*(1+q)/2
  co=(X[a,j,0]@c_model+q*Y[a,j,0]@c_model)/2+exp*(p('CO01')+p('CO07'))
  ut=(X[a,j,0]@u_model+q*Y[a,j,0]@u_model)/2+exp*p('UT07')-a*p('EFF12')*p('UT08')
  for key,l,r in zip(['F0','F1','F2','F3','F4','DC','HCC','on_F0','on_F1','on_F2','on_F3','cost','QALY','exposure'],[*z,*on,cost,util,ex],[*test,*Y[a,j,0,7:],co,ut,exp]):
   checks.append([j+2,a,key,l,r,abs(l-r)])
assert max(v[-1] for v in checks)<1e-6
m.save('first_cycle',pd.DataFrame(checks,columns='stage arm measure independent engine error'.split()))
