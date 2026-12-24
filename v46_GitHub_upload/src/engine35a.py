"""v46 state-transition model with bundled aggregate input snapshots."""
import sys,os,json
from pathlib import Path
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.special import gammainc, gammaln
from scipy.optimize import brentq
from scipy.stats import spearmanr
from functools import lru_cache

project = Path(__file__).resolve().parents[1]
inputs = project / "inputs"
here = Path(os.environ.get("MASH_OUTPUT_DIR", project / "outputs")).resolve()
here.mkdir(parents=True, exist_ok=True)
def save(name, records):
    pd.DataFrame(records).to_csv(here / (name + ".csv"), index=False,
                                 encoding="utf-8-sig", float_format="%.12g")

spec = pd.read_csv(inputs / "parameters.csv")
constants = json.loads((inputs / "constants.json").read_text(encoding="utf-8"))
gdp = constants["reference_cny_per_qaly"]
dia = constants["baseline_diabetes_population"]
population = pd.read_csv(inputs / "population.csv", index_col="year")
age = population.columns.astype(int).to_numpy()
pop = population.to_numpy()
adult = pop[0].sum()
weights = pd.read_csv(inputs / "screening_age_weights.csv", index_col="age").to_numpy()
biopsy_mix = pd.read_csv(inputs / "biopsy_stage_mix.csv").to_numpy()
mortality_grid = pd.read_csv(inputs / "background_mortality.csv").set_index(["age", "year"]).mortality.to_dict()

def mortality(age, year):
    return mortality_grid[int(age), int(year)]

def duration(mode, cycle):
    keep, exposure = constants["persistence"][mode]
    if cycle:
        stop = 1 - keep
        exposure = -stop / np.log1p(-stop)
    return keep, exposure

q = np.array([[mortality(a, y) for a in age] for y in range(2026, 2041)])
S = np.ones((15, 17, 83))
for start in range(15):
    for j, a in enumerate(age):
        for cycle in range(82 if not start else 15-start):
            attained_age = a + cycle
            survival = 1 - mortality(attained_age, 2026 + start + cycle) if attained_age < 100 else 0
            S[start, j, cycle+1] = S[start, j, cycle] * survival
def integral(h,k):
 return np.exp(gammaln(1+1/k)-np.log(h)/k)*gammainc(1/k,h)
def draw(n,seed=20261222):
 r=np.random.default_rng(seed)
 d={}
 for row in spec.itertuples():
  key=row.id.split('-')[0]
  if key in ['NH02','EFF10']:continue
  m=float(row.model_value);dist=row.distribution.split(',')[0]
  if not n or dist=='Fixed':v=np.full(n or 1,m)
  else:
   sd=float(row.distribution.split('SD ')[1])
   if dist=='beta':
    c=m*(1-m)/sd**2-1;v=r.beta(m*c,(1-m)*c,n)
   elif dist=='gamma':v=r.gamma((m/sd)**2,sd**2/m,n)
   else:assert dist=='normal';v=r.normal(m,sd,n)
  d[key]=v
 def prop(a,c):return r.beta(a,c-a,n) if n else np.array([a/c])
 d['S72']=prop(77,358)
 d['meanStop']=r.normal(20.1,16.9/np.sqrt(281),n) if n else np.array([20.1])
 h=-np.log(d['S72']);lo=np.full_like(h,.05);hi=lo+4
 for _ in range(45):
  k=(lo+hi)/2
  flag=(integral(h,k)-np.exp(-h))*72/(1-np.exp(-h))<d['meanStop']
  lo=np.where(flag,k,lo);hi=np.where(flag,hi,k)
 d['shape']=k
 assert np.allclose((integral(h,k)-np.exp(-h))*72/(1-np.exp(-h)),d['meanStop'])
 d['M2']=prop(75,105);d['M3']=prop(32,40)
 for name,v,l,u in [('r01',.1044,.0734,.1485),('r12',.0645,.0353,.1178),('r10',.023,.0084,.0629)]:
  d[name]=v*np.exp(r.normal(0,np.log(u/l)/3.92,n)) if n else np.array([v])
 for keys,cnt in [('LHx',[434,149,25153]),('ABCD',[178,78,69,35])]:
  vals=r.dirichlet(cnt,n) if n else np.array([np.array(cnt)/sum(cnt)])
  for name,v in zip(keys,vals.T):d[name]=v
 d['dia_lsm']=prop(275,3400)
 # S6 arm estimates, approximate denominators for imputed proportions
 for nm,pt,den in [('F2a',.386,169),('F2b',.186,81),('F3a',.36,365),('F3b',.24,185)]:
  d[nm]=prop(pt*den,den)
 # S13 conditional on observed outcomes, normalise placebo rounding
 for nm,vals,den in [('Ta',[.45,.371,.179],168),('Tb',[.227,.424,.348],81),('clinic',[385,267,4519],5171),('primary',[412,224,3918],4554)]:
  p=np.array(vals)/sum(vals)
  v=r.dirichlet(p*den,n) if n else p[None,:]
  for j in range(2):d[nm+str(j)]=v[:,[0,2 if nm.startswith('T') else 1][j]]
 d['frac12']=r.uniform(0,1,n) if n else np.array([2/3])
 return d
def timing(d,mode):
 h=-np.log(d['S72']);k=d['shape'] if mode!='exp' else np.ones_like(h)
 z=52/72
 first=np.exp(-h*z**k)
 a=integral(h*z**k,k)
 second=(integral(h,k)-a*z+np.exp(-h)*(-np.expm1(-h*(2*z-1)))/h)/z/first
 if mode=='continuous':return [(h*0+1,h*0+1)]*82
 if mode in ('china','diabetes'):return [(h*0+u,h*0+v) for u,v in [duration(mode,i) for i in range(82)]]
 if mode=='later':return [(first,a)]+[(h*0+.8,h*0+.2/-np.log(.8))]*81
 return [(first,a),(np.exp(-2*z*h)/first,second)]+[(np.exp(-z*h),-np.expm1(-z*h)/(z*h))]*80
def pool(d,low=1,four=1,flow='stock',population='MASH',confirm=.25):
 # transport biopsy marginal uncertainty jointly to both intervals
 M=biopsy_mix
 if 'italy' in d:
  M=np.tile(np.array([16,17,21,6])/60,(2,1))
 mix=M[None,:,:]*(np.stack([d[x] for x in 'ABCD'],1)/np.array([178,78,69,35])*360)[:,None,:]
 mix/=mix.sum(2,keepdims=True)
 mix[:,:,0]+=mix[:,:,2]*(1-low)+mix[:,:,3]*(1-four);mix[:,:,2]*=low;mix[:,:,3]*=four
 bands=weights*(np.stack([d['L'],d['H']],1)*25736/[434,149])[:,None,:]
 screen=bands.sum(2)@pop[0]
 mat=(bands@mix[:,:,1:3])*np.stack([d['M2'],d['M3']],1)[:,None,:]
 if population=='proxy':
  assert 0<confirm<=1
  mat=bands*confirm
 elif population=='biopsy':mat=bands@mix[:,:,1:3]
 elif population!='MASH':raise ValueError(population)
 E=pop[0,:,None]*mat
 stock=E.sum((1,2))
 starts=[E*.05];full=E.copy()
 for t in range(1,15):
  # Explicit age-band turnover, 18–19 is a two-year age band.
  y=1-q[t-1]
  if flow=='legacy':
   w=E[:,:,1].sum(1)/stock
   surv=y[None,:]*(1-(w*d['NH04'])[:,None])
   prior=pop[t-1]*mat.sum(2)
   rem=prior*.8;rem[:,-1]=prior[:,-1];rem[:,1:]+=prior[:,:-1]*.2
   new=np.maximum(0,pop[t]*mat.sum(2)-rem*surv)
   part=mat/mat.sum(2,keepdims=True)
   starts.append(new[:,:,None]*part*.05*min(5,t+1))
   continue
  def carry(x):
   z=x*y[None,:,None]
   z[:,:,1]*=1-(d['NH04']+d['NH08'])[:,None]
   rate=np.array([.5]+[.2]*15+[0])
   v=z*(1-rate[:,None]);v[:,1:]+=z[:,:-1]*rate[:-1,None]
   return v
  remain=carry(pop[t-1,:,None]*mat).sum(2)
  target=pop[t,:,None]*mat
  net=np.maximum(0,target.sum(2)-remain)
  full=carry(full)
  starts.append((.05*full if t<5 else 0)+(.05*min(5,t+1) if flow!='closed' else 0)*net[:,:,None]*(mat/mat.sum(2,keepdims=True)))
 return E,starts,screen,mix
def calc(d,flow='stock',mode='fit',joint=True,half=True,scale=1,borrow=1,low=1,cal=False,ug=1,reg=1,early=False,annual=False,trial="S6",duration="full",four=1,population="MASH",confirm=.25,trace=None,discount=.05,state_trace=None):
 assert duration in ('full','fade') and borrow in (0,1)
 E,starts,screen,mix=pool(d,low,four,flow=flow,population=population,confirm=confirm)
 n=len(E);stock=E.sum((1,2));w=E/stock[:,None,None]
 ts=timing(d,mode)
 nat=[d['NH%02d'%i] for i in range(3,14)]
 p2,p3,r2,r3,dc,ca3,ca4,cad,dd,dh,dl=nat
 if cal:
  ca3,ca4,cad=[v*.0555411050720734 for v in (ca3,ca4,cad)]
  dd,dl=dd*.0328850063049514,dl*.0328850063049514
 p0=-np.expm1(-d['r01']);z=d['r12']+d['r10'];p1=-np.expm1(-z)*d['r12']/z;r1=-np.expm1(-z)*d['r10']/z
 ann=lambda p:1-(1-p)**(52/72)
 rr=ann(d['EFF06'])/ann(d['EFF06P'])
 add=(ann(d['EFF01'])-ann(d['EFF02']))*reg
 a2=a3=add
 if trial in ('S6','S13','ratio'):
  a2=ann(d['F2a'])-ann(d['F2b'])
  a3=ann(d['F3a'])-ann(d['F3b'])
  if trial=='ratio':
   a2=r2*(ann(d['F2a'])/ann(d['F2b'])-1)
   a3=r3*(ann(d['F3a'])/ann(d['F3b'])-1)
  if trial=='S13':
   def joint_exit(key):
    imp,worse=d[key+'0'],d[key+'1']
    z=ann(imp+worse)/(imp+worse)
    return imp*z,worse*z
   ia,wa=joint_exit('Ta');ib,wb=joint_exit('Tb')
   a2=ia-ib;rr=wa/wb
  a2=a2*reg;a3=a3*reg
 elif trial=='phase2':a2=a3=(ann(.43)-ann(.33))*reg
 elif trial!='pooled':raise ValueError(trial)
 floor=(a2 < -r2)|(a3 < -r3)
 a2=np.maximum(-r2,a2);a3=np.maximum(-r3,a3)
 # shape (arm, initial stage, draw, state), with background survival factored out
 X=np.zeros((2,2,n,11))
 for j in [0,1]:X[0,j,:,2+j]=1;X[1,j,:,9+j]=1
 c,u=d['CO09'],d['UT01'];us=2*d['CO08']
 costs=np.stack([c,c,c,c+us,d['CO10']+us,d['CO11'],d['CO12']]+[c,c,c,c+us],1)
 utils=np.stack([u]*4+[d['UT02'],d['UT03'],d['UT04']]+[u]*4,1)
 total=np.zeros((n,7));yr=np.zeros((n,15,6))
 if flow=='legacy':
  extra=[]
  for t in range(1,5):
   ages=age+t;idx=np.minimum(95,ages//5*5)//5-3
   counts=E.sum(2)[:,:,None]*.05*(ages<100)[None,:,None]
   mat=E[:,idx,:];counts=counts*mat/mat.sum(2,keepdims=True)
   surv=np.ones((17,16))
   for i in range(15-t):surv[:,i+1]=surv[:,i]*[1-mortality(int(a+i),2026+t+i) if a+i<100 else 0 for a in ages]
   extra.append((t,counts,surv,ages))
 else:extra=[]
 cohorts=[(t,x,S[t],age) for t,x in enumerate(starts)]+extra
 for t,x,_,_ in cohorts:yr[:,t,5]+=x.sum((1,2))
 for i,(keep,e) in enumerate(ts):
  assert ((keep>=0)&(e>=keep-1e-9)&(e<=1+1e-9)).all()
  Y=np.zeros_like(X)
  # e is exposure, ee is exposure weighted by efficacy. sfull applies to full-cycle persisters.
  ee=e;sfull=1.
  if duration=='fade' and i>0:
   late=2**(-max(i+.5-72/52,0)/2)
   if i==1:
    assert mode=='fit'
    h=-np.log(d['S72'])
    pre=(integral(h,d['shape'])*72/52-ts[0][1])/ts[0][0]
    ee=pre+(e-pre)*late
    sfull=20/52+32/52*late
   else:ee=e*late;sfull=late
  assert np.all(ee>=keep*sfull-1e-9) and np.all(ee-keep*sfull<=1-keep+1e-9)
  f=X[:,:,:,3]*p3+X[:,:,:,10]*p3*(1-borrow*scale*ee*(1-rr))
  l=(X[:,:,:,3]+X[:,:,:,10])*ca3+X[:,:,:,4]*(dc+ca4)
  for h in (0,7):
   for j in range(4):
    x=X[:,:,:,h+j]
    prog=[p0,p1,p2,p3][j];back=[0,r1,r2,r3][j];cancer=ca3 if j==3 else 0
    eff=prog*(1-rr)*scale*(borrow if j==3 else (early or j==2))
    rev=(a2 if j==2 else a3)*scale if j>=2 else 0
    for dst,v,change in [(j+1,prog,-eff),(max(0,j-1),back,rev),(j,1-prog-back-cancer,eff-rev)]:
     mass=v+(ee*change if h else 0)
     on=keep*(v+(sfull if joint else ee)*change) if h and dst<4 else 0
     if np.min(mass-on)<-1e-10 or np.min(on)<-1e-10:raise ValueError('negative transition')
     Y[:,:,:,dst]+=x*(mass-on)
     if h and dst<4:Y[:,:,:,7+dst]+=x*on
    Y[:,:,:,6]+=x*cancer
  a,g,h=X[:,:,:,4],X[:,:,:,5],X[:,:,:,6]
  Y[:,:,:,4]+=a*(1-dc-ca4-dl)
  Y[:,:,:,5]+=a*dc+g*(1-cad-dd)
  Y[:,:,:,6]+=a*ca4+g*cad+h*(1-dh)
  assert np.allclose(Y.sum(3)+a*dl+g*dd+h*dh,X.sum(3),atol=1e-11,rtol=0)
  diff=lambda z:z[1]-z[0]
  val=lambda Z,v:np.einsum('jnk,nk->nj',diff(Z),v)
  c0,c1,u0,u1=val(X,costs),val(Y,costs),val(X,utils),val(Y,utils)
  mult=X[1,:,:,7:].sum(2).T*e[:,None]
  def weighted(T,U):
   years=mult*((T+U)/2 if half else T)
   drug=years*d['CO01'][:,None]
   money=(c0*T+c1*U)/2+drug+years*d['CO07'][:,None]
   util=(u0*T+u1*U)/2+years*(ug*d['UT07'])[:,None]-(i==0)*T*(d['EFF12']*d['UT08'])[:,None]
   return np.stack([-diff(f).T*U,-diff(l).T*U,money,drug,util,years],2).sum(1)
  wt=lambda W,L:np.einsum('naj,a->nj',W,L)
  vals=weighted(wt(w,S[0,:,i]*(age+i<100)),wt(w,S[0,:,i+1]))
  if trace is not None:
   trace.append(vals[:,:2].copy()*1000)
  total[:,:2]+=vals[:,:2]*1000*(i<10);total[:,2:6]+=vals[:,2:]/(1+discount)**(i+.5);total[:,6]+=vals[:,0]*1000
  if i<15:
   for t,x,s,ages in cohorts:
    if t+i>=15:continue
    yr[:,t+i,:5]+=weighted(wt(x,s[:,i]*(ages+i<100)),wt(x,s[:,i+1]))[:,[0,1,2,3,5]]
  assert Y.min()>=-1e-10
  if state_trace is not None:
   state_trace.append((X.copy(),Y.copy()))
  X=Y
 if annual:return yr
 cost=total[:,2];qal=total[:,4]
 tests=adult/stock;diatests=screen/stock/(d['dia_lsm']*.8018595797413647)
 starts5=yr[:,:5,5].sum(1);budget=yr[:,:5,2].sum(1)
 return pd.DataFrame(dict(F3share=E[:,:,1].sum(1)/stock,qualified=stock/screen,bound=floor.astype(int),add2=a2+0*r2,add3=a3+0*r3,RR=rr,stock=stock,screen=screen,F4_10=total[:,0],LRE_10=total[:,1],F4_life=total[:,6],cost=cost,qaly=qal,ICER=np.divide(cost,qal,out=np.full(n,np.nan),where=qal>0),drugPV=total[:,3],yearsPV=total[:,5],starts5=starts5,starts=yr[:,:,5].sum(1),F4_2040=yr[:,:,0].sum(1),LRE_2040=yr[:,:,1].sum(1),budget_bn=budget/1e9,drug_bn=yr[:,:5,3].sum(1)/1e9,tests=tests,dia_tests=diatests,total_bn=(budget+starts5*260*tests)/1e9,dia_bn=(budget+starts5*260*diatests)/1e9,S52=ts[0][0],weeks=52*ts[0][1],NMB=gdp*qal-cost))