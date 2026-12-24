from engine35a import *
from functools import lru_cache
# Figure 1C/D, BMI >=28 and <28. S2 denominators. Percentages rounded by source.
cells=[('医院肥胖',1629,27,15.6,7.8),('医院非肥胖',3542,6.8,3.6,2),('基层肥胖',758,26.1,13.2,5.2),('基层非肥胖',3796,9.9,4.6,1.6)]
@lru_cache(None)
def cdc(n):
 rng=np.random.default_rng(4821)
 group={}
 for label,N,a,c,h in cells:
  p=np.array([a-c,c-h,100-a+h])/100
  group[label]=rng.dirichlet(N*p,n)[:,:2] if n>1 else p[None,:2]
 for key in ['医院','基层','肥胖','非肥胖','合并']:
  pick=[(k,u) for k,u,*_ in cells if k.startswith(key) or k[2:]==key or key=='合并']
  group[key]=sum(group[k]*u for k,u in pick)/sum(u for k,u in pick)
 return group

def rates(d,frac=None,population='MASH',confirm=.25,low=1):
 E,_,screen,mix=pool(d,low=low,population=population,confirm=confirm)
 if population=='proxy':chance=np.full((len(E),2),float(confirm))
 elif population=='biopsy':chance=mix[:,:,1]+mix[:,:,2]
 else:chance=mix[:,:,1]*d['M2'][:,None]+mix[:,:,2]*d['M3'][:,None]
 r=np.asarray(d['frac12'] if frac is None else frac)
 out={}
 for lab,v in cdc(len(E)).items():
  a=v[:,0];b=v[:,1]*r
  out[lab]=(a+b,a*chance[:,0]+b*chance[:,1])
 return out
