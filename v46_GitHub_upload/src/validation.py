from engine35a import *
def validation(d,label,hr=1,mr=1,low=1,four=1,start=55):
 n=len(d['S72'])
 _,_,_,mix=pool(d,low,four)
 m=np.array([434,149])@mix/583
 initial=np.zeros((5,n,5))
 initial[0,:,2]=1;initial[1,:,3]=1;initial[2,:,4]=1
 initial[3,:,:2]=m[:,:1]/2;initial[3,:,2:]=m[:,1:]
 initial[4,:,2:4]=m[:,1:3]*np.stack([d['M2'],d['M3']],1)
 initial[4]/=initial[4].sum(1)[:,None]
 p2,p3,r2,r3,dc,c3,c4,_,_,_,ld=[d['NH%02d'%i] for i in range(3,14)]
 p0=-np.expm1(-d['r01']);z=d['r12']+d['r10'];p1=-np.expm1(-z)*d['r12']/z;r1=-np.expm1(-z)*d['r10']/z
 p0,p1,p2,p3=[1-(1-x)**hr for x in (p0,p1,p2,p3)]
 X=initial
 cum=np.zeros((5,n,3));rows=[]
 for i in range(5):
  X=X*(1-mortality(start+i,2026+i))**mr
  a,g,j,k,v=X.transpose(2,0,1)
  l=k*c3+v*(dc+c4)
  cum+=np.stack([l,l+v*ld,k*p3],2)
  X=np.stack([a*(1-p0)+g*r1,g*(1-r1-p1)+a*p0+j*r2,j*(1-r2-p2)+g*p1+k*r3,k*(1-r3-c3-p3)+j*p2,v*(1-dc-c4-ld)+k*p3],2)
  if i in [2,4]:
   for u,name in enumerate(['F2','F3','F4','LSM8–<12混合','模拟MASH F2–3']):
    for l,end in enumerate(['首次失代偿或HCC','再含直接肝病死亡','新发肝硬化']):
     if l==2 and u in (2,3):continue
     y=cum[u,:,l]*100
     obs=[1,1.6][i==4] if u==3 and l==0 else np.nan
     rows.append([label,name,i+1,end,np.mean(y),*np.quantile(y,[.025,.975]),obs,y.mean()/obs,np.mean(y>obs) if np.isfinite(obs) else np.nan])
 return rows
