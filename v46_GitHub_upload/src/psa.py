from channels import *
from itertools import product
N=10000
base='基础'
joint='联合保守'
scenes={base:{},'F3无直接保护':dict(borrow=0),'七成疗效':dict(scale=.7),'无额外效用':dict(ug=0),
'无保护与七成':dict(borrow=0,scale=.7),'无保护与无效用':dict(borrow=0,ug=0),'七成与无效用':dict(scale=.7,ug=0),
joint:dict(borrow=0,scale=.7,ug=0),'疗效衰减':dict(duration='fade'),'低F3':dict(low=.25),'低F3联合保守':dict(low=.25,borrow=0,scale=.7,ug=0),
'中国持续性':dict(mode='china'),'旧GBD系数':dict(cal=True),'35旧代理':dict(population='proxy',confirm=.25),'S13联合转移':dict(trial='S13')}
def dataset(name):return pd.read_csv(here/('11_'+name+'.csv'))
def main():
 d=draw(N)
 params=pd.DataFrame(d).drop(columns=['clinic0','clinic1','primary0','primary1'])
 for name,a in cdc(N).items():
  params[name+'8_10']=a[:,0];params[name+'10_13']=a[:,1]
 save('10_配对抽样输入',params)
 summary=[];ce=[];conv=[];paired=[];corr=[];national=[]
 for name,kw in scenes.items():
  x=pd.concat([calc({k:v[j:j+2000] for k,v in d.items()},**kw) for j in range(0,N,2000)],ignore_index=True)
  if name==base:ref=x.copy()
  assert len(x)==N and np.isfinite(x.drop(columns='ICER')).all().all()
  assert (x.ICER.isna()==(x.qaly<=0)).all()
  save('11_'+name,x)
  for k,v in x.items():
   summary.append([name,k,v.count(),v.mean(),*v.quantile([.025,.5,.975]),v.std()/np.sqrt(v.count())])
  for k in ['F4_10','LRE_10','F4_2040','budget_bn','NMB','cost','qaly']:
   v=x[k]-ref[k];paired.append([name,k,v.mean(),*v.quantile([.025,.5,.975]),(v>1e-8).mean()])
  for n in (1000,2500,5000,N):
   z=x.iloc[:n];prob=(z.NMB>0).mean()
   conv.append([name,n,z.F4_10.mean(),z.cost.mean()/z.qaly.mean(),prob,(z.qaly*3*gdp>z.cost).mean(),np.sqrt(prob*(1-prob)/n),sum(z.qaly<=0),sum(z.bound),((z.cost<0)&(z.qaly>0)).mean()])
  for mult in np.arange(0,3.01,.025):
   net=x.qaly*mult*gdp-x.cost;prob=(net>0).mean()
   ce.append([name,mult,prob,net.mean(),np.sqrt(prob*(1-prob)/N)])
  if name in (base,joint,'低F3','F3无直接保护'):
   for k in ['stock','qualified','F4_10','F4_2040','budget_bn','NMB']:
    for j,v in params.items():
     if v.nunique()>1:corr.append([name,k,j,spearmanr(x[k],v).statistic])
  for cov in (.1,.25,.5):
   for k in ['starts5','starts','F4_2040','LRE_2040','budget_bn','drug_bn']:
    v=x[k]*cov/.25
    national.append([name,cov,k,v.mean(),*v.quantile([.025,.5,.975])])
  print(name,conv[-1],flush=True)
 for f,a,cols in [('12_概率汇总',summary,'model metric n mean lo median hi mcse'),('13_接受曲线',ce,'model GDP p meanNMB mcse'),('14_稳健性与收敛',conv,'model n F4_10 ratioMeans p1 p3 mcse1 nonpositiveQ floor dominant'),('15_参数相关',corr,'model metric input rho'),('16_相对基础配对差值',paired,'model metric mean lo median hi fractionAbove'),('17_全国概率',national,'model coverage metric mean lo median hi')]:
  save(f,pd.DataFrame(a,columns=cols.split()))
if __name__=='__main__':main()

