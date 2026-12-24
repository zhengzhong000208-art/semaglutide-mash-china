from psa import *
def paths(d,lo=1,frac=None):
 E,_,s,_=pool(d,low=lo)
 eligible=E.sum((1,2))
 diaP=d['dia_lsm']*.8018595797413647
 return {'普通成人':(s/adult,eligible/adult),'CHESS糖尿病':(diaP,diaP*eligible/s),**rates(d,frac,low=lo)}
def main():
 d=draw(0);p=draw(N)
 r=calc(d).iloc[0];x=dataset(base)
 yld=[];prices=[];curves=[];table=[];qs=[];national=[]
 channels=['普通成人','CHESS糖尿病','医院','基层','肥胖','非肥胖','合并']
 for frac in [0,2/3,1]:
  for lab,(s,y) in paths(d,frac=frac).items():
   if lab in channels[:2] and frac!=2/3:continue
   yld.append([lab,frac if lab not in channels[:2] else None,s.item(),y.item(),(y/s).item(),1/s.item(),1/y.item()])
 save('20_各渠道资格率',pd.DataFrame(yld,columns='path frac12 positive eligible qualified testsCandidate testsEligible'.split()))
 rng=np.random.default_rng(316)
 def tri(a,m,b):return rng.triangular(a,m,b,N)
 proc=[tri(.9,.97,1),tri(.33,.75,1),tri(.5,.75,1),tri(130,260,390),tri(0,500,1000)]
 save('21_流程输入',pd.DataFrame(np.stack(proc,1),columns='valid assess start fee confirmation'.split()))
 cases={'仅检查':(1,1,1,260,0),'逐级流失':(.95,.75,.75,260,500),'低评估率':(1,55/165,.75,260,500),'低价':(1,1,1,130,0),'高价':(1,1,1,390,0),'确认1000':(1,1,.75,260,1000)}
 central=paths(d)
 arr=paths(p);lowarr=paths(p,.25)
 for qual in [0,.1,.25,.5]:
  mult=qual/r.qualified if qual else 1
  mul=qual/x.qualified.values if qual else np.ones(N)
  for k in ['stock','starts5','F4_2040','budget_bn','LRE_2040']:
   v=x[k].values*mul
   national.append([qual or '文献',k,r[k]*mult,v.mean(),*np.quantile(v,[.025,.5,.975])])
  for lab,(s,y) in central.items():
   s=s.item();y=y.item()*mult
   assert y<=s
   for f in [0,.1,.25,.5,1]:
    for plan,(v,c,u,pr,fee) in cases.items():
     starts=r.starts5*mult;need=starts*f
     scans=need/(v*y*c*u)
     exams=scans*v*s*c
     assert np.isclose(exams*y/s*u,need)
     unit=(pr/v+s*c*fee)/(y*c*u)
     add=need*unit/1e8;net=r.budget_bn*10*mult
     prices.append([qual or '文献',lab,f,plan,v,c,u,pr,fee,starts,need,scans,exams,scans*pr/1e8,exams*fee/1e8,add,net,net+add,(r.cost+unit*f)/r.qaly,r.NMB/unit])
  for scene in ([base,'F3无直接保护','七成疗效','无额外效用',joint,'低F3','低F3联合保守','疗效衰减','中国持续性','无保护与七成'] if not qual else [base]):
   z=x if scene==base else dataset(scene)
   a=z.starts5.values*mul;tx=z.budget_bn.values*10*mul;nb=z.NMB.values
   net3=nb+2*gdp*z.qaly.values
   for lab,(s,y) in (lowarr if '低F3' in scene else arr).items():
    if lab not in channels:continue
    y=y*mul
    assert (y<=s).all()
    for plan,(v,c,u,pr,fee) in [('仅检查',cases['仅检查']),('逐级流失',cases['逐级流失']),('流程压力',proc)]:
     cost=(pr/v+s*c*fee)/(y*c*u)
     for j in (range(101) if scene==base else [0,10,25,50,100]):
      f=j/100;charge=f*cost
      p1=np.mean(nb>charge);p3=np.mean(net3>charge)
      if scene==base:curves.append([qual or '文献',lab,plan,f,p1,p3,np.mean(nb-charge)])
      if j in (0,10,25,50,100):
       total=tx+charge*a/1e8
       table.append([scene,qual or '文献',lab,plan,f,*np.quantile(total,[.025,.5,.975]),np.mean(z.cost.values+charge)/z.qaly.mean(),p1,p3,np.mean(nb-charge),np.median(a*f/(y*v*c*u))])
     if scene==base and not qual:
      qs.append([lab,plan,*np.quantile(1/y,[.025,.5,.975]),*np.quantile(nb/cost,[.025,.5,.975]),np.mean(nb>=cost)])
 for fn,rows,cols in [('22_筛查成本',prices,'qual path share policy valid assess start fee confirmation starts5 newStarts scans exams scanYi examYi addYi netYi totalYi ICER threshold'),('23_联合项目概率',table,'model qual path policy share loYi medianYi hiYi ratioMeans p1 p3 meanNMB medianScans'),('24_筛查曲线',curves,'qual path policy share p1 p3 meanNMB'),('25_筛查临界比例',qs,'path policy testsLo testsMed testsHi thresholdLo thresholdMed thresholdHi probAll'),('26_固定资格率区间',national,'qual metric point mean lo median hi')]:
  save(fn,pd.DataFrame(rows,columns=cols.split()))
if __name__=='__main__':main()

