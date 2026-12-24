from psa import *
from validation import validation
def funnel(d):
 E,_,screen,m=pool(d)
 B=pool(d,population='biopsy')[0]
 X=weights*pop[0,:,None]
 rows=[]
 for j,name in enumerate(['8至不足10','10至不足12']):
  n=X[:,j].sum()
  f2,f3=n*m[0,j,1:3]
  rows.append([name,n,f2,f3,f2*75/105,f3*32/40,f2*75/105+f3*32/40])
 rows.append(['总计',*np.array([r[1:] for r in rows]).sum(0)])
 assert np.allclose(rows[-1][1:], [screen[0],*B.sum(1)[0],*E.sum(1)[0],E.sum()])
 save('01_人群推算',pd.DataFrame(rows,columns='kPa candidates F2 F3 MASH_F2 MASH_F3 treatedEligible'.split()))
 save('01b_年龄分布',pd.DataFrame(dict(age=age,adults=pop[0],lowLSM=X[:,0],highLSM=X[:,1],F2=B[0,:,0],F3=B[0,:,1],MASH_F2=E[0,:,0],MASH_F3=E[0,:,1])))
def main():
 d=draw(0);funnel(d)
 options={**scenes,'美国糖尿病':dict(mode='diabetes'),'恒定中断':dict(mode='exp'),'连续用药':dict(mode='continuous'),'次年中断20%':dict(mode='later'),'无新增':dict(flow='closed'),'活检未限MASH':dict(population='biopsy'),'疗效五成':dict(scale=.5),'七成效用同步':dict(scale=.7,ug=.7),'取消回退增量':dict(reg=0),'无纤维化疗效':dict(scale=0,ug=0),'II期差额':dict(trial='phase2'),'回退比值':dict(trial='ratio'),'移除直接保护加衰减':dict(borrow=0,duration='fade')}
 x=pd.DataFrame({name:calc(d,**kw).iloc[0] for name,kw in options.items()}).T
 x.index.name='model'
 save('02_主次分析',x.reset_index())
 r=x.loc[base]
 y=calc(d,annual=True)[0];rows=[];nat=[]
 for conf in [None,.10,.25,.50]:
  u=r.qualified if conf is None else conf
  for cov in [.10,.25,.50]:
   z=y*(u/r.qualified)*(cov/.25)
   flag='文献推算' if conf is None else '固定资格率'
   nat.append([flag,u,cov,r.screen*u,z[:5,5].sum(),z[:,5].sum(),z[:,0].sum(),z[:,1].sum(),z[:5,2].sum()/1e8,z[:5,3].sum()/1e8])
   rows.extend([[flag,u,cov,2026+i,*v] for i,v in enumerate(z)])
 save('03_逐年',pd.DataFrame(rows,columns='source confirmation target year F4 LRE net drug exposure starts'.split()))
 save('04_资格与覆盖',pd.DataFrame(nat,columns='source confirmation target stock starts5 starts F4_2040 LRE_2040 netYi drugYi'.split()))
 grid=[]
 for prot,eff,utility,low in product([1,0],[1,.85,.7,.5],[1,0],[1,.25]):
  v=calc(d,borrow=prot,scale=eff,ug=utility,low=low).iloc[0]
  grid.append([prot,eff,utility,low,*v[['stock','F4_10','LRE_10','qaly','cost','ICER','NMB','F4_2040','budget_bn']]])
 save('06_联合四因素',pd.DataFrame(grid,columns='F3protection retained utility F3weight stock F4_10 LRE_10 qaly cost ICER NMB F4_2040 budget_bn'.split()))
 ext=validation(d,'原活检迁移')+validation(d,'三年约束',four=.347606416502)+validation(draw(N),'迁移PSA')
 a=pd.DataFrame(ext,columns='model group years endpoint pred_pct lo hi Chen_pct ratio pOver'.split())
 a.loc[a.model!='迁移PSA',['lo','hi','pOver']]=np.nan
 save('07_外部核查',a)
 print(x[['F4_10','LRE_10','ICER','F4_2040','budget_bn']].round(2).to_string())
if __name__=='__main__':main()

