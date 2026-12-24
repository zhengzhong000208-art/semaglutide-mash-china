from engine35a import *
from scipy.interpolate import PchipInterpolator
d=draw(0)
rows=[];tests=[]
fee=pd.read_csv(here/'22_筛查成本.csv')
for borrow in (1,0):
 grid=np.linspace(0,1,21)
 raw=[calc(d,borrow=borrow,scale=f).iloc[0] for f in grid]
 for gain in (1,0):
  util=np.array([r.qaly-(1-gain)*.03*r.yearsPV for r in raw])
  assert np.isclose(util[-1],calc(d,borrow=borrow,ug=gain).qaly.iloc[0])
  nmb=gdp*util-np.array([r.cost for r in raw])
  assert (np.diff(nmb)>0).all()
  fn=PchipInterpolator(grid,nmb)
  for k,f in enumerate(grid):rows.append([borrow,gain,f,raw[k].F4_10,raw[k].cost,util[k],nmb[k]])
  for path in ['普通成人','医院','基层','肥胖']:
   for plan in ['仅检查','逐级流失']:
    v=fee[(fee.qual=='文献')&(fee.path==path)&(fee.share==1)&(fee.policy==plan)].iloc[0]
    for share in [0,.25,1]:
     charge=v.addYi*1e8/v.starts5*share
     threshold=brentq(lambda f:fn(f)-charge,0,1) if nmb[0]<=charge<=nmb[-1] else np.nan
     tests.append([borrow,gain,path,plan,share,charge,threshold,nmb[-1]-charge])
save('27_疗效网格',pd.DataFrame(rows,columns='F3protection utility retained F4_10 cost qaly NMB'.split()))
save('28_经济性临界',pd.DataFrame(tests,columns='F3protection utility path policy share perStart retainedMin NMBfull'.split()))

