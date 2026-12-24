from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np,pandas as pd
from scipy.interpolate import PchipInterpolator
from engine35a import here as root, inputs
def read(n):return pd.read_csv(next(root.glob(str(n)+'*csv')))
blue='#14496C';rust='#B55022';gray='#545B60'
mpl.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#69747B','text.color':'#192A35','pdf.fonttype':42})
def save(n):
 for ext in ['png','pdf']:plt.savefig(root/('Fig'+str(n)+'.'+ext),dpi=370,bbox_inches='tight',pad_inches=.1)
 plt.close()
fig,a=plt.subplots(figsize=(10,5.55));fig.subplots_adjust(0,0,1,1)
a.axis('off');a.set(xlim=(0,12.7),ylim=(0,7))
def txt(x,y,s,size=10,b=False):
 a.text(x,y,s,size=size,weight='bold' if b else 'normal',ha='center',va='center',color='black',linespacing=1.28)
def box(x,y,w,h,s='',dash=False):
 a.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0.015,rounding_size=.07',ec='black',fc='white',ls='--' if dash else '-',lw=1))
 if s:txt(x,y,s,10,True)
def arrow(x,y,u,v,both=False):
 a.annotate('',(u,v),(x,y),arrowprops=dict(arrowstyle='<->' if both else '->',color='black',lw=1.1,shrinkA=1,shrinkB=1))
txt(6.35,6.75,'Model entry: adults with non-cirrhotic MASH and F2 or F3 fibrosis',12,True)
txt(6.35,6.31,'Once-weekly semaglutide 2.4 mg plus standard care versus standard care alone',10.5)
a.plot([4.14,4.14,5.86,5.86],[5.57,5.9,5.9,5.57],c='k',lw=1)
for i,x in enumerate([.7,2.42,4.14,5.86]):
 box(x,5.03,1.03,.86,'F'+str(i))
 if i:arrow(x-1.19,5.03,x-.53,5.03,True)
box(8.25,5.03,2.16,.86,'Compensated\ncirrhosis (F4)')
box(11.18,5.03,2.18,.86,'Decompensated\ncirrhosis')
box(8.25,3.21,2.16,.89,'Hepatocellular\ncarcinoma')
box(11.18,3.21,2.18,.89,'Liver-related\ndeath')
arrow(6.39,5.03,7.15,5.03);arrow(9.35,5.03,10.07,5.03)
arrow(8.25,4.58,8.25,3.68);arrow(11.18,4.58,11.18,3.68);arrow(9.35,3.21,10.07,3.21)
arrow(5.86,4.58,7.14,3.51);arrow(10.48,4.58,9.35,3.54)
a.plot([8.25,8.25,12.54,12.54],[5.48,5.88,5.88,3.21],c='black',lw=1);arrow(12.54,3.21,12.29,3.21)
box(3.16,3.02,6.04,2.21,dash=True)
txt(3.16,3.8,'Semaglutide during treatment',11,True)
txt(3.16,2.91,'Increases regression from F3 to F2 and F2 to F1\nReduces progression from F2 to F3 and F3 to F4\nNo direct effect on progression from F0 or F1',10)
txt(9.52,2.14,'Background mortality applies to all living states.',10)
box(3.16,.86,6.04,1.42);box(9.49,.86,6.06,1.42)
txt(3.16,1.26,'After discontinuation',10.5,True);txt(3.16,.69,'Patients retain their current fibrosis stage and\nresume untreated transition rates.',10)
txt(9.49,1.26,'Costs and health outcomes',10.5,True);txt(9.49,.69,'Drug, monitoring and disease management costs\nLiver events, survival and quality-adjusted life-years',10)
save(1)
def pair(h=4.25):
 fig,ax=plt.subplots(1,2,figsize=(10,h));fig.subplots_adjust(wspace=.31,bottom=.17,top=.86)
 return fig,*ax
def panel(a,title,x,y):
 a.set_title(title,loc='left',size=12,pad=12,weight='bold');a.set(xlabel=x,ylabel=y)
 a.grid(axis='y',color='#e3e7e9',lw=.7);a.set_axisbelow(True);a.tick_params(length=3)
def years(a):
 a.set(xlim=(0,45),xticks=[0,10,15,20,30,40,45])
fig,a,b=pair()
x=pd.read_csv(root/'clinical_curves.csv')
for ax,title in [(a,'a   Treatment persistence'),(b,'b   Base case')]:
 panel(ax,title,'Years since initiation','Fewer cirrhosis cases per 1,000');years(ax)
for mode,col,ls,l in [('continuous',gray,'--','No discontinuation'),('fit',blue,'-','Base case'),('china',rust,'-.','Chinese diabetes care')]:
 z=x[x['mode']==mode];a.plot(z.year,z.F4,color=col,ls=ls,lw=2,label=l)
a.set_ylim(0,410);a.legend(loc='center right',bbox_to_anchor=(1,.46),fontsize=9,frameon=False)
v=x[x['mode']=='fit'].F4.values;b.axvspan(15,45,facecolor='#f1f2f3',zorder=-1)
b.plot(range(46),v,c=blue,lw=2.4);b.set(ylim=(0,41))
for i,off in [(15,(-31,12)),(20,(10,4)),(45,(-65,-18))]:
 b.scatter(i,v[i],s=24,color=blue,zorder=4);b.annotate(f'Y{i}: {v[i]:.2f}',(i,v[i]),xytext=off,textcoords='offset points',size=9.5,color=blue)
save(2)
fig,a,b=pair(4.4)
panel(a,'a   Retained histological effect','Histological effect retained (%)','ICER (thousand CNY per QALY)')
panel(b,'b   Cost-effectiveness acceptability','Threshold (multiples of GDP per capita)','Probability of cost effectiveness (%)')
a.axhline(99.66545,color=gray,ls=':',lw=1.3)
for j,col,ls,l,off in [(1,blue,'-','Base case',(-41,-21)),(0,rust,'--','No additional utility',(6,13))]:
 z=read(27).query('F3protection==1 and utility==@j and retained>=0.30')
 u=np.linspace(.3,1,281)
 a.plot(u*100,PchipInterpolator(z.retained,z.cost/z.qaly/1000)(u),c=col,lw=2,ls=ls,label=l)
 val=read(28).query('F3protection==1 and utility==@j and share==0').retainedMin.iloc[0]*100
 a.scatter(val,99.66545,color=col,s=26,zorder=3)
 a.annotate(f'{val:.1f}%',(val,99.66545),xytext=off,textcoords='offset points',color=col,weight='bold',size=10)
a.set(xlim=(30,100),ylim=(0,400));a.legend(frameon=False,fontsize=9)
for n,col,ls,l in [('基础',blue,'-','Base case'),('无额外效用',rust,'--','No additional utility'),('F3无直接保护',gray,'-.','No direct F3 effect')]:
 z=read(13).query('model==@n');assert len(z);b.plot(z.GDP,z.p*100,label=l,c=col,ls=ls,lw=2)
b.axvline(1,color=gray,lw=1,ls=':');b.set(xlim=(0,3),ylim=(0,105));b.legend(frameon=False,fontsize=9,loc='lower right')
save(3)
fig,axs=plt.subplots(2,2,figsize=(10,8));fig.subplots_adjust(wspace=.33,hspace=.62)
a,b,c,d=axs.ravel()
for ax,v,title,y in [(a,'F4','a   Cirrhosis','Fewer cirrhosis cases per 1,000'),(b,'LRE','b   First liver events','Fewer first events per 1,000')]:
 panel(ax,title,'Years since initiation',y);years(ax)
 for j,col,ls,l in [(1,blue,'-','Base case'),(0,rust,'--','No direct F3 effect')]:
  z=read(31).query('borrow==@j and year<=45')
  ax.plot([0,*z.year],[0,*z[v+'_avoided']],label=l,c=col,ls=ls,lw=2)
 ax.set_ylim(bottom=0);ax.legend(loc='lower right',frameon=False,fontsize=9)
panel(c,'c   Initiation at age 55','Years since initiation','Fewer cirrhosis cases per 1,000');years(c)
z=pd.read_csv(inputs/'age55_plot_inputs.csv');c.plot([0,*z.year],[0,*z.fewer],c=blue,lw=2);c.set(ylim=(0,42))
for i,off in [(15,(-30,10)),(20,(11,3)),(45,(-65,-18))]:
 val=z.fewer[i-1];c.scatter(i,val,s=16,color=blue);c.annotate(f'Y{i}: {val:.2f}',(i,val),xytext=off,textcoords='offset points',size=9)
panel(d,'d   Persistence assumptions','Years since initiation','Persistence (%)')
z=pd.read_csv(root/'curves.csv')
for mode,l,col,ls in [('fit::','Base case',blue,'-'),('fit:0.2:','20% discontinuation from year 2',gray,'--'),('fit:0.1:','10% discontinuation from year 2','#00786e',':'),('china::','Chinese diabetes care',rust,'-.')]:
 v=z[z['mode']==mode];d.plot(v.year,v.fraction*100,color=col,label=l,ls=ls,lw=2)
d.set(xlim=(0,10),ylim=(0,104));d.legend(frameon=False,fontsize=8.5);save('S3')



navy=blue
green="#00786e"
fig,ax=plt.subplots(1,2,figsize=(9.4,3.8));fig.subplots_adjust(wspace=.33,bottom=.24)
panel(ax[0],'a   Five-year net expenditure','Screening pathway','Billion CNY')
fee=read('22_')
paths=['普通成人','基层','肥胖']
fees=[fee.query("qual=='文献' and policy=='仅检查' and share==0.25 and path==@k").iloc[0] for k in paths]
baseline=fees[0].netYi/10
added=np.array([0]+[r.addYi/10 for r in fees])
ax[0].bar(range(4),[baseline]*4,color=blue,label='Net treatment cost')
ax[0].bar(range(4),added,bottom=baseline,color=green,label='Examinations')
ax[0].set(xticks=range(4),xticklabels=['None','General\nadults','Primary\ncare T2D','T2D and\nobesity'],ylim=(0,55))
for i,v in enumerate(baseline+added):ax[0].text(i,v+.8,f'{v:.2f}',ha='center',size=9)
ax[0].legend(ncol=2,fontsize=8,frameon=False)
panel(ax[1],'b   Lifetime cost effectiveness','Initiators requiring new screening (%)','Probability (%)')
for k,l,c,ls in [('普通成人','General adults',blue,'-'),('基层','Primary care T2D',green,'--'),('肥胖','T2D and obesity',rust,':')]:
 z=read('24_').query("qual=='文献' and policy=='仅检查' and path==@k")
 ax[1].plot(z.share*100,z.p1*100,color=c,label=l,lw=2.3,ls=ls)
ax[1].axvline(25,color='grey',ls=':');ax[1].set(xlim=(0,100),ylim=(0,104),xticks=[0,25,50,75,100]);ax[1].legend(frameon=False,fontsize=8,loc='center right',bbox_to_anchor=(1.01,.32));save(4)

# Supplementary Figure S1: sampling limits and structural scenarios.
fig,axes=plt.subplots(3,1,figsize=(7.8,9.6))
fig.subplots_adjust(left=.32,right=.94,top=.94,bottom=.07,hspace=.76)
central=read('02_').set_index('model')
one_way=pd.read_csv(inputs/'one_way_plot_inputs.csv')
for ax,field,key,k,title,unit in [
    (axes[0],'NMB','NMB',1000,'a   Incremental net benefit','Thousand CNY per initiator'),
    (axes[1],'stock','stock',1e6,'b   Eligible population','Millions of adults'),
]:
    mid=central.loc['基础',key]/k
    limits=one_way.groupby('label')[field].agg(['min','max'])/k
    limits['range']=limits['max']-limits['min']
    limits=limits[limits['range']>0.01/k].nlargest(8,'range').sort_values('range')
    panel(ax,title,unit,'')
    ax.barh(limits.index,limits['max']-mid,left=mid,color=green)
    ax.barh(limits.index,limits['min']-mid,left=mid,color=rust)
    ax.axvline(mid,color=blue,lw=1)
    ax.set_xlim(limits['min'].min()-limits['range'].max()*.07,limits['max'].max()+limits['range'].max()*.07)
ax=axes[2]
mid=central.loc['基础','stock']/1e6
fixed=read('04_').query("source=='固定资格率' and target==.25")
scenarios=[(f'Fixed eligibility at {r.confirmation:.0%}',r.stock/1e6) for r in fixed.itertuples()]
scenarios.append(('Lower F3 probability',central.loc['低F3','stock']/1e6))
scenarios.sort(key=lambda s: abs(s[1]-mid))
panel(ax,'c   Alternative population assumptions','Millions of adults','')
ax.axvline(mid,color=blue,ls=':',label=f'Base case: {mid:.2f} million')
ax.set(xlim=(0,15),ylim=(-.55,len(scenarios)-.45),yticks=range(len(scenarios)),yticklabels=[n for n,_ in scenarios])
for i,(_,v) in enumerate(scenarios):
    ax.scatter(v,i,c=rust,s=25)
    ax.annotate(f'{v:.2f}',(v,i),xytext=(6,0),textcoords='offset points',va='center')
ax.legend(loc='upper center',bbox_to_anchor=(.71,1.05),frameon=False,fontsize=8.5)
save('S1')

draws=read('11_基础')
fig,ax=plt.subplots(figsize=(7.5,4.4))
panel(ax,'','Incremental QALYs','Incremental cost (thousand CNY)')
ax.scatter(draws.qaly,draws.cost/1000,s=4,c=blue,alpha=.14,rasterized=True)
ax.axhline(0,color=blue,lw=.9)
from engine35a import gdp
x=np.array([-.02,.21])
ax.plot(x,x*gdp/1000,ls='--',color='black',label=f'CNY {gdp:,.0f} per QALY')
ax.scatter(central.loc['基础','qaly'],central.loc['基础','cost']/1000,s=90,marker='D',c=rust,edgecolors='white',label='Central inputs')
ax.legend(frameon=False)
save('S2')
