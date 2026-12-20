from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import csv
D=Path(__file__).resolve().parents[1]
T=D/'tables'; F=D/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','SimHei','DejaVu Sans'],
 'axes.unicode_minus':False,'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
 'axes.edgecolor':'#ACBCC9','axes.labelcolor':'#19334A','text.color':'#19334A',
 'xtick.color':'#36566D','ytick.color':'#36566D','axes.grid':True,'grid.alpha':.25,
 'axes.titleweight':'bold','axes.titlepad':8,'axes.formatter.useoffset':False})
blue,red,green='#166198','#C24F24','#008175'
def export(fig,name):
    fig.savefig(F/(name+'.png'),dpi=225,bbox_inches='tight',pad_inches=.06)
    plt.close(fig)
fig,axes=plt.subplots(2,3,figsize=(10.5,4.1),sharex=True,layout='constrained')
for k,c in enumerate('LMH'):
    a=np.loadtxt(T/f'abc_{c}.csv',delimiter=',',skiprows=1)[:801]
    t=1000*(a[:,0]-a[0,0])
    for row,cols in enumerate([[1,2,3],[4,7,10]]):
        ax=axes[row,k]
        for col,color,ls in zip(cols,[blue,red,green],['-','--',':']):
            ax.plot(t,a[:,col],lw=1.7,c=color,ls=ls)
        ax.set_xlim(0,40)
        if not k:ax.set_ylabel(['相电压 / V','A 相电流 / A'][row])
        if row:ax.set_xlabel('时间 / ms')
    axes[0,k].set_title(c+'    '+['20%','50%','80%'][k])
export(fig,'steady')
z=np.genfromtxt(T/'share_scan.csv',delimiter=',',names=True,encoding='utf-8-sig')
fig,axes=plt.subplots(1,2,figsize=(10,2.75),layout='constrained')
for ax,name,label,color in zip(axes,['slow_zeta','pll_zeta'],['构网调频模态','锁相环模态'],[blue,green]):
    ax.plot(z['share_pct'],z[name],'o-',c=color,ms=4)
    ax.set(xlabel='光伏有功占比 / %',ylabel='阻尼比',xticks=range(20,81,10),title=label)
    ax.ticklabel_format(style='plain',axis='y')
axes[0].set_ylim(.374,.376)
export(fig,'scan')
fig,axes=plt.subplots(1,2,figsize=(10,2.95),layout='constrained')
for ax in axes:
    ax.axvline(0,color='#7d8895',lw=1)
    ax.set_xlabel('实部 / (1/s)'); ax.set_ylabel('虚部 / (rad/s)')
m=list(csv.DictReader((D/'python/results/modes.csv').open(encoding='utf-8-sig')))
for ax,cases in zip(axes,[['M'],['M-','M','M+']]):
    for case,color in zip(cases,[blue,red,green]):
        a=np.array([[float(x['sigma']),float(x['omega'])] for x in m if x['case']==case])
        ax.scatter(*a.T,c=color,s=38,marker='x',linewidths=2,label=case)
        if ax==axes[1]:
            j=np.argmax(a[:,0]); ax.annotate(case,(a[j,0],abs(a[j,1])),xytext=(0,8),textcoords='offset points',ha='center',color=color)
axes[0].set(title='M 工况全谱',xlim=(-530,40),ylim=(-6600,6600))
axes[1].set(title='改变虚拟阻尼后的慢模态',xlim=(-2.4,.15),ylim=(-5,5))
export(fig,'poles')
t,A,Al,H,Hl,B,Bl=np.loadtxt(T/'response_mHz.csv',delimiter=',',skiprows=1).T
fig,axes=plt.subplots(2,1,figsize=(10.3,4.9),layout='constrained')
for i,ax in enumerate(axes):
    for v,c,lab,l in [(A,blue,'M','-'),(H,green,'H','--'),(B,red,'M−',':')]:
        ax.plot(t,v,c=c,label=lab,ls=l,lw=1.6)
    ax.set(xlim=[(.999,1.022),(1.20,5.5)][i],ylabel='母线频差 / mHz',xlabel='时间 / s')
    ax.legend(ncol=3,loc='lower right',framealpha=.96)
    if i==1:
        ax.set_ylim(-22,9)
export(fig,'step')
fig,axes=plt.subplots(1,2,figsize=(10,2.75),layout='constrained')
ax=axes[0];ix=(t>=1.2)&(t<5.5)
ax.plot(t[ix],B[ix],c=red,lw=2,label='非线性积分')
ax.plot(t[ix][::125],Bl[ix][::125],color=blue,ls='',marker='o',ms=4,mfc='white',label='线性预测')
ax.set(xlabel='时间 / s',ylabel='频差 / mHz',title='M− 的慢段响应')
ax.legend(loc='lower right')
ax=axes[1];ix=(t>=1.2)&(t<4.5)
ax.plot(t[ix],(A[ix]-H[ix])*1000,c=green)
ax.set(xlabel='时间 / s',ylabel='频差之差 / μHz',title='M 与 H 的差值（M 减 H）')
export(fig,'check')
