"""按稳态基波相量解析重构三相正弦波，不进行时域积分。"""
import numpy as np
from pathlib import Path
from model import CASES,equilibrium,UB,SB,PL,QL
from verify_step import phase_values

def main():
    import matplotlib.pyplot as plt
    out=Path(__file__).resolve().parent/'results'
    out.mkdir(exist_ok=True)
    t=np.arange(2000)*1.e-4
    fig,axes=plt.subplots(1,3,figsize=(9,2.15),layout='constrained',sharey=True)
    for ax,case in zip(axes,['L','M','H']):
        p,d=CASES[case]
        data=phase_values(t,equilibrium(p))
        np.savetxt(out/f'phasors_{case}.csv',data,delimiter=',',fmt='%.9f',comments='',
            header='t_s,va_V,vb_V,vc_V,iga_A,igb_A,igc_A,ipa_A,ipb_A,ipc_A,ila_A,ilb_A,ilc_A')
        v=data[:,1:4]
        assert np.max(abs(v.sum(axis=1)))<1.e-8
        assert np.max(abs((v*data[:,10:]).sum(axis=1)-1000*SB*PL))<1.e-6
        assert np.max(abs((v*(data[:,4:7]+data[:,7:10])).sum(axis=1)-1000*SB*PL))<1.e-6
        # 相量基准为每一工况的构网电势，角度零点相同
        for j,label,color,ls in [(4,'GFM','#165684','-'),(7,'PV','#BC511E','--'),(10,'Load','#697982',':')]:
            ax.plot(t[:401]*1000,data[:401,j],ls,label=label,color=color,linewidth=1.65)
        ax.set_title(f'{case}    {100*p/PL:.0f}%',size=11)
        ax.set(xlabel='t (ms)',xlim=(0,40),ylim=(-185,185),xticks=[0,10,20,30,40],yticks=[-150,-75,0,75,150])
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y',alpha=.25)
    axes[0].set_ylabel('A-phase current (A)')
    fig.savefig(out/'steady_currents.png',dpi=245)

if __name__=='__main__':
    main()
