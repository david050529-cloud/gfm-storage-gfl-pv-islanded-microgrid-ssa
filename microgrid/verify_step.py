"""可选的时域验证入口。只在显式运行本文件时积分，分析脚本不调用此文件。"""
from pathlib import Path
import argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
from model import (CASES,F0,PL,QL,W,B,E,UB,IB,SB,KI_PLL,KP_PLL,
                   equilibrium,rhs)

def signals(x):
    s,a,gd,gq,vd,vq,ld,lq,delta,xi,pd,pq=x
    g,v,l=gd+1j*gq,vd+1j*vq,ld+1j*lq
    i=(pd+1j*pq)*np.exp(1j*delta)
    dv=W/B*(g+i-l)-1j*W*(1+s)*v
    f=F0*(1+s)+np.imag(dv/v)/(2*np.pi)
    err=(v*np.exp(-1j*delta)).imag/abs(v)
    fpll=F0+(KP_PLL*err+xi)/(2*np.pi)
    return np.array([f,F0*(1+s),fpll,UB*abs(v),IB*abs(g),IB*abs(i),
                     SB*E*gd,SB*(v*i.conjugate()).real,SB*(v*l.conjugate()).real,
                     SB*(v*l.conjugate()).imag,err])

def phase_values(t,x):
    _,_,gd,gq,vd,vq,ld,lq,delta,_,pd,pq=x
    # 仅用于阶跃前的额定频率稳态
    rot=np.exp(1j*(W*t[:,None]+np.array([0,-2*np.pi/3,2*np.pi/3])))
    vals=[UB/np.sqrt(3)*(vd+1j*vq),IB*(gd+1j*gq),
          IB*(pd+1j*pq)*np.exp(1j*delta),IB*(ld+1j*lq)]
    return np.column_stack([t]+[np.sqrt(2)*(rot*z).real for z in vals])

def trial(case,step,dt):
    p,d=CASES[case]
    x0=equilibrium(p)
    # 精确平衡点在扰动前保持不变。以 t=1 s 为负荷指令变化时刻。
    pre=np.linspace(0,1,round(1/dt)+1)[:-1]
    post=np.linspace(1,9,round(8/dt)+1)
    sol=solve_ivp(lambda t,y:rhs(y,p,d,PL+step),(1.,9.),x0,method='Radau',
                   rtol=1e-9,atol=1e-11,max_step=dt,t_eval=post)
    if not sol.success:
        raise RuntimeError(sol.message)
    t=np.r_[pre,post]
    x=np.column_stack((np.repeat(x0[:,None],len(pre),axis=1),sol.y))
    y=signals(x)
    if y[4:6].max()>IB or y[3].min()<.95*UB or y[3].max()>1.05*UB:
        raise ValueError('超出预定线性工作范围，应减小扰动并复核限幅。')
    return t,y

def fit(t,f):
    mask=(t>=1.25)&(t<=5)
    tt=t[mask][::20]-1
    yy=f[mask][::20]-F0
    def func(t,a,b,sigma,omega,k):
        return np.exp(sigma*t)*(a*np.cos(omega*t)+b*np.sin(omega*t))+k
    z,_=curve_fit(func,tt,yy,p0=[0,-.03,-1.5,3.7,0],
                  bounds=([-1,-1,-20,.1,-1],[1,1,0,20,1]),max_nfev=5000)
    a,b,s,w,k=z
    return s,w/(2*np.pi),-s/np.hypot(s,w),np.sqrt(np.mean((yy-func(tt,*z))**2))

def main():
    import matplotlib.pyplot as plt
    parser=argparse.ArgumentParser()
    parser.add_argument('--half-step', action='store_true',help='负荷增量减半')
    parser.add_argument('--fine', action='store_true',help='时间步长减半')
    args=parser.parse_args()
    step=.004 if args.half_step else .008
    dt=.000025 if args.fine else .00005
    out=Path(__file__).resolve().parent/('wave_'+str(round(100000*step))+'W_'+str(round(dt*1e6))+'us')
    out.mkdir(exist_ok=True)
    ts=np.arange(0,.2,dt)
    steady,panels=plt.subplots(3,1,figsize=(9,6),sharex=True,layout='constrained')
    for ax,case in zip(panels,['L','M','H']):
        p,d=CASES[case]
        data=phase_values(ts,equilibrium(p))
        np.savetxt(out/f'steady_{case}.csv',data,delimiter=',',comments='',
            header='t_s,va_V,vb_V,vc_V,iga_A,igb_A,igc_A,ipa_A,ipb_A,ipc_A,ila_A,ilb_A,ilc_A')
        ax.plot(ts,data[:,1:4],linewidth=.8)
        ax.set_ylabel(case+'  (V)')
    panels[-1].set_xlabel('Time (s)')
    steady.savefig(out/'steady.png',dpi=180)
    fig,axs=plt.subplots(2,1,figsize=(9,6),layout='constrained')
    fits=[]
    for case in ['M-','M','M+']:
        t,y=trial(case,step,dt)
        np.savetxt(out/f'step_{case}.csv',np.column_stack((t,y.T)),delimiter=',',comments='',
            header='t_s,PCC_Hz,GFM_Hz,PLL_Hz,U_LL_V,Ig_A,Ipv_A,Pemf_kW,Ppv_kW,Pload_kW,Qload_kvar,PLL_error')
        estimate=fit(t,y[0])
        print(case,'sigma, f_Hz, zeta, RMSE_Hz:',estimate)
        fits.append([case,*estimate])
        for ax,(lo,hi) in zip(axs,[(.995,1.10),(1.2,7)]):
            idx=(t>=lo)&(t<=hi)
            ax.plot(t[idx],1000*(y[0,idx]-F0),label=case,linewidth=1)
            ax.set_ylabel('PCC frequency deviation (mHz)')
            ax.set_xlabel('Time (s)')
            ax.legend()
    fig.savefig(out/'step.png',dpi=180)
    np.savetxt(out/'fit.csv',np.array(fits,dtype=object),fmt='%s',delimiter=',',
               header='case,sigma_per_s,f_Hz,zeta,RMSE_Hz',comments='')

if __name__=='__main__':
    main()
