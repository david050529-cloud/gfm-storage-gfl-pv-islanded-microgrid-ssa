"""Three unforced nonlinear runs. Reconstruct abc from integrated dq states."""
import numpy as np
from scipy.integrate import solve_ivp,cumulative_trapezoid
from pathlib import Path
from model import equilibrium,CASES,rhs,IB,UB,W
from verify_step import signals
from analyze import save

root=Path(__file__).resolve().parents[1]/'tables'
root.mkdir(exist_ok=True)
metrics=[]
for case in ['L','M','H']:
    p,d=CASES[case]
    t=np.linspace(0,2,40001)
    sol=solve_ivp(lambda t,y:rhs(y,p,d),[0,2],equilibrium(p),method='Radau',
                  t_eval=t,rtol=1e-9,atol=1e-11,max_step=50e-6)
    assert sol.success
    x=sol.y
    y=signals(x)
    s,a,gd,gq,vd,vq,ld,lq,delta,xi,pd,pq=x
    g,v,l=gd+1j*gq,vd+1j*vq,ld+1j*lq
    pv=(pd+1j*pq)*np.exp(1j*delta)
    theta=cumulative_trapezoid(W*(1+s),t,initial=0)
    ix=slice(-4001,-1)
    rot=np.exp(1j*(theta[ix,None]+[0,-2*np.pi/3,2*np.pi/3]))
    abc=np.hstack([np.sqrt(2)*(z[ix,None]*rot).real for z in [v*UB/np.sqrt(3),g*IB,pv*IB,l*IB]])
    err_p=np.max(abs(np.sum(abc[:,:3]*abc[:,9:],axis=1)-80000))
    err_f=np.max(abs(y[0]-50))
    assert err_p<1 and err_f<1e-4 and np.max(abs(y[8]-80))<1e-3
    np.savetxt(root/f'abc_{case}.csv',np.c_[t[ix],abc],delimiter=',',fmt='%.10g',comments='',
        header='t_s,va_V,vb_V,vc_V,iga_A,igb_A,igc_A,ipa_A,ipb_A,ipc_A,ila_A,ilb_A,ilc_A')
    np.savez_compressed(root/f'hold_{case}.npz',t=t,x=x,measurements=y)
    metrics.append(dict(case=case,max_f_dev_Hz=err_f,max_p_dev_W=err_p,max_PLL_error=max(abs(y[-1])),
                       Uab_rms_V=np.mean((abc[:,0]-abc[:,1])**2)**.5,
                       Ppv_mean_kW=y[7].mean(),load_Q_mean_kvar=y[9].mean()))
save(root/'hold.csv',metrics)
print(metrics)
