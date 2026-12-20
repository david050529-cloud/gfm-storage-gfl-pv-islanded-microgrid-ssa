"""Compare nonlinear step response and the full linearized solution.
Compress time series without rounding. Run after the three verify_step jobs.
"""
from pathlib import Path
import numpy as np
import csv
from analyze import save
from scipy.optimize import curve_fit
root=Path(__file__).resolve().parents[1]
tab=root/'tables'
tab.mkdir(exist_ok=True)
cases=['M','H','M-']
names=['800W_50us','400W_50us','800W_25us']
def read(tag,case):
    path=root/'python'/('wave_'+tag)/('step_'+case+'.csv')
    dest=tab/(tag+'_'+case+'.npz')
    if path.exists():
        y=np.loadtxt(path,delimiter=',',skiprows=1)
        with path.open() as f:cols=f.readline().strip().split(',')
        np.savez_compressed(dest,data=y,columns=cols)
        assert np.array_equal(y,np.load(dest)['data'])
    else:
        y=np.load(dest)['data']
    return y
def fit(t,y,lo=1.25):
    # 1 ms common sampling for both output grids. No stability constraint on sigma.
    k=np.arange(round(lo/t[1]),round(5/t[1])+1,round(.001/t[1]))
    a=t[k]-1
    def curve(u,x,y,s,w,c):
        return np.exp(s*u)*(x*np.cos(w*u)+y*np.sin(w*u))+c
    b,_=curve_fit(curve,a,y[k],p0=[0,-0.03,-1.5,3.7,0],maxfev=5000,xtol=1e-12)
    s,w=b[2:4]
    return s,w/(2*np.pi),-s/np.hypot(s,w),np.sqrt(np.mean((y[k]-curve(a,*b))**2))
def linear(case,t):
    mat=np.load(root/'python'/'results'/f'matrix_{case}.npz')
    A,B,C=mat['A'],mat['B_input'],mat['C_Hz']
    z,V=np.linalg.eig(A)
    j=np.argmax(z.real)
    assert np.max(z.real)<0
    c=(C@V).ravel()*np.linalg.solve(V,B).ravel()/z*.008
    y=sum(a*np.expm1(np.maximum(t-1,0)*v) for a,v in zip(c,z))
    assert max(abs(y.imag))<1e-8
    return y.real,z[j]
summ=[];checks=[];fitted=[];curves=[]
for case in cases:
    arr,small,fine=(read(tag,case) for tag in names)
    t=arr[:,0]
    assert np.array_equal(t,small[:,0]) and np.allclose(t,fine[::2,0])
    assert len(t)==180001 and np.all(np.isfinite(arr)) and np.all(np.isfinite(small)) and np.all(np.isfinite(fine))
    for label,a in zip(names,[arr,small,fine]):
        s,f,d,r=fit(a[:,0],a[:,1]-50)
        fitted.append(dict(case=case,trial=label,sigma=s,f_Hz=f,zeta=d,rmse_Hz=r))
    freq=arr[:,1]-50
    yy,l=linear(case,t)
    s,f,d,r=fit(t,freq)
    f0=abs(l.imag)/(2*np.pi); z0=-l.real/abs(l)
    late=t>=1.20
    err=np.abs(yy-freq)
    summ.append(dict(case=case,linear_Hz=f0,fit_Hz=f,f_error_pct=100*abs(f/f0-1),
        linear_zeta=z0,fit_zeta=d,abs_zeta_err=abs(d-z0),linear_sigma=l.real,fit_sigma=s,
        tau_s=-1/s,RMSE_Hz=r,full_max_err_mHz=1e3*max(err),late_max_err_mHz=1e3*max(err[late]),
        min_late_Hz=50+min(freq[late]),min_total_Hz=arr[:,1].min(),max_total_Hz=arr[:,1].max(),
        final_P_kW=arr[-1,9],final_Hz=arr[-1,1],Umin_V=min(arr[:,4]),Umax_V=max(arr[:,4]),
        max_source_current_A=np.max(arr[:,5:7])))
    assert abs(f/f0-1)<.05 and abs(d-z0)<.03
    norm=100/max(abs(freq))
    checks.append(dict(case=case,grid_max_mHz=1e3*max(abs(freq-(fine[::2,1]-50))),
        grid_error_pct=norm*max(abs(freq-(fine[::2,1]-50))),
        half_max_mHz=1e3*max(abs(freq-2*(small[:,1]-50))),
        half_error_pct=norm*max(abs(freq-2*(small[:,1]-50))),
        alt_window_zeta=fit(t,freq,1.35)[2],late_peak_mHz=1000*max(abs(freq[late]))))
    curves.extend([freq,yy])
    print(case,summ[-1],checks[-1],flush=True)
save(tab/'validation.csv',summ)
save(tab/'robustness.csv',checks)
save(tab/'fit_all.csv',fitted)
ix=(t>=.995)&((t<=1.15)|(np.arange(len(t))%20==0))
np.savetxt(tab/'response_mHz.csv',np.c_[t[ix],np.array(curves).T[ix]*1000],fmt='%.11g',delimiter=',',
           header='t_s,M,M_linear,H,H_linear,M-,M-_linear',comments='')
print('difference M vs H, late (mHz)',max(abs(curves[0][late]-curves[2][late]))*1000)
