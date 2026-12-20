"""直接求解平衡点和小信号矩阵，不调用时域求解器。"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from model import (SB,UB,IB,R,X,B,E,PL,QL,CASES,STATES,unpack,
                   equilibrium,rhs,frequency,jac)

def save(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main():
    out=Path(__file__).resolve().parent/'results'
    out.mkdir(exist_ok=True)
    ops,modes,states=[],[],[]
    for case,(p,d) in CASES.items():
        x=equilibrium(p)
        s,a,g,v,l,delta,xi,i=unpack(x)
        pb=E*g.conjugate()
        ps=v*g.conjugate()
        pv=v*(i*np.exp(1j*delta)).conjugate()
        loss=(R+1j*X)*abs(g)**2
        qc=B*abs(v)**2
        err=pb+pv+1j*qc-loss-PL-1j*QL
        fun=lambda y:rhs(y,p,d)
        res=max(abs(fun(x)))
        assert res<1e-8 and abs(err)<1e-10 and abs(pv-p)<1e-10
        assert .95<abs(v)<1.05 and max(abs(i),abs(g),abs(pb),abs(pv))<1
        A=jac(fun,x)
        b=jac(lambda u:rhs(x,p,d,u[0]),np.array([PL]))
        c=jac(lambda y:np.array([frequency(y,fun(y))]),x)
        lam,V=np.linalg.eig(A)
        inv=np.linalg.inv(V)
        lam2=np.linalg.eigvals(jac(fun,x,5e-6))
        dist=abs(lam[:,None]-lam2)
        dr=dist[linear_sum_assignment(dist)].max()
        assert dr<1e-4
        np.savez(out/f'matrix_{case}.npz',A=A,B_input=b,C_Hz=c,x=x,states=STATES,eigenvalues=lam)
        ops.append(dict(case=case,D=d,share_pct=100*p/PL,PV_kW=SB*pv.real,
            GFM_PCC_kW=SB*ps.real,GFM_PCC_kvar=SB*ps.imag,GFM_emf_kW=SB*pb.real,
            GFM_emf_kvar=SB*pb.imag,loss_kW=SB*loss.real,XL_kvar=SB*loss.imag,
            cap_kvar=SB*qc,U_LL_V=UB*abs(v),delta_deg=np.degrees(delta),
            I_g_A=IB*abs(g),I_pv_A=IB*abs(i),I_load_A=IB*abs(l),
            residual_P_W=1000*SB*err.real,residual_Q_var=1000*SB*err.imag,
            max_rhs=res,max_eig_shift=dr,spectral_abscissa=lam.real.max()))
        states.append(dict(case=case,**dict(zip(STATES,x))))
        for k in sorted(range(len(lam)),key=lambda n:(-lam[n].real,-lam[n].imag)):
            z=lam[k]
            pf=abs(V[:,k]*inv[k,:])
            pf=pf/pf.sum()
            # 阶跃输入到频率输出的模态系数。直接传递项为零。
            r=(c@V[:,k]).item()*(inv[k,:]@b).item()
            modes.append(dict(case=case,D=d,sigma=z.real,omega=z.imag,
                freq_Hz=abs(z.imag)/(2*np.pi),zeta=-z.real/abs(z) if z.imag else '',
                dominant=bool(z.real==lam.real.max()),step_coeff_Hz_per_pu=abs(r/z),
                **dict(zip(['pf_'+j for j in STATES],pf))))
        print(case,'alpha=',lam.real.max(),'max shift=',dr)
    save(out/'points.csv',ops)
    save(out/'states.csv',states)
    save(out/'modes.csv',modes)

if __name__=='__main__':
    main()
