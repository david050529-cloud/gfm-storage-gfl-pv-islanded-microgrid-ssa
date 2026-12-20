"""出力占比加密，按参与状态跟踪同一模态。"""
import numpy as np
from pathlib import Path
from analyze import save
from model import PL, SB, UB, equilibrium, rhs, jac, unpack

def main():
    base=Path(__file__).resolve().parents[1]
    data=[]
    for share in range(20,81,5):
        p=PL*share/100
        x=equilibrium(p)
        _,_,g,v,_,_,_,i=unpack(x)
        f=lambda y:rhs(y,p,12)
        assert max(abs(f(x)))<1e-8 and .95<abs(v)<1.05 and max(abs(g),abs(i))<1
        z,V=np.linalg.eig(jac(f,x))
        W=np.linalg.solve(V,np.eye(12))
        weights=abs(V*W.T)
        weights/=weights.sum(axis=0)
        pos=np.flatnonzero(z.imag>0)
        def get(k):
            participation=weights[k:k+2,:].sum(axis=0)
            j=pos[np.argmax(participation[pos])]
            assert participation[j]>.9
            return z[j],participation[j]
        slow,sg=get(0)
        pll,sp=get(8)
        assert abs(z.real.max()-slow.real)<1e-6
        data.append(dict(share_pct=share,Ppv_kW=p*SB,V_LL=abs(v)*UB,
             slow_sigma=slow.real,slow_Hz=slow.imag/(2*np.pi),slow_zeta=-slow.real/abs(slow),
             pf_s_a=sg,pll_sigma=pll.real,pll_Hz=pll.imag/(2*np.pi),
             pll_zeta=-pll.real/abs(pll),pf_delta_xi=sp,min_zeta=min(-z[pos].real/abs(z[pos]))))
    (base/'tables').mkdir(exist_ok=True)
    save(base/'tables/share_scan.csv',data)

if __name__=='__main__':
    main()
