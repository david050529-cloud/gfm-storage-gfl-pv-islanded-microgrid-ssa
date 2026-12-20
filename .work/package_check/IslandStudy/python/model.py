"""孤岛光储微电网。统一标幺制，时间单位为秒，复数表示 d+jq。"""
import numpy as np
from scipy.optimize import brentq

SB, UB, F0 = 100., 400., 50.    # kVA, V (line-line rms), Hz
W = 2*np.pi*F0
IB = 1000*SB/(np.sqrt(3)*UB)
R, X, B, E = .02, .08, .04, 1.02
PL, QL = .8, .2
H, KI, P0 = 2., 64., .40
WN = 2*np.pi*12
KP_PLL, KI_PLL = 2*.707*WN, WN**2
TI, TL = .002, .005
CASES = {"L":(.16,12.), "M":(.40,12.), "H":(.64,12.),
         "M-":(.40,8.), "M+":(.40,16.)}
STATES = ['s','a','ig_d','ig_q','v_d','v_q','il_d','il_q','delta','xi','ip_d','ip_q']

def unpack(x):
    s,a,gd,gq,vd,vq,ld,lq,delta,xi,pd,pq=x
    return s,a,gd+1j*gq,vd+1j*vq,ld+1j*lq,delta,xi,pd+1j*pq

def rhs(x,p,d,load=PL):
    s,a,g,v,l,delta,xi,i=unpack(x)
    rot=np.exp(1j*delta)
    err=(v/rot).imag/abs(v)
    ds=(P0+a-E*g.real-d*s)/(2*H)
    da=-KI*s
    dg=W/X*(E-v-R*g)-1j*W*(1+s)*g
    dv=W/B*(g+rot*i-l)-1j*W*(1+s)*v
    dl=((load-1j*QL)/v.conjugate()-l)/TL
    dd=KP_PLL*err+xi-W*s
    dx=KI_PLL*err
    di=(p/abs(v)-i)/TI
    return np.array([ds,da,dg.real,dg.imag,dv.real,dv.imag,dl.real,dl.imag,
                     dd,dx,di.real,di.imag])

def equilibrium(p,load=PL):
    # 先以 PCC 电压为实轴求高压解，再转到储能电势坐标系
    def emf(u):
        return u+(R+1j*X)*((load-p-1j*QL)/u+1j*B*u)
    u=brentq(lambda t:abs(emf(t))-E,.85,1.15,xtol=1e-14)
    delta=-np.angle(emf(u))
    v=u*np.exp(1j*delta)
    g=(E-v)/(R+1j*X)
    l=(load-1j*QL)/v.conjugate()
    return np.array([0,E*g.real-P0,g.real,g.imag,v.real,v.imag,l.real,l.imag,
                     delta,0,p/u,0])

def frequency(x,dx):
    # PCC 绝对相角等于构网角加 arg(v)
    return F0*(1+x[0])+np.imag((dx[4]+1j*dx[5])/(x[4]+1j*x[5]))/(2*np.pi)

def jac(fun,x,h=1.e-5):
    return np.column_stack([(fun(x+e)-fun(x-e))/(2*h) for e in h*np.eye(len(x))])
