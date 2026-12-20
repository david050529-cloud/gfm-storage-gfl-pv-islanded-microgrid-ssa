# 孤岛光储微电网小信号稳定性仿真方案

本文给出两条可独立使用的实现路径。**Python 版**使用 NumPy、SciPy 和 Matplotlib，**MATLAB 版**以 Simulink 为主，配合五个 .m 函数。两版均从同一套十二阶平均值模型出发，计算五个工况的平衡点与特征值，再对其中三个工况设计负荷阶跃试验。直接搭建 Simulink 模型可跳至[第 3 节](#simulink)。附录提供全部建模源码。

**使用范围**　本文只给出方案和代码。表中数值来自已有的稳态与线性化计算。本次未运行时域仿真，未产生阶跃波形或拟合结果。两版均默认关闭时域积分。

## 1　共同的研究设计

### 1.1　两组对照试验

储能采用构网控制（GFM），建立电压相位与频率，并承担光伏未覆盖的功率和支路损耗。光伏采用跟网控制（GFL），锁相环（PLL）跟踪公共交流母线（PCC）电压方向，电流环跟踪有功指令。光伏无功指令为零，储能积分调频使各平衡点恢复至 50 Hz。

定义光伏出力占比为 $\rho=P_{\rm PV,PCC}/P_L$。安装容量保持不变。固定有功和无功负荷为 80 kW、20 kvar，假设可用光伏功率至少为 64 kW。定功率出力试验期间关闭最大功率点跟踪和光伏附加调频。

| 工况 | 光伏占比 | 光伏给定 / kW | 储能母线侧 / kW | 虚拟阻尼 D | 用途 |
|---|---:|---:|---:|---:|---|
| L | 20% | 16 | 64 | 12 | 低出力 |
| M | 50% | 40 | 40 | 12 | 共用基准点 |
| H | 80% | 64 | 16 | 12 | 高出力 |
| M- | 50% | 40 | 40 | 8 | 低阻尼 |
| M+ | 50% | 40 | 40 | 16 | 高阻尼 |

- **出力对照**用 L、M、H，固定网络、负荷和控制参数，只改变光伏有功给定。储能出力由平衡方程决定。
- **阻尼对照**用 M-、M、M+，只改变 D。稳态频差为零，三组应具有相同的初始状态。选这三组做阶跃验证，可以隔离阻尼变化的作用。

### 1.2　模型、基值与符号

拓扑为储能内部电压源经串联 $R+jX$ 接入 PCC，光伏等效电流源、并联电容和负荷均直接接在 PCC。用 $d+jq$ 表示构网坐标系内的标幺量，光伏电流 $i$ 单独用 PLL 坐标表示。采用三相容量和线电压有效值为基值，复功率为 $S=v\,\overline{I}$。所有电流正方向为电源注入、负荷吸收。

| 参数 | 两版采用的数值 |
|---|---|
| 额定基值 | 100 kVA、400 V、50 Hz，电流基值 144.34 A，两台逆变器各 100 kVA |
| 电气网络 | $R=0.02$、$X=0.08$、$B=0.04$，分别为标幺电阻、电抗和电容电纳 |
| 储能 | $E=1.02$ pu，$H=2$ s，$P_0=0.40$ pu，积分增益 $K_I=64$ s⁻¹ |
| PLL | $\omega_n=2\pi\times12$ rad/s，$K_p=2(0.707)\omega_n$，$K_l=\omega_n^2$ |
| 一阶环节 | 光伏电流环 $\tau_i=2$ ms，恒功率负荷电流响应 $\tau_L=5$ ms |
| 时间和功率 | 时间用 s，有功除以 100 kW，无功除以 100 kvar |

状态按以下顺序排列。$s$ 是标幺频差，$a$ 是二次调频功率修正量，$g,v,l$ 是储能电流、母线电压、负荷电流。$\delta$ 是 PLL 角减构网角，$\xi$ 是 PLL 积分输出，$i$ 是光伏本地电流。

$$
x=[s,a,g_d,g_q,v_d,v_q,l_d,l_q,\delta,\xi,i_d,i_q]^\mathsf{T}.
$$

令 $\omega_0=2\pi\,50$、$\Omega=\omega_0(1+s)$、$\epsilon=\operatorname{Im}(ve^{-j\delta})/|v|$。两版共用以下微分方程。

$$
\begin{aligned}
2H\dot s &= P_0+a-E\operatorname{Re}(g)-Ds, & \dot a&=-K_I s,\\
\dot g &= (\omega_0/X)(E-v-Rg)-j\Omega g,\\
\dot v &= (\omega_0/B)(g+i e^{j\delta}-l)-j\Omega v,\\
\tau_L\dot l &= (P_L-jQ_L)/\overline v-l,\\
\dot\delta &= K_p\epsilon+\xi-\omega_0s, & \dot\xi&=K_l\epsilon,\\
\tau_i\dot i &= P_{\rm PV}^{*}/|v|-i.
\end{aligned}
$$

这里取构网角为参考，避免把绝对相角的自由度误判成零特征值。忽略开关、直流侧、限流器及储能快速内环。该模型可用于未限流工作点附近的低频分析。高频电气模态对简化环节敏感，不能据此判定实机的高频稳定裕度。

### 1.3　共同的计算流程

1. **平衡点**。令母线电压暂为实数 $U$，在 $[0.85,1.15]$ pu 中求 $|F|=E$ 的高电压解，再旋转回构网坐标系。

   $$
   F=U+(R+jX)\left[\frac{P_L-P_{\rm PV}^{*}-jQ_L}{U}+jBU\right],
   \qquad \delta=-\arg F,\qquad v=Ue^{j\delta}.
   $$

2. **功率与稳态波形**。检查 $S_{\rm GFM,src}+S_{\rm PV}+jB|v|^2-(R+jX)|g|^2=S_L$。核对电流低于额定值，母线电压在 0.95 至 1.05 pu。由相量重构 10 个周期的三相电压、电流，核对相差 120°、线电压有效值和三相有功之和。解析正弦波只能验证稳态换算。
3. **线性化**。在每个平衡点对状态方程做中心差分，步长 $10^{-5}$，得到 $12\times12$ 雅可比矩阵。对 $\lambda=\sigma+j\omega$ 计算 $f_{\rm osc}=|\omega|/(2\pi)$、$\zeta=-\sigma/|\lambda|$。实根的振荡阻尼比留空或记为 NaN。用最大实部判断稳定性，并单独记录最小振荡阻尼比。
4. **阶跃与测量**。0 至 1 s 使用已求得的平衡状态。1 s 时将有功负荷指令从 80 kW 增至 80.8 kW，维持到 9 s。无功仍为 20 kvar，光伏指令仍为 40 kW。Python 版从 1 s 开始积分，前 1 s 由平衡点填充。Simulink 版从 0 s 开始连续积分，并由 Step 块在 1 s 触发扰动。两版相对容差为 $10^{-9}$，绝对容差为 $10^{-11}$，最大步长和输出间隔均为 50 μs。
5. **频率与拟合**。母线绝对相角是构网角加 $\arg v$，故 $f_{\rm PCC}=50(1+s)+\operatorname{Im}(\dot v/v)/(2\pi)$。构网频率和 PLL 频率只作辅助。取 1.25 至 5 s，每 1 ms 一个样本，令 $u=t-1$，用同一衰减正弦模型拟合。给定 $\sigma,\omega$ 后，对 $A,B_1,c$ 做线性最小二乘，外层只优化两个参数。

$$
f_{\rm PCC}-50=e^{\sigma u}[A\cos(\omega u)+B_1\sin(\omega u)]+c.
$$

## 2　Python 版

已有复算包的用户可直接在 **microgrid** 目录运行下列命令。前两条只做静态计算，后三条分别对应后续的标准、扰动减半、步长减半试验。

```bash
python analyze.py
python steady.py
python verify_step.py
python verify_step.py --half-step
python verify_step.py --fine
```

如果只使用本文，将下方完整代码保存为 **island_py.py**。依赖为 NumPy、SciPy、Matplotlib。用下列命令准备环境并选择试验。独立版和已有复算包的模型一致。为方便跨平台比较，独立版与本文 MATLAB 版统一了输出列和拟合算法，原包使用带边界的五参数拟合。

```bash
python -m pip install numpy scipy matplotlib
python island_py.py
python island_py.py --step
python island_py.py --step --half
python island_py.py --step --fine
```

Python 用 brentq 求平衡点，用 NumPy 求全谱，用 Radau 隐式积分。输出写入脚本旁的 py_out 目录。同一试验重复运行会更新同名结果。

```python
import argparse
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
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

def jac(fun,x,h=1.e-5):
    return np.column_stack([(fun(x+e)-fun(x-e))/(2*h) for e in h*np.eye(len(x))])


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


def fit_mode(t, f, dt):
    k = np.arange(round(1.25/dt), round(5/dt)+1, round(.001/dt))
    u, y = t[k]-1, f[k]-50
    def loss(z):
        s, w = z
        if not (-20 < s < 0 and .1 < w < 20):
            return 1e6
        a = np.exp(s*u)
        M = np.column_stack([a*np.cos(w*u), a*np.sin(w*u), np.ones_like(u)])
        r = y-M@np.linalg.lstsq(M, y, rcond=None)[0]
        return np.mean(r**2)
    opt = minimize(loss, [-1.5, 3.7], method='Nelder-Mead',
                   options=dict(xatol=1e-8, fatol=1e-16, maxiter=1500))
    if not opt.success or opt.fun >= 1e6:
        raise RuntimeError("Fit failed")
    s, w = opt.x
    return s, w/(2*np.pi), -s/np.hypot(s,w), np.sqrt(opt.fun)

def save(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.writer(f)
        out.writerow(header.split(","))
        out.writerows(rows)

def main():
    parser = argparse.ArgumentParser()
    for name in ("step","half","fine"):
        parser.add_argument("--"+name, action="store_true")
    opt = parser.parse_args()
    if (opt.half or opt.fine) and not opt.step:
        parser.error("--half and --fine require --step")
    root = Path(__file__).resolve().parent/"py_out"
    root.mkdir(exist_ok=True)
    points, modes = [], []
    ts = np.arange(2000)*1e-4
    fig, axes = plt.subplots(3,1,figsize=(9,7),layout="constrained")
    for n,(tag,(p,d)) in enumerate(CASES.items()):
        x = equilibrium(p)
        _,_,g,v,_,delta,_,i = unpack(x)
        pv = v*np.conj(i*np.exp(1j*delta))
        src = E*np.conj(g)
        err = src+pv+1j*B*abs(v)**2-(R+1j*X)*abs(g)**2-(PL+1j*QL)
        fun = lambda y: rhs(y,p,d)
        assert np.max(abs(fun(x))) < 1e-8 and abs(err)<1e-10
        assert .95<abs(v)<1.05 and max(abs(g),abs(i),abs(src),abs(pv))<1
        A = jac(fun,x)
        ev = np.linalg.eigvals(A)
        np.savetxt(root/f"A_{tag}.csv",A,delimiter=",")
        points.append([tag,d,SB*pv.real,SB*(v*np.conj(g)).real,
                       SB*src.real,SB*R*abs(g)**2,UB*abs(v),ev.real.max()])
        for z in ev:
            modes.append([tag,z.real,z.imag,abs(z.imag)/(2*np.pi),
                          -z.real/abs(z) if abs(z.imag)>1e-8 else np.nan])
        if n < 3:
            a = phase_values(ts,x)
            assert np.max(abs((a[:,1:4]*a[:,10:]).sum(1)-80000)) < 1e-5
            np.savetxt(root/f"steady_{tag}.csv",a,delimiter=",")
            axes[n].plot(1000*ts[:401],a[:401,[4,7,10]])
            axes[n].set_ylabel(tag+" (A)")
    axes[0].legend(["GFM","PV","Load"])
    axes[-1].set_xlabel("Time (ms)")
    fig.savefig(root/"steady.png",dpi=180)
    save(root/"points.csv","id,D,PV_kW,PCC_g_kW,emf_kW,loss_kW,U_LL_V,alpha",points)
    save(root/"modes.csv","id,sigma,omega,f_Hz,zeta",modes)
    if not opt.step:
        return
    dp,dt = (.004 if opt.half else .008), (25e-6 if opt.fine else 50e-6)
    out = root/f"{round(dp*1e5)}W_{round(dt*1e6)}us"
    out.mkdir(exist_ok=True)
    t = np.arange(round(9/dt)+1)*dt
    k = round(1/dt)
    fits = []
    fig,axes = plt.subplots(2,1,figsize=(9,6),layout="constrained")
    for tag in ["M-","M","M+"]:
        p,d = CASES[tag]
        x = equilibrium(p)
        sol = solve_ivp(lambda t,y:rhs(y,p,d,PL+dp),(t[k],t[-1]),x,
                        method="Radau",t_eval=t[k:],max_step=dt,rtol=1e-9,atol=1e-11)
        if not sol.success:
            raise RuntimeError(sol.message)
        y = signals(np.column_stack([np.repeat(x[:,None],k,axis=1),sol.y]))
        assert y[4:6].max()<IB and y[3].min()>.95*UB and y[3].max()<1.05*UB
        names = "t_s,PCC_Hz,GFM_Hz,PLL_Hz,U_LL_V,Ig_A,Ipv_A,Pemf_kW,Ppv_kW,Pload_kW,Qload_kvar,PLL_error"
        np.savetxt(out/f"step_{tag}.csv",np.column_stack([t,y.T]),delimiter=",",
                   header=names,comments="")
        fits.append([tag,*fit_mode(t,y[0],dt)])
        for ax,(lo,hi) in zip(axes,[(.995,1.1),(1.2,7)]):
            idx = (t>=lo)&(t<=hi)
            ax.plot(t[idx],1000*(y[0,idx]-50),label=tag)
            ax.set(xlabel="Time (s)",ylabel="PCC deviation (mHz)")
    for ax in axes:
        ax.legend()
    fig.savefig(out/"step.png",dpi=180)
    save(out/"fit.csv","id,sigma,f_Hz,zeta,RMSE_Hz",fits)

if __name__ == "__main__":
    main()
```

<a id="simulink"></a>

## 3　Simulink 模型搭建与 MATLAB 函数配合

### 3.1　模型分工与入口

**由 Simulink 完成连续积分、施加负荷阶跃和记录波形。** MATLAB 函数负责初始化、计算各环节导数、批量切换参数、线性化和拟合。采用同步旋转坐标系的平均值模型，两个电源均以受控端口表示。按本方案搭建时使用普通 Simulink 信号模块，不需要搭三相开关桥、PWM、Simscape 电气端口或 powergui。

设计目标为 MATLAB R2025b 和 Simulink。配套文件与[附录 A](#sources)内容相同。只拿到本 Markdown 时，可把附录中的五段代码分别保存为同名文件。将五个文件置于同一个可写目录，设为 MATLAB 当前文件夹。此后生成的模型也保存在该目录。请保留这些依赖文件。

| 文件 | 作用 | 是否执行时域仿真 |
|---|---|---|
| [mg_build.m](Simulink光储微电网/mg_build.m) | 生成并保存 IslandPV12.slx，写入模型工作区初值、模块、端口和连线 | 否 |
| [mg_init.m](Simulink光储微电网/mg_init.m) | 输入标幺光伏给定，返回 12×1 平衡状态 | 否 |
| [mg_pair.m](Simulink光储微电网/mg_pair.m) | 六套实数导数方程，供 MATLAB Function 块和线性化程序共用 | 否 |
| [mg_observe.m](Simulink光储微电网/mg_observe.m) | 从输入向量计算 11 个观测量 | 否 |
| [mg_study.m](Simulink光储微电网/mg_study.m) | 输出工作点和全谱，按指定模式调用 Simulink 并拟合波形 | 仅 steady 和 step 模式 |

**自动搭建入口**。第一条命令等效于手工完成第 3.2 至 3.5 节。只搭建模型时运行以下命令即可。若已有同名模型，跳过第一条，直接打开已有文件。构建函数拒绝覆盖同名模型。

```matlab
mg_build()
open_system('IslandPV12')
set_param('IslandPV12','SimulationCommand','update')   % 更新框图，等效于 Ctrl+D
mg_study("static")                                    % 只计算工作点、全谱和解析基波
```

当前提供搭建方案和生成脚本。本文未执行上述建模及更新命令，未提供已编译验证的 SLX 文件。手工搭建时使用相同的模型名、参数名、状态顺序和记录变量名，便可复用批量脚本。

### 3.2　顶层模型与反馈路径

新建空白模型 **IslandPV12**。先在模型工作区（Model Workspace）建立第 3.5 节的五个变量，再建立六个并联的普通 Subsystem。各子系统从同一向量读取输入，输出各自的两个**积分后状态**。Mux 把十二个状态、光伏给定、阻尼、负荷指令合成 15 维实向量。通过本层作用域的 Goto / From 分发给各子系统。以下连线图中一条返回线代表六个同标签 From 块的共同信号源。

```mermaid
flowchart LR
    U["From · MG_U"] --> G["1 GFM<br/>构网频率与调频"]
    U --> R["2 RL_branch<br/>储能支路"]
    U --> V["3 PCC<br/>母线电容"]
    U --> L["4 PQ_load<br/>负荷电流"]
    U --> P["5 PLL<br/>锁相环"]
    U --> I["6 PV_current<br/>光伏电流环"]
    G -->|s, a| M["Pack<br/>9 输入 Mux"]
    R -->|gd, gq| M
    V -->|vd, vq| M
    L -->|ld, lq| M
    P -->|delta, xi| M
    I -->|id, iq| M
    A["Constant · Ppv"] -->|7| M
    B["Constant · D"] -->|8| M
    C["Step · 负荷指令"] -->|9| M
    M --> T["Goto · MG_U"]
    T -. 同层标签 .-> U
    T -. 同层标签 .-> Z["From → 零阶保持 Ts"]
    Z --> O["Observe → Reshape"]
    O --> W["To Workspace · mgLog"]
    O --> S["Demux → Scope"]
```

**物理信号的去向**。GFM 产生频差，支路与电容据此计算 dq 旋转耦合项。PCC 电压反馈给支路、负荷、PLL 和光伏。PLL 输出相对角，PCC 用它把光伏局部电流旋转到构网坐标系，然后按电流平衡积分得到母线电压。储能送端有功反馈给 GFM。每条闭环都经过连续积分器。

| Pack 输入端口 | 模块名 | 写入向量 u 的位置 | 状态或设定 | 主要读取量 |
|---:|---|---|---|---|
| 1 | GFM | 1、2 | s、a | 储能 d 轴电流、频差、积分修正、D |
| 2 | RL_branch | 3、4 | gd、gq | 构网频差、支路电流、母线电压 |
| 3 | PCC | 5、6 | vd、vq | 频差、全部电流、母线电压、相对角 |
| 4 | PQ_load | 7、8 | ld、lq | 母线电压、负荷电流、负荷指令 |
| 5 | PLL | 9、10 | delta、xi | 母线电压、相对角、积分值、构网频差 |
| 6 | PV_current | 11、12 | id、iq | 母线电压幅值、本地电流、光伏给定 |
| 7 | PV_ref | 13 | Ppv | Constant 块，值填 Ppv |
| 8 | Damping | 14 | D | Constant 块，值填 D |
| 9 | Load_ref | 15 | PL | Step 块，初值 0.8，终值 0.8+dP，时刻 1 s，采样时间 0 |

Mux 的 Number of inputs 填 `[2 2 2 2 2 2 1 1 1]`。输出接 Goto，标签 `MG_U`，可见范围 local。七个 From 都放在顶层，其中六个接状态子系统，第七个接观测支路。不要把 Goto 放在父层、local From 放在子层。

### 3.3　先搭一个子系统再复制五份

从 Simulink 库中拖入下列模块，按顺序连接。系统内仅有一个输入和一个输出。每次复制后，同时修改函数编号和初值切片。

```text
Inport u（15） → MATLAB Function Rate（2 个导数） → Reshape（1-D array）
             → Continuous / Integrator State（连续积分） → Outport pair（2 个状态）
```

以第三个子系统 PCC 为例，在 MATLAB Function 编辑器中写入以下内容。其余模块只需要把数字 3 改成下表相应编号。

```matlab
function y = fcn(u)
%#codegen
y = mg_pair(3,u);
end
```

| 子系统 | Rate 内调用 | Integrator 的 Initial condition | 方程检查 |
|---|---|---|---|
| GFM | mg_pair(1,u) | x0(1:2) | 送端有功为 1.02gd。频率下降时积分功率增加 |
| RL_branch | mg_pair(2,u) | x0(3:4) | d 轴加 Ωgq，q 轴减 Ωgd |
| PCC | mg_pair(3,u) | x0(5:6) | 储能和旋转后的光伏电流相加，再减负荷电流 |
| PQ_load | mg_pair(4,u) | x0(7:8) | 电流参考值使用母线电压的复共轭，时间常数 5 ms |
| PLL | mg_pair(5,u) | x0(9:10) | 相对角导数中扣除构网角速度偏差，稳态误差为零 |
| PV_current | mg_pair(6,u) | x0(11:12) | 本地 d 轴跟踪 Ppv/abs(v)，q 轴跟踪零，时间常数 2 ms |

Inport 的 Port dimensions 设为 15，信号为实数 double。Integrator 采用内部初值，不启用状态限幅或外部复位。六个向量积分器一共存储 12 个连续状态。**Rate 只输出导数**，不在函数内部用 persistent、循环或额外 ODE 求解器更新状态。出现代数环时，检查 Mux 是否误接在积分器之前，避免加入人为的 Unit Delay 改变系统阶次。

### 3.4　频率、功率与波形记录

从第七个 From 开始，按下表搭两条观测支路。零阶保持仅用于等间隔记录，任何采样输出都不回送控制环。

| 模块 | 填写或连线 |
|---|---|
| Discrete / Zero-Order Hold | Sample time 填 Ts，输入为 15 维 MG_U |
| MATLAB Function / Observe | 使用与 Rate 同样的函数外壳，将函数体改为 `y = mg_observe(u);` |
| Math Operations / Reshape | 选 1-D array，输出宽度 11 |
| Sinks / To Workspace | 变量名 mgLog，Timeseries，最大数据点 inf，抽取 1，采样时间继承 |
| Signal Routing / Demux | 从 Reshape 分支，Outputs 填 `[3 8]`。前三路送 Scope，剩余八路接 Terminator |
| Sinks / Scope | 对照 PCC、GFM、PLL 三条频率曲线。拟合使用第 1 列 PCC 频率 |

mgLog.Data 的 11 列依次为母线频率、构网频率、PLL 频率、母线线电压有效值、储能电流、光伏电流、储能送端有功、光伏有功、负荷有功、负荷无功和归一化锁相误差。导出 CSV 时首列增加时间，PCC 频率随之位于第 2 列。

**频率计算**使用 PCC 的两个电压导数直接计算相角变化率。确定相对角时不需要对含跳变的 atan2 输出做差分。模型中没有单独的绝对相角积分状态。若要查看无扰动三相基波，可先看静态计算输出的 steady.png 和 steady_L/M/H 三份 CSV。若要重构扰动过程中的 abc 电压，须另行记录 s、vd、vq，离线积分构网角速度后再旋转，不能把恒定 50 Hz 当作全过程相角。

### 3.5　工作区、求解器与模型检查

手工搭建时，先保存模型并保持打开。以下代码只初始化已打开的模型工作区。自动建模脚本已执行同等设置。

```matlab
mdl = 'IslandPV12';
ws = get_param(mdl,'ModelWorkspace');
assignin(ws,'Ppv',0.40);
assignin(ws,'D',12);
assignin(ws,'dP',0);
assignin(ws,'Ts',50e-6);
assignin(ws,'x0',mg_init(0.40));
save_system(mdl)
```

| 配置项 | 模型设置 |
|---|---|
| Solver | Variable-step，ode15s，最大步长 50e-6 s |
| 容差 | Relative tolerance 1e-9，Absolute tolerance 1e-11 |
| 仿真起止 | 0 至 9 s。无扰动检查脚本临时将终止时间设为 2 s |
| 数据导出 | 开启 Single simulation output，To Workspace 数据由 out.get('mgLog') 读取 |
| 诊断 | Algebraic loop 设为 error。Ctrl+D 更新后检查 Pack 宽度 15，六个状态输出各为 2，记录宽度 11 |

**注意初值与指令必须成对改变**。手工把光伏给定从 0.40 改到 0.64 时，必须同时设置 x0 = mg_init(0.64)。阶跃试验的初值始终对应 0.80 pu 负荷。模型文件中默认 dP = 0，直接点击运行只检查稳态。若在界面手动做标准阶跃，先将 dP 改为 0.008。步长复核需同时修改 Ts 和最大步长，脚本会处理两者。

### 3.6　后续试验顺序

以下四条命令会调用 Simulink 的 sim。仅在后续开展时域试验时使用。

```matlab
mg_study("steady")                 % L、M、H，0 至 2 s 无扰动检查
mg_study("step")                   % M-、M、M+，统一增加 0.8 kW
mg_study("step",0.004,50e-6)       % 只把扰动减半
mg_study("step",0.008,25e-6)       % 只把最大步长和记录间隔减半
```

1. **检查无扰动运行**。L、M、H 三档分别记录 hold_L.csv、hold_M.csv、hold_H.csv。频率应保持在 50 Hz 附近，负荷有功在 80 kW 附近。若偏移超过 0.0001 Hz 或 0.001 kW，脚本中止。先查初值、坐标方向和 Mux 顺序。
2. **复核线性模型**。mg_study 把六个 mg_pair 输出按状态顺序拼接，在五个平衡点分别做中心差分。这是对模型连续状态方程的线性化，不包含显示、采样和记录支路。若在图中另加滤波器、限幅或延迟，必须同步修改状态方程和初值，原全谱不再代表修改后的模型。
3. **比较阶跃响应**。mg_study 为每个工况创建独立的 SimulationInput，显式覆盖模型工作区内的 Ppv、D、dP、Ts、x0，再调用 sim。主曲线用 PCC 频差，0.995 至 1.10 s 查看尖峰，1.2 至 7 s 比较包络。拟合与验收见第 4 节。
4. **结果位置**。Simulink 版写入 mat_out，Python 独立版写入 py_out。复跑同一设置会更新同名结果。需要保留多轮结果时先另存上一轮目录。

模块与接口可查阅 MathWorks 的 [Integrator](https://www.mathworks.com/help/simulink/slref/integrator.html)、[MATLAB Function 程序化配置](https://www.mathworks.com/help/simulink/ug/configure-matlab-function-blocks-programmatically.html)、[To Workspace](https://www.mathworks.com/help/simulink/slref/toworkspace.html) 和 [SimulationInput.setVariable](https://www.mathworks.com/help/simulink/slref/simulink.simulationinput.setvariable.html)。

## 4　结果核对与验收

### 4.1　先对照稳态和特征值

下表取自已有复算包的 **points.csv** 和 **modes.csv**，作为两版的复算目标。标注的主导根均为共轭根。先检查实际计算的全部 12 个根，再比较下表。若出现更靠右的实根，需单独报告。

| 工况 | 母线线电压 / V | 储能送端 / kW | 支路损耗 / kW | 主导特征值 / s⁻¹ | 振荡频率 / Hz | 阻尼比 |
|---|---:|---:|---:|---|---:|---:|
| L | 397.212 | 64.883 | 0.883 | −1.50002 ± j3.70814 | 0.59017 | 0.37500 |
| M | 399.503 | 40.372 | 0.372 | −1.50003 ± j3.70819 | 0.59018 | 0.37500 |
| H | 401.618 | 16.101 | 0.101 | −1.50005 ± j3.70823 | 0.59018 | 0.37500 |
| M- | 399.503 | 40.372 | 0.372 | −1.00001 ± j3.87307 | 0.61642 | 0.25000 |
| M+ | 399.503 | 40.372 | 0.372 | −2.00006 ± j3.46418 | 0.55134 | 0.50000 |

基准工况的有功平衡为 $40.372+40=80+0.372$ kW。储能母线侧恰好提供 40 kW，支路电阻消耗其余 0.372 kW。若两边电压相同但功率差一个支路损耗，先检查功率测点。

### 4.2　Python 与 Simulink 的输出

| 相对路径 | 内容和用法 |
|---|---|
| points.csv | 5 行工作点。alpha 为最大特征值实部，单位 s⁻¹ |
| A_工况.csv、modes.csv | 每个工况一张无表头的 12×12 状态矩阵。全谱表共 60 行，omega 为有符号角频率，单位 rad/s |
| steady_工况.csv、steady.png | 低中高三档解析稳态值及 A 相电流图。无表头 CSV 按时间、母线电压 abc、储能电流 abc、光伏电流 abc、负荷电流 abc 排列，对应 s、V、A |
| hold_工况.csv | Simulink 版无扰动运行的三组数据，列顺序与阶跃文件相同 |
| 800W_50us/step_工况.csv | 标准阶跃。每组 180001 个采样点，含 PCC、构网、PLL 三种频率及电压、电流、功率、锁相误差 |
| 800W_50us/step.png、fit.csv | 前 100 ms 的快速变化及数秒的低频衰减图，另存拟合实部、振荡频率、阻尼比和均方根误差 |
| 400W_50us、800W_25us | 扰动幅度减半、时间步长减半的复核结果，目录内结构与标准阶跃一致 |

### 4.3　验收顺序和异常处理

1. **平衡点和全谱**。分别检查两版的平衡残差、每组特征值个数和最大实部。按工况编号和复平面最近距离匹配根，避免依赖 eig 返回顺序。建议跨平台电压差小于 0.001 V，匹配根差小于 $10^{-4}$ s⁻¹。若差异较大，将中心差分步长减半至 $5\times10^{-6}$，并核对状态顺序与坐标变换方向。
2. **动态验证**。在相同测点上比较拟合频率与主导根频率，建议相对误差不超过 5%，阻尼比绝对误差不超过 0.03。另记录拟合实部及 RMSE。根据现有线性结果，低频包络预计按 M+、M、M- 的顺序由快到慢衰减。基准点约 943 Hz 的电气模态阻尼比虽小，实部约为 −43.85 s⁻¹，衰减很快，因此将初始尖峰和低频包络分开看。
3. **数值与小扰动复核**。将 25 μs 的结果每隔一个点抽取到 50 μs 网格，比较两条母线频差曲线。将两种阶跃下的 $f_{\rm PCC}-50$ 分别除以 0.008 和 0.004 pu，再比较归一化波形。若偏差显著，检查积分精度、测点和负荷时间常数，保留差异记录。
4. **适用性**。出现电压或电流越界、拟合参数接近约束边界、拟合残差仍有周期性时，先检查振荡成分和工作范围。单模态拟合限定负实部，不能用拟合成功本身证明系统稳定。若全谱已有非负实部，应单独分析失稳或临界模态。

最终提交时保留每个平台的源文件、参数及软件版本、工作点表、完整特征值表、稳态重构图、阶跃原始数据、验证图和拟合误差对照表。以下三行留待实际运行后填写。

| 工况 | Python 拟合频率 / Hz | MATLAB 拟合频率 / Hz | Python 阻尼比 | MATLAB 阻尼比 | 两版 RMSE / Hz | 验收结论 |
|---|---:|---:|---:|---:|---|---|
| M- | — | — | — | — | — | 待验证 |
| M | — | — | — | — | — | 待验证 |
| M+ | — | — | — | — | — | 待验证 |

<a id="sources"></a>

## 附录 A　Simulink 配套函数完整源码

每个代码块对应一个同名文件。源文件使用 UTF-8 编码。第 3 节的调用示例用于 MATLAB 命令窗口，无需追加到这些函数内。

### mg_build.m

```matlab
function mdl=mg_build()
% Create only. Does not run sim or overwrite an existing model.
mdl='IslandPV12';
root=fileparts(mfilename('fullpath'));
target=fullfile(root,[mdl '.slx']);
assert(~bdIsLoaded(mdl) && ~isfile(target) && isempty(which([mdl '.slx'])), ...
    'Model already exists or is loaded. Use the existing file or close and rename it first.');
load_system('simulink');
new_system(mdl);
ws=get_param(mdl,'ModelWorkspace');
assignin(ws,'Ppv',.40); assignin(ws,'D',12);
assignin(ws,'dP',0); assignin(ws,'Ts',50e-6);
assignin(ws,'x0',mg_init(.4));
set_param(mdl,'SolverType','Variable-step','Solver','ode15s', ...
    'StartTime','0','StopTime','9','MaxStep','50e-6', ...
    'RelTol','1e-9','AbsTol','1e-11','ReturnWorkspaceOutputs','on', ...
    'SaveOutput','off','SaveTime','off','AlgebraicLoopMsg','error');
blk(mdl,'Signal Routing/Mux','Pack',[510 40 518 680],'Inputs','[2 2 2 2 2 2 1 1 1]');
blk(mdl,'Signal Routing/Goto','Feedback',[600 345 705 375], ...
    'GotoTag','MG_U','TagVisibility','local');
wire(mdl,'Pack/1','Feedback/1');
names={'GFM','RL_branch','PCC','PQ_load','PLL','PV_current'};
for k=1:6
    y=75+71*(k-1); name=names{k}; tag=['Read' num2str(k)];
    blk(mdl,'Signal Routing/From',tag,[38 y-13 138 y+13],'GotoTag','MG_U');
    sub=[mdl '/' name];
    add_block('built-in/Subsystem',sub,'Position',[205 y-24 415 y+24]);
    add_block('built-in/Inport',[sub '/u'],'Position',[25 78 55 92], ...
        'PortDimensions','15');
    fun(sub,'Rate',[100 53 225 117],sprintf('mg_pair(%d,u)',k));
    blk(sub,'Math Operations/Reshape','Vector',[260 65 324 105], ...
        'OutputDimensionality','1-D array');
    blk(sub,'Continuous/Integrator','State',[380 63 428 107], ...
        'InitialCondition',sprintf('x0(%d:%d)',2*k-1,2*k));
    add_block('built-in/Outport',[sub '/pair'],'Position',[495 78 525 92]);
    wire(sub,'u/1','Rate/1'); wire(sub,'Rate/1','Vector/1');
    wire(sub,'Vector/1','State/1'); wire(sub,'State/1','pair/1');
    wire(mdl,[tag '/1'],[name '/1']);
    wire(mdl,[name '/1'],sprintf('Pack/%d',k));
end
blk(mdl,'Sources/Constant','PV_ref',[290 480 407 520],'Value','Ppv');
blk(mdl,'Sources/Constant','Damping',[290 550 407 590],'Value','D');
blk(mdl,'Sources/Step','Load_ref',[290 620 407 660], ...
    'Time','1','Before','0.8','After','0.8+dP','SampleTime','0');
wire(mdl,'PV_ref/1','Pack/7'); wire(mdl,'Damping/1','Pack/8');
wire(mdl,'Load_ref/1','Pack/9');
blk(mdl,'Signal Routing/From','MonitorInput',[35 752 130 778],'GotoTag','MG_U');
blk(mdl,'Discrete/Zero-Order Hold','Sample',[170 745 245 785],'SampleTime','Ts');
fun(mdl,'Observe',[285 733 400 797],'mg_observe(u)');
blk(mdl,'Math Operations/Reshape','Channels',[445 745 510 785], ...
    'OutputDimensionality','1-D array');
blk(mdl,'Sinks/To Workspace','Log',[585 745 710 785], ...
    'VariableName','mgLog','SaveFormat','Timeseries','MaxDataPoints','inf','Decimation','1');
blk(mdl,'Signal Routing/Demux','Split',[595 825 600 895],'Outputs','[3 8]');
blk(mdl,'Sinks/Scope','Frequency_Hz',[675 816 740 864]);
blk(mdl,'Sinks/Terminator','OtherChannels',[692 870 712 890]);
wire(mdl,'MonitorInput/1','Sample/1'); wire(mdl,'Sample/1','Observe/1');
wire(mdl,'Observe/1','Channels/1'); wire(mdl,'Channels/1','Log/1');
wire(mdl,'Channels/1','Split/1'); wire(mdl,'Split/1','Frequency_Hz/1');
wire(mdl,'Split/2','OtherChannels/1');
save_system(mdl,target);
fprintf('Created %s. Update diagram before running.\n',target);
end

function blk(sys,src,name,pos,varargin)
add_block(['simulink/' src],[sys '/' name],'Position',pos,varargin{:});
end

function fun(sys,name,pos,expr)
blk(sys,'User-Defined Functions/MATLAB Function',name,pos);
cfg=get_param([sys '/' name],'MATLABFunctionConfiguration');
cfg.FunctionScript=sprintf('function y=fcn(u)\n%%#codegen\ny=%s;\nend\n',expr);
end

function wire(sys,a,b)
add_line(sys,a,b,'autorouting','on');
end
```

### mg_init.m

```matlab
function x0=mg_init(p)
% Solve the pre-step equilibrium, then rotate from PCC to GFM coordinates.
Z=.02+1j*.08;
emf=@(U) U+Z*((.8-p-1j*.2)/U+1j*.04*U);
U=fzero(@(r) abs(emf(r))-1.02,[.85 1.15],optimset('TolX',1e-14));
delta=-angle(emf(U)); v=U*exp(1j*delta);
g=(1.02-v)/Z; il=(.8-1j*.2)/conj(v);
x0=[0;1.02*real(g)-.4;real(g);imag(g);real(v);imag(v); ...
    real(il);imag(il);delta;0;p/U;0];
end
```

### mg_pair.m

```matlab
function y=mg_pair(k,u)
%#codegen
% u = [12 states; Ppv; D; PL]. All electrical quantities in pu.
s=u(1); a=u(2); gd=u(3); gq=u(4); vd=u(5); vq=u(6);
ld=u(7); lq=u(8); delta=u(9); xi=u(10); id=u(11); iq=u(12);
p=u(13); D=u(14); PL=u(15);
w=2*pi*50; om=w*(1+s); wn=2*pi*12;
cs=cos(delta); sn=sin(delta); V2=vd^2+vq^2; V=sqrt(V2);
% No voltage clamp. Stop outside the intended local operating region.
assert(V>0.5);
switch k
    case 1  % GFM frequency and secondary power
        y=[(.40+a-1.02*gd-D*s)/4; -64*s];
    case 2  % R-L branch
        y=[w/.08*(1.02-vd-.02*gd)+om*gq; ...
           w/.08*(-vq-.02*gq)-om*gd];
    case 3  % PCC capacitor, PV current rotated into the GFM frame
        y=[w/.04*(gd+cs*id-sn*iq-ld)+om*vq; ...
           w/.04*(gq+sn*id+cs*iq-lq)-om*vd];
    case 4  % finite-response constant-PQ load
        y=[((PL*vd+.2*vq)/V2-ld)/.005; ...
           ((PL*vq-.2*vd)/V2-lq)/.005];
    case 5  % SRF-PLL relative to GFM
        er=(vq*cs-vd*sn)/V;
        y=[2*.707*wn*er+xi-w*s; wn^2*er];
    case 6  % PV current in the PLL frame
        y=[(p/V-id)/.002; -iq/.002];
    otherwise
        y=zeros(2,1);
        assert(false);
end
end
```

### mg_observe.m

```matlab
function z=mg_observe(u)
%#codegen
% Read-only measurement. Only real doubles cross the Simulink ports.
dv=mg_pair(3,u);
vd=u(5); vq=u(6); V2=vd^2+vq^2;
cs=cos(u(9)); sn=sin(u(9));
pd=cs*u(11)-sn*u(12); pq=sn*u(11)+cs*u(12);
er=(vq*cs-vd*sn)/sqrt(V2);
fg=50*(1+u(1));
f=fg+(vd*dv(2)-vq*dv(1))/(2*pi*V2);
fp=50+(2*.707*2*pi*12*er+u(10))/(2*pi);
IB=1e5/(sqrt(3)*400);
z=[f;fg;fp;400*sqrt(V2);IB*hypot(u(3),u(4));IB*hypot(pd,pq); ...
   102*u(3);100*(vd*pd+vq*pq);100*(vd*u(7)+vq*u(8)); ...
   100*(vq*u(7)-vd*u(8));er];
end
```

### mg_study.m

```matlab
function mg_study(mode,dp,dt)
arguments
    mode (1,1) string {mustBeMember(mode,["static","steady","step"])} = "static"
    dp (1,1) double {mustBeMember(dp,[0.004 0.008])} = 0.008
    dt (1,1) double {mustBeMember(dt,[25e-6 50e-6])} = 50e-6
end
root = fullfile(fileparts(mfilename('fullpath')),'mat_out');
if ~isfolder(root), mkdir(root); end
c.R=.02; c.X=.08; c.B=.04; c.E=1.02; c.W=2*pi*50;
c.PL=.8; c.QL=.2; c.IB=1e5/(sqrt(3)*400);
tags=["L","M","H","M-","M+"];
pvRef=[.16 .40 .64 .40 .40]; damp=[12 12 12 8 16];
points=cell(6,8); modes=cell(61,5);
points(1,:)={'id','D','PV_kW','PCC_g_kW','emf_kW','loss_kW','U_LL_V','alpha'};
modes(1,:)={'id','sigma','omega','f_Hz','zeta'};
fig=figure('Visible','off','Position',[80 80 920 720]);
tl=tiledlayout(fig,3,1);
for k=1:5
    id=tags(k); p=pvRef(k); D=damp(k);
    x=mg_init(p);
    g=x(3)+1j*x(4); v=x(5)+1j*x(6);
    ip=(x(11)+1j*x(12))*exp(1j*x(9));
    src=c.E*conj(g); pv=v*conj(ip);
    err=src+pv+1j*c.B*abs(v)^2-(c.R+1j*c.X)*abs(g)^2-(c.PL+1j*c.QL);
    fun=@(y) derivatives(y,p,D);
    assert(norm(fun(x),inf)<1e-8 && abs(err)<1e-10);
    assert(abs(v)>.95 && abs(v)<1.05 && max(abs([g ip src pv]))<1);
    h=1e-5; A=zeros(12);
    for n=1:12
        e=zeros(12,1); e(n)=h;
        A(:,n)=(fun(x+e)-fun(x-e))/(2*h);
    end
    ev=eig(A);
    writematrix(A,fullfile(root,"A_"+id+".csv"));
    points(k+1,:)={id,D,100*real(pv),100*real(v*conj(g)), ...
        100*real(src),100*c.R*abs(g)^2,400*abs(v),max(real(ev))};
    for n=1:12
        z=ev(n); zeta=NaN;
        if abs(imag(z))>1e-8, zeta=-real(z)/abs(z); end
        modes(1+12*(k-1)+n,:)={id,real(z),imag(z),abs(imag(z))/(2*pi),zeta};
    end
    if k<=3
        ts=(0:1999)'*1e-4;
        rot=exp(1j*(c.W*ts+[0 -2*pi/3 2*pi/3]));
        il=x(7)+1j*x(8);
        abc=sqrt(2)*real([400/sqrt(3)*v*rot c.IB*g*rot c.IB*ip*rot c.IB*il*rot]);
        assert(max(abs(sum(abc(:,1:3).*abc(:,10:12),2)-80000))<1e-5);
        writematrix([ts abc],fullfile(root,"steady_"+id+".csv"));
        ax=nexttile(tl);
        plot(ax,1000*ts(1:401),abc(1:401,[4 7 10]));
        ylabel(ax,id+" (A)"); xlabel(ax,'Time (ms)');
        if k==1, legend(ax,'GFM','PV','Load'); end
    end
end
exportgraphics(fig,fullfile(root,'steady.png'),'Resolution',180);
close(fig);
writecell(points,fullfile(root,'points.csv'));
writecell(modes,fullfile(root,'modes.csv'));
if mode=="static", return; end
names={'t_s','PCC_Hz','GFM_Hz','PLL_Hz','U_LL_V','Ig_A','Ipv_A', ...
       'Pemf_kW','Ppv_kW','Pload_kW','Qload_kvar','PLL_error'};
mdl='IslandPV12';
file=fullfile(fileparts(mfilename('fullpath')),[mdl '.slx']);
assert(isfile(file),'Run mg_build first.');
load_system(file);
assert(strcmpi(get_param(mdl,'FileName'),file),'Check the path of the loaded model.');
if mode=="steady"
    for k=1:3
        data=simulate(mdl,pvRef(k),damp(k),0,dt,2);
        writetable(array2table(data,'VariableNames',names), ...
            fullfile(root,"hold_"+tags(k)+".csv"));
        assert(max(abs(data(:,2)-50))<1e-4 && max(abs(data(:,10)-80))<1e-3, ...
            'Steady-state drift: check initial conditions and wiring.');
    end
    return
end
out=fullfile(root,sprintf('%dW_%dus',round(dp*1e5),round(dt*1e6)));
if ~isfolder(out), mkdir(out); end
fitRows=cell(4,5); fitRows(1,:)={'id','sigma','f_Hz','zeta','RMSE_Hz'};
fig=figure('Visible','off','Position',[80 80 920 600]);
tl=tiledlayout(fig,2,1); ax1=nexttile(tl); ax2=nexttile(tl);
hold(ax1,'on'); hold(ax2,'on');
sel=[4 2 5];
for m=1:3
    k=sel(m); id=tags(k); p=pvRef(k); D=damp(k);
    data=simulate(mdl,p,D,dp,dt,9);
    t=data(:,1); f=data(:,2);
    assert(max(abs(f(t<1)-50))<1e-4,'Unexpected pre-step frequency drift.');
    writetable(array2table(data,'VariableNames',names),fullfile(out,"step_"+id+".csv"));
    ix=(1+round(1.25/dt)):round(.001/dt):(1+round(5/dt));
    u=t(ix)-1; y=f(ix)-50;
    options=optimset('TolX',1e-8,'TolFun',1e-16,'MaxIter',1500, ...
                     'MaxFunEvals',3000,'Display','off');
    [z,val,flag]=fminsearch(@(b) loss(b,u,y),[-1.5 3.7],options);
    assert(flag>0 && val<1e6);
    fitRows(m+1,:)={id,z(1),z(2)/(2*pi),-z(1)/norm(z),sqrt(val)};
    a=t>=.995 & t<=1.1; b=t>=1.2 & t<=7;
    plot(ax1,t(a),1e3*(f(a)-50),'DisplayName',id);
    plot(ax2,t(b),1e3*(f(b)-50),'DisplayName',id);
end
for ax=[ax1 ax2]
    xlabel(ax,'Time (s)'); ylabel(ax,'PCC deviation (mHz)'); legend(ax,'show');
end
writecell(fitRows,fullfile(out,'fit.csv'));
exportgraphics(fig,fullfile(out,'step.png'),'Resolution',180);
close(fig);
end

function dx=derivatives(x,p,D)
u=[x(:);p;D;.8]; dx=zeros(12,1);
for k=1:6
    dx(2*k-1:2*k)=mg_pair(k,u);
end
end

function data=simulate(mdl,p,D,dp,Ts,Tend)
in=Simulink.SimulationInput(mdl);
in=in.setVariable('x0',mg_init(p),'Workspace',mdl);
in=in.setVariable('Ppv',p,'Workspace',mdl);
in=in.setVariable('D',D,'Workspace',mdl);
in=in.setVariable('dP',dp,'Workspace',mdl);
in=in.setVariable('Ts',Ts,'Workspace',mdl);
in=in.setModelParameter('StopTime',num2str(Tend),'MaxStep',num2str(Ts,16));
out=sim(in);
logdata=out.get('mgLog');
t=logdata.Time(:); y=squeeze(logdata.Data);
if size(y,1)~=numel(t), y=y.'; end
expected=(0:round(Tend/Ts))'*Ts;
assert(size(y,2)==11 && numel(t)==numel(expected) && max(abs(t-expected))<1e-9, ...
    'Check the ZOH sample time and To Workspace settings.');
assert(all(isfinite(y),'all') && max(y(:,5:6),[],'all')<1e5/(sqrt(3)*400) ...
    && min(y(:,4))>380 && max(y(:,4))<420,'Invalid data or operating limits exceeded.');
data=[t y];
end

function val=loss(z,u,y)
s=z(1); w=z(2);
if s<=-20 || s>=0 || w<=.1 || w>=20
    val=1e6; return
end
r=exp(s*u);
M=[r.*cos(w*u) r.*sin(w*u) ones(size(u))];
val=mean((y-M*(M\y)).^2);
end
```
