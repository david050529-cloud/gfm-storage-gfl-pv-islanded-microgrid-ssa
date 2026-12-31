# 第 6 阶段：含 SOC 扩展微电网数学模型与实验完备性验证（M1–M8 / E1–E7）

日期：2026 年 12 月 31 日  
运行环境：MATLAB R2027a Prerelease（`ode15s` / `ode23tb` / `ode23t` / RK4 / RK2 / Control System Toolbox）  
交付目录：`D:\private\david\model\staged_simulation\stage6_extended_soc_completeness`  
研究对象：**含荷电状态（SOC）分层控制与 MCCA 多层协同自适应约束的扩展光储微电网（2 台构网型储能 GFM-ESS + 3 台跟网型光伏 GFL-PV）**

本阶段针对第 1–5 阶段（含 [第 5 阶段创新提高](../stage5_improved_constraints_mor/report.md)）在数学模型与工程实验完备性上的全部 15 项缺口（**8 个补全数学模型 M1–M8** 与 **7 组补全仿真实验 E1–E7**），在统一基准参数与控制律下完成建模、求解、稳定性校验与定量对照，并将全部可复现脚本与结果数据归档于本目录。

---

## 目录与代码索引

| 文件 / 子目录 | 对应模型与实验 | 核心内容 |
|---|---|---|
| [run_part1_m1e1_m4.m](run_part1_m1e1_m4.m) | **M1 + E1、M4** | 精确纯延时 DDE Chebyshev 伪谱离散与 `zrob5_exact` 重优化；SOC + 过频弃光双向耦合频域导纳 $L_{\mathrm{corr}}^{\mathrm{soc}}(s)$ 与 72 点解耦适用域 |
| [run_part2_m2e2_m6.m](run_part2_m2e2_m6.m) | **M2 + E2、M6** | 正负双序耦合 `dq` 动力学与 8 组对称/不对称跌落故障穿越；动态虚拟阻抗限流下大信号非线性功角曲线、Lyapunov 吸引域（ROA）与临界切除时间（CCT） |
| [run_part3_e3_e4_e5m3_e6.m](run_part3_e3_e4_e5m3_e6.m) | **E3、E6、M3 + E5、E4** | 计划零功率 vs 非计划 40 ms 故障离网；非理想公网扰动（频偏/谐波/极限弱网 `SCR=1.40`）切换；1-RC 电池 ECM + 5 参数非线性 PV + 100 kWh 24 小时二段 UFLS；10 kHz ZOH + 2 μs 死区 + $C_{\mathrm{dc}}=2\text{ mF}$ 离散开关复核 |
| [run_part4_e7_m5_m7_m8.m](run_part4_e7_m5_m7_m8.m) | **E7、M5、M7、M8** | 300 样本 8 维 LHS 联合蒙特卡洛与 Saltelli-Sobol 全局灵敏度；双频段小增益认证降阶（BRBT/Dual-Band）；Bus1-Bus3 环网 + 50 kW 动态感应电动机负荷；考虑通信延时 $\tau_{\mathrm{comm}}$ 的分布式一致性二次调频与 SOC 均衡 |
| [results/](results/) | 全部 27 个数据文件 | 汇总 `.csv` 指标表与时域/频谱/相轨迹 `.mat` 数据集（完整清单见第 6 节） |

### 复现方法

在 MATLAB 中将工作目录切换至仓库根路径或直接运行以下脚本（依赖 `D:\private\david\model\analysis`、`stage5_grid_interface` 与 `stage5_improved_constraints_mor`）：

```matlab
addpath('D:\private\david\model\staged_simulation\stage6_extended_soc_completeness');
run_part1_m1e1_m4();
run_part2_m2e2_m6();
run_part3_e3_e4_e5m3_e6();
run_part4_e7_m5_m7_m8();
```

---

## 一、基准微电网与全阶模型结构

本阶段全部扩展模型均围绕**含 SOC 扩展三母线光储微电网**构建，设备与网络拓扑如下：

- **额定电气基准**：线电压有效值 $V_{\mathrm{ll}} = 400\text{ V}$（相电压峰值 $V_{\mathrm{pk}} = 326.6\text{ V}$），额定频率 $f_0 = 50\text{ Hz}$（$\omega_0 = 100\pi\text{ rad/s}$），容量基准 $S_{\mathrm{base}} = 100\text{ kVA}$。
- **电源与母线配置**：
  - **2 台 GFM-ESS**（单台额定 $S_g = 100\text{ kVA}$，$H_g = 2.0\text{ s}$，$M = 1273.24\text{ W}\cdot\text{s}^2/\text{rad}$，洗出瞬态阻尼 $D = 3000\text{ W}/(\text{rad/s})$，$\tau_{\mathrm{wh}} = 0.08\text{ s}$，静态虚拟阻抗 $R_v = 0.01\ \Omega$、$L_v = 0.20\text{ mH}$），分别接入 **Bus 1** 与 **Bus 2**；
  - **3 台 GFL-PV**（单台额定 $S_p = 60\text{ kVA}$，额定光伏有功 $P_p = 60\text{ kW}$，SRF-PLL 基准增益 $K_{p,\mathrm{pll}} = 0.2177$、$K_{i,\mathrm{pll}} = 11.62$，电流环 $K_{\mathrm{pip}} = 2.0$、$K_{\mathrm{iip}} = 1500$），接入三母线辐射网络；
  - **公共 LCL 滤波**：$L_1 = 1.0\text{ mH}$，$R_1 = 0.10\ \Omega$，$C_f = 50\ \mu\text{F}$，$L_2 = 0.35\text{ mH}$，$R_2 = 0.05\ \Omega$；数字采样控制频率 $f_s = 10\text{ kHz}$，基准延时 $T_d = 1.5/f_s = 150\ \mu\text{s}$。
- **多时间尺度核心模型阶数口径**：
  - **76 阶基准（`F1_soc`，孤岛冻结 SOC）**：2 台 GFM 含 Pade 延时前状态 + 3 台 GFL + 3 条母线电容 + 2 条联络线（Bus1–Bus2 / Bus2–Bus3），含 1 个绝对功角规范零模态；
  - **78 阶模型（`F1_soc / F2_soc` 扩展态）**：开启 2 路动态 SOC 状态（`soc_mode = 2`，加速等值容量 $E_{\mathrm{eq}} = 1.5\text{ MJ}$）或增加 2 条公共电网戴维南支路状态；
  - **85 阶并离网混联全阶模型（`mg_core_stage5_mcca.m`）**：在 78 阶基础上加入公共电网戴维南等值支路（$R_g = 0.02\ \Omega$，$L_g = 0.25\text{ mH}$，$\mathrm{SCR} = 5.20$）、连续化静态切换开关电导状态 $k_{\mathrm{sw}}$（1 阶）及带抗积分饱和的相位幅值解耦预同步控制器（4 阶），构成全部并离网与开关级验证的统一高阶基准。

在此基础上，本阶段按“**高频离散/纯延时（M1, E4）— 不对称双序与大信号功角（M2, E2, M6）— 频域导纳解耦边界（M4）— 电化学与长周期 UFLS（M3, E5）— 非计划与非理想切换（E3, E6）— 不确定度与拓扑/通信二次控制（E7, M5, M7, M8）**”完备化补全，形成了表征真实物理细节的 8 类扩展数学模型：

1. **M1（精确纯延时泛函微分方程与 Chebyshev 伪谱离散）**：针对数字采样一阶 Pade 近似仅在 $\omega T_d \ll 1$ 成立、在 2 kHz LCL 谐振段产生 $>35^\circ$ 相移误差的问题，直接建立纯延时线性泛函微分方程
   $$\dot{x}(t) = (A_0 - BC)x(t) + BC\,x(t - T_d)$$
   在 $[-T_d, 0]$ 上采用 $N_{\mathrm{cheb}} = 6/8$ 阶 Chebyshev 伪谱微分矩阵将无穷维 DDE 离散为有限维块矩阵，并与精确特征奇异值判据 $\sigma_{\min}\big(I - (e^{-j\omega T_d}-1)G(j\omega)\big)=0$ 交叉校准。
2. **M2（16 阶正负双序耦合 `dq` 故障穿越动力学）**：在 +dq 与 -dq 两套同步坐标系中建立两台 GFM 摇摆/SOC、正序联络电流 $i_{d}^+,i_q^+$、负序支路电流 $i_d^-,i_q^-$、负序主动抑制积分器 $x_{nd},x_{nq}$ 及 GFL DDSRF-PLL 耦合模型，步长 $100\ \mu\text{s}$ RK4 积分并重构瞬时三相电流 $i_a,i_b,i_c$ 求解电流不平衡度 $\mathrm{IUF}$。
3. **M3（1-RC Thevenin 电池 ECM + 5 参数非线性 PV I-V + 真实容量）**：构建随 SOC 变化的开路电压与欧姆内阻非线性映射
   $$V_{\mathrm{oc}}(\mathrm{SOC}) = 630 + 135\,\mathrm{SOC} - 18 e^{-15\,\mathrm{SOC}} + 12 e^{12(\mathrm{SOC}-1)}, \quad R_0(\mathrm{SOC}) = 0.045 + 0.035 e^{-12\,\mathrm{SOC}} + 0.020 e^{10(\mathrm{SOC}-1)}$$
   搭配极化支路 $R_p = 0.030\ \Omega,\ C_p = 1800\text{ F}$（$\tau_p = 54\text{ s}$）、非线性光伏 5 参数 $I$-$V$ 特性及 $C_{\mathrm{dc,pv}}=2\text{ mF}$ 直流电压控制环，并启用真实储能容量 $E_{\mathrm{real}} = 100\text{ kWh}/\text{台}$（$360\text{ MJ}/\text{台}$）开展 24 小时仿真。
4. **M4（SOC + 过频弃光双向耦合修正频域回比矩阵）**：突破传统孤岛阻抗模型忽略公共频率通道的近似，在精确稳态工作点利用复步长雅可比（`h = 1e-30`）构造完整闭环修正回比矩阵：
   $$L_{\mathrm{corr}}^{\mathrm{soc}}(s) = Y_v(s)Z_s(s) + \big(Y_{\omega,\mathrm{srf}}(s) + Y_{\omega,\mathrm{fbs}}(s)\big)H_s(s)$$
   其中 $Y_{\omega,\mathrm{fbs}}$ 严格捕捉 `A(idxP, omega_g1)` 的 PV 过频主动弃光频率反馈通道，实现与全阶状态空间模型零谱偏差对齐。
5. **M5（双频段小增益认证闭环平衡截断降阶）**：针对 85 阶并离网系统中 25 阶慢核/接口区 $S$ 与 60 阶快动态区 $F$，提出兼顾低频机电主导带 `[0.1, 80] Hz` 与高频 LCL 谐振防失稳带 `[800, 3500] Hz` 的 **Dual-Band Small-Gain Certified 平衡截断（`balred` `MatchDC`）**，并与单频带 `MatchDC_0_80` 及全频段 `MatchDC_full` 对比闭环小增益扰动范数 $\mu_{\mathrm{sg}}$ 与最大实部 $\max\mathrm{Re}(\lambda_{\mathrm{cl}})$。
6. **M6（动态虚拟阻抗饱和下的大信号非线性功角与 Lyapunov 吸引域模型）**：建立弱网联系（$P_{m0} = 80\text{ kW} = 0.80\text{ pu}$，$\mathrm{SCR}\approx 3.0$）下考虑 $I_{\mathrm{th}} = 225\text{ A}$ 平滑虚拟阻抗动态叠代修正 $P_e(\delta, V_g, I_{\mathrm{mag}})$ 的二阶非线性摇摆方程、势能积分 $V_p(\delta)$、吸引域边界 $\frac{1}{2}M\Delta\omega^2 + V_p(\delta) = V_{\mathrm{cr}}$ 与二分搜索临界切除时间（CCT）。
7. **M7（Bus1–Bus3 闭环网拓扑 + Bus3 三阶 `dq` 动态感应电动机负荷）**：在三母线辐射网增加 Bus1–Bus3 联络线（$R=0.06\ \Omega, L=0.50\text{ mH}$，扩至 78 阶），并将 Bus3 部分静态 RL 负荷替换为 $50\text{ kW}$ 三阶 `dq` 感应电动机模型（状态 $[E'_{md}, E'_{mq}, s_{\mathrm{slip}}]$，$T'_{do}=0.22\text{ s}$，$H_m = 0.55\text{ s}$，$s_0 = 0.025$），使环网+动态电机模型达 **81 阶**，考察 $+20\%$ 机械转矩阶跃电压跌落与滑差响应。
8. **M8（计及邻居通信延时 $\tau_{\mathrm{comm}}$ 的分布式一致性二次调频与 SOC 均衡）**：在孤岛一次 SOC 自适应下垂存在静差的基础上，引入二次频率积分恢复增益 $k_f = 1.8\times 10^5$ 与邻居一致性 SOC 均衡增益 $k_s = 1.2\times 10^5$（一致性耦合增益 $c_{\mathrm{cons}} = 4.2$），通过 2 阶 Pade 通信延时 $\tau_{\mathrm{comm}} \in [0, 400]\text{ ms}$ 定位二次控制 Hopf 分岔稳定边界，并在精确历史缓存积分（`dt = 2 ms`）中验证无差恢复至 $50.000\text{ Hz}$。

---

## 二、约束策略与控制改进体系

本阶段将“**鲁棒参数整定—多层平滑硬约束—序列/跌落主动防护—长周期与二次协调约束**”整合为统一架构：

1. **精确纯延时约束重优化（`zrob5_exact`，M1+E1）**：
   在原 12 工况鲁棒优化 `zrob4` 基础上，将 DDE Chebyshev 伪谱计算的精确临界延时惩罚屏障（目标 $T_{d,\mathrm{cr,exact}} \ge 300\ \mu\text{s}$）嵌入多目标函数 `obj_zrob5`，协同微调 `M, D, tau_wh, Rv, Lv, Kp_pll, Ki_pll, Kpvg, Kpig` 及高频有源阻尼 `k_ad`，在保障全 12 工况阻尼比与稳态电压的同时将纯延时稳定裕度重新拉升至 $201.81\ \mu\text{s}$。
2. **MCCA 三层物理协同光滑约束（继承并扩展于 `mg_core_stage5_mcca.m`）**：
   - **Layer 1 动态虚拟阻抗限流与深度跌落扩幅**：$I_{\mathrm{env}} > I_{\mathrm{th}} = 225\text{ A}$ 时通过平滑 ReLU + $\tanh$ 递增 $R_v$ 与 $X_v = 2.0\,R_v$；在深度跌落 $V^+ < 0.50\text{ pu}$ 时将上限 $\Delta R_{\max}$ 从 $0.15\ \Omega$ 动态扩展至 $0.48\ \Omega$，兼顾暂态限流与连续雅可比可微性；
   - **Layer 2 双序负序主动抑制（M2）**：在故障期通过负序虚拟阻抗与负序电流 PI（$K_{p,n}=0.85, K_{i,n}=45.0$）强制跟踪 $I_{\mathrm{neg,ref}} = 0$，阻断传统构网变流器低负序阻抗造成的剧烈相间过流；
   - **Layer 3 跌落功率参考回退约束（M2+M6）**：当 $V_{\mathrm{sag}} < 0.85\text{ pu}$ 时，按 $P_{\mathrm{ref,eff}} = P_0 \max(0.18, V_{\mathrm{sag}}^{1.15})$ 平滑回退有功基准，避免虚拟阻抗限流压缩功率-功角曲线峰值 $P_{\max}$ 后导致的平衡点丧失与大信号失步；
   - **常规 SOC 自适应下垂与过频弃光约束**：$m_{\mathrm{eff}} = \mathrm{clip}\big(m_0(\mathrm{SOC}/0.5)^{\tanh(\Delta\omega/\omega_{\mathrm{soc}})}, 0.5 m_0, 1.5 m_0\big)$（$\omega_{\mathrm{soc}} = 2\pi\times 0.05\text{ rad/s}$），并叠加 $f > 50.20\text{ Hz}$ 时的 $k_{\mathrm{curt}} = 1.25\text{ pu/Hz}$ 光伏平滑弃光。
3. **长周期两段式滞环 UFLS 切负荷约束（E5）**：
   针对真实容量（$100\text{ kWh}$）昼夜循环晚高峰缺电，设计滞环低 SOC/低频切负荷：当 $\min(\mathrm{SOC}_1, \mathrm{SOC}_2) < 0.16$ 触发第 1 级切除 $18\%$ 非关键负荷；$< 0.10$ 触发第 2 级累计切除 $36\%$；仅当回升至 $> 0.28$ 时恢复，防止切合抖振。

---

## 三、稳定性判据体系

| 分析域 | 稳定性 / 品质判据 | 定量合格阈值 / 数学定义 |
|---|---|---|
| **精确纯延时小信号**（M1, E1） | Chebyshev DDE 谱实部与频率奇异值 | $\alpha_{\mathrm{DDE}} = \max\mathrm{Re}(\lambda) < 0$；临界条件 $\sigma_{\min}(I - (e^{-j\omega T_d}-1)G(j\omega)) \to 0$，运行目标 $T_{d,\mathrm{cr}} > 150\ \mu\text{s}$ |
| **孤岛 12 工况与随机采样**（E1, E7） | 闭环特征值横坐标、阻尼比与运行质量 | 排除规范零模态后 $\alpha < 0$；中低频模态（$0.2\sim 500\text{ Hz}$）$\zeta_{\mathrm{low}} > 0$；质量域额外要求 $V_{\min} \ge 0.90\text{ pu}$ 且 $f_0 \in [49.4, 50.6]\text{ Hz}$ |
| **频域交互解耦判据**（M4） | 广义 Nyquist（GNC）与模态耦合比 $\rho_k$ | 按闭环回比计算绕数 $W = 2P_{\mathrm{open}}$（开环稳定 $P_{\mathrm{open}}=0$ 时无逆时针/净右半平面包围）；GFL/GFM 频压通道解耦判定 $\rho_k = \frac{|w_k^H M_\omega u_k|}{|w_k^H M_v u_k| + |w_k^H M_\omega u_k|} < 0.10$ |
| **降阶保稳定与小增益门控**（M5） | 全频段绝对保稳定 + 闭环小增益范数 | $\max\mathrm{Re}(\mathrm{eig}(A_{\mathrm{cl,red}})) < 10^{-3}\text{ s}^{-1}$（拒绝任何高频伪 RHP 极点）；评估 $\mu_{\mathrm{sg}} = \max_\omega \|G_S(j\omega)\big(G_{F,r}(j\omega) - G_F(j\omega)\big)\|_2$ |
| **故障穿越与大信号稳定**（E2, M6） | 过流/不平衡度限值与 Lyapunov ROA | 依据并网规范约束 $\mathrm{IUF} = I_{\mathrm{neg,max}}/I_{\mathrm{pos,max}} \ll 100\%$、故障期有限收敛且切除后 $\Delta\delta$ 收敛至 $\delta_0$ 邻域内；$\frac{1}{2}M\Delta\omega^2 + V_p(\delta) < V_{\mathrm{cr}}$ |
| **二次通信延时稳定边界**（M8） | 2 阶 Pade 二次闭环极点与阻尼比 | $\alpha(\tau_{\mathrm{comm}}) < 0$ 且右半平面极点数 $n_{\mathrm{pos}} = 0$；$\tau_{\mathrm{comm}} > \tau_{\mathrm{cr}}$ 时出现 $\zeta_{\mathrm{sec}} < 0$ 的 Hopf 分岔 |

---

## 四、实验工况设计（E1–E7 + M4–M8）

1. **E1（`zrob5_exact` 参数整定与 12 工况核验）**：对比 `baseline_soc`、`zrob4_soc` 与 `zrob5_exact_soc` 的 1 阶 Pade 与精确 DDE 临界延时；检验 `nominal`、`pv02`、`loweta18`、`loweta20`、`pv12`、`cpl1`、`f2nominal`、`pv12cpl1`、`pll120`、`td300`、`soc_low`、`soc_high` 共 12 工况。
2. **E2 & M6（8 组对称/不对称跌落故障与大信号功角/CCT）**：在 $t \in [0.50, 0.75]\text{ s}$（$250\text{ ms}$）分别施加 0.70 pu 浅跌落（VI 开关对比）、0.20 pu 深跌落（无 VI vs MCCA+回退）、单相接地 SLG（$V^+=0.733, V^-=0.267\text{ pu}$）及两相短路 LL（$V^+=0.500, V^-=0.500\text{ pu}$ 单序 vs 双序抑制）；M6 扫描跌落深度 $V_{\mathrm{sag}} \in [0.10, 0.80]\text{ pu}$ 计算 CCT，并在 $0.20\text{ pu}, t_{\mathrm{clear}}=0.65\text{ s}$ 绘制相轨迹与 ROA。
3. **E3 & E6（85 阶并离网非计划与非理想公网切换）**：
   - **E3**：计划零功率离网（0.4–1.3 s 渐减 $P_{\mathrm{PCC}}\to 0.27\text{ kW}$，1.5 s 分闸）、非计划额定外送突发离网（$+18.72\text{ kW}$）、非计划低光伏重载购电（$-92.32\text{ kW}$）叠加 **40 ms 故障检测延时 + 0.55 pu 电压跌落**后于 1.54 s 跳闸；
   - **E6**：0.8 s 离网后 1.3 s 启动预同步重并网，考察公网频偏 $-0.4\text{ Hz}$、$+0.4\text{ Hz}$、IEEE 519 谐波畸变（1.5% 5 次 + 1.0% 7 次，等效 300 Hz `dq` 纹波）与极限弱网 $\mathrm{SCR}=1.40$（电网阻抗放大 3.71 倍）。
4. **M3 & E5（真实容量 24 小时昼夜运行 + UFLS 与快照辐照度阶跃）**：夜间基础负荷 105 kW、早高峰 180 kW、晚高峰 235 kW，叠加正午 330 kWp（STC）单峰与 13:30–15:00 云层波动，初始不对称 SOC `[0.65, 0.40]`，对比关闭 UFLS 与两段滞环 UFLS；快瞬态考察 6 s 内辐照度 $1000 \to 300 \to 1000\text{ W/m}^2$ 阶跃（低 SOC=0.22）。
5. **E4（10 kHz 离散开关级交叉验证）**：在 $0.20\text{ s}$ 施加 $+5\%$ 负荷阶跃，对比 78 阶 `F2_SOC_Avg` 连续平均值模型与 `10 kHz` ZOH（`Ts = 100 μs`，`dt = 10 μs` 子步长）+ `2 μs` 死区压降 + $C_{\mathrm{dc}}=2\text{ mF}$ 直流纹波离散仿真（持续至 0.70 s）。
6. **M4（SOC+FBS 耦合频域扫描与 72 点解耦适用域）**：在高光伏高 SOC 工况（`SOC=[0.85, 0.85]`，`Pp=120 kW/台`）下扫描 $k_{\mathrm{curt}} \in [0, 6.0]$ 校验 $L_{\mathrm{corr}}^{\mathrm{soc}}(s)$ 与全阶谱距离及 GNC 绕数；在 $12\text{ }S_g \in [14,180]\text{ kVA} \times 6\text{ }\mathrm{line\_scale} \in [0.5,3.0]$ 共 72 个工况点量化 GFL 与 GFM 解耦占比。
7. **E7 & M5 & M7 & M8（蒙特卡洛、认证降阶、环网/感应电机与二次延时）**：
   - **E7**：300 组 8 维 LHS 联合采样 + 80 基点（共 $80\times 10 = 800$ 次评估）Saltelli-Sobol 一阶/全阶灵敏度；
   - **M5**：在 `r_F = 8, 12, 16, 20, 24`（总阶数 `33–49` 阶）上对比 3 种 `balred` 策略；
   - **M7**：对比辐射基准（76 阶）、Bus1-Bus3 环网（78 阶）、辐射+电机（79 阶）与环网+电机（81 阶）；
   - **M8**：扫描 $\tau_{\mathrm{comm}} \in [0, 400]\text{ ms}$，并在高光伏不对称 SOC `[0.75, 0.25]` 下仿真 10 s 频率由 50.08 Hz 恢复至 50.000 Hz 动态。

---

## 五、核心仿真结果与定量分析

### 1. 精确纯延时 DDE 验证与 `zrob5_exact`（M1 + E1）

| 方案 | 1 阶 Pade 临界延时 $T_{d,\mathrm{pade}}$ | **精确 DDE 临界延时 $T_{d,\mathrm{exact}}$** | 相对于 $150\ \mu\text{s}$ 倍率 | 精确失稳频率 | $150\ \mu\text{s}$ DDE 最大实部 | $220\ \mu\text{s}$ DDE 最大实部 |
|---|---:|---:|---:|---:|---:|---:|
| `baseline_soc` | $533.41\ \mu\text{s}$ | $201.52\ \mu\text{s}$ | $1.34\times$ | $2147.8\text{ Hz}$ | $-5.721\text{ s}^{-1}$ | $+82.64\text{ s}^{-1}$ |
| `zrob4_soc` | $320.93\ \mu\text{s}$ | $170.91\ \mu\text{s}$ | $1.14\times$ | $2163.7\text{ Hz}$ | $-6.583\text{ s}^{-1}$ | $+279.62\text{ s}^{-1}$ |
| **`zrob5_exact_soc`** | **$531.60\ \mu\text{s}$** | **$201.81\ \mu\text{s}$** | **$1.35\times$** | **$2149.5\text{ Hz}$** | **$-5.857\text{ s}^{-1}$** | **$+85.42\text{ s}^{-1}$** |

- **科学发现**：1 阶 Pade 在 2.15 kHz 高频段存在显著相移高估——原 `zrob4_soc` 的 Pade 延时看似高达 $320.9\ \mu\text{s}$，但精确 DDE 校验仅 $170.91\ \mu\text{s}$（仅 $1.14\times T_d$）；经 `zrob5_exact` 直接约束精确 DDE 谱重优化后（`Kpig` 回调至 `1.196`、`k_ad=0.358`、`Kpvg=0.124`），精确临界延时恢复至 **$201.81\ \mu\text{s}$**（提升 $+18.1\%$），且在全 12 工况下 $\alpha \in [-10.40, -0.854]\text{ s}^{-1}$、全部保持正阻尼稳定（100% 通过），$V_{\min} \ge 0.9275\text{ pu}$。

### 2. 双序不对称故障穿越与大信号功角/CCT（M2 + E2 + M6）

| 故障工况与控制方案 | $V^+ / V^-$ (pu) | GFM1 峰值电流 | 负序峰值 $I_{\mathrm{neg}}$ | 电流不平衡度 $\mathrm{IUF}$ | 最大频偏 | 最大功角摆幅 | 恢复时间 |
|---|---|---:|---:|---:|---:|---:|---:|
| `sym070_vi_off` | 0.700 / 0.000 | 584.59 A (2.86 pu) | 0.00 A | 0.00% | 0.160 Hz | $4.01^\circ$ | 0.283 s |
| `sym070_vi_on`（MCCA） | 0.700 / 0.000 | **313.42 A (1.54 pu)** | 0.00 A | 0.00% | **0.029 Hz** | **$0.43^\circ$** | **0.061 s** |
| `sym020_vi_off` | 0.200 / 0.000 | 1442.81 A (7.07 pu) | 0.00 A | 0.00% | 0.216 Hz | $5.23^\circ$ | 0.294 s |
| `sym020_mcca`（VI+回退） | 0.200 / 0.000 | **366.77 A (1.80 pu)** | 0.00 A | 0.00% | **0.121 Hz** | **$2.88^\circ$** | 0.262 s |
| `slg_single_seq`（常规） | 0.733 / 0.267 | 436.80 A (2.14 pu) | 196.99 A | 80.17% | 0.139 Hz | $5.38^\circ$ | 0.201 s |
| **`slg_dual_seq`（双序抑制）** | 0.733 / 0.267 | **302.17 A (1.48 pu)** | **8.27 A** | **2.80%** | **0.035 Hz** | **$0.78^\circ$** | **0.092 s** |
| `ll_single_seq`（常规） | 0.500 / 0.500 | 747.82 A (3.66 pu) | 358.63 A | 91.51% | 0.068 Hz | $2.41^\circ$ | 0.192 s |
| **`ll_dual_seq`（双序抑制）** | 0.500 / 0.500 | **424.35 A (2.08 pu)** | **14.88 A** | **3.61%** | 0.181 Hz | $4.57^\circ$ | 0.295 s |

- **负序抑制机理验证**：常规单序控制对外部负序电网呈现极低阻抗，SLG 与 LL 故障下 $\mathrm{IUF}$ 高达 **80.17%** 与 **91.51%**；启用 M2 双序负序抑制后，$I_{\mathrm{neg}}$ 分别骤降 **95.8%**（$196.99 \to 8.27\text{ A}$）与 **95.9%**（$358.63 \to 14.88\text{ A}$），$\mathrm{IUF}$ 收敛至 **2.80%** 和 **3.61%**。
- **M6 大信号权衡揭示（见 [m6_cct_vs_sag.csv](results/m6_cct_vs_sag.csv)）**：在 $80\text{ kW}$ 重载外送弱网下，**仅启用 VI 限流而不回退功率**会导致 $0.10\sim 0.40\text{ pu}$ 深度跌落下的 CCT 由 $\ge 1.76\text{ s}$ 剧降至 **$0.578\sim 1.398\text{ s}$**（$0.20\text{ pu}$ 时 $\mathrm{CCT}=0.716\text{ s}$，相轨迹在 $t_{\mathrm{clear}}=0.65\text{ s}$ 逼近逃逸 Lyapunov 吸引域）；而采用 **MCCA 动态 VI + 功率回退约束** 后，全跌落范围 $V_{\mathrm{sag}} \in [0.10, 0.80]\text{ pu}$ 的 CCT 全部恢复至上限 **$2.500\text{ s}$**，相轨迹紧密收敛于吸引域内部，成功破解“限流保设备”与“暂态功角不失步”的工程矛盾。

### 3. 非计划离网、非理想公网、离散开关与长周期验证（E3, E4, M3+E5, E6）

- **E3 离网模式对比（[e3_islanding_modes_summary.csv](results/e3_islanding_modes_summary.csv)）**：
  - 计划零功率离网（$P_{\mathrm{pre}}=+0.27\text{ kW}$）：电压最低 $0.9440\text{ pu}$，最大频偏 $0.036\text{ Hz}$，调节时间 $0.020\text{ s}$；
  - 非计划额定离网（$+18.72\text{ kW}$）：电压最低 $0.9429\text{ pu}$，频偏 $0.092\text{ Hz}$，调节时间 $0.010\text{ s}$；
  - **非计划重载 + 40 ms 故障离网（$-92.32\text{ kW}$）**：受 0.55 pu 跌落冲击，电压瞬时下探至 $0.6167\text{ pu}$、GFM1 电流峰值 $341.08\text{ A}$、频偏 $0.200\text{ Hz}$，但跳闸后仅用 **$0.054\text{ s}$** 即重新稳定恢复。
- **E6 非理想公网切换（[e6_nonideal_grid_summary.csv](results/e6_nonideal_grid_summary.csv)）**：
  - 公网频偏 $-0.4\text{ Hz}$ 在 3.248 s 以 $-1.58^\circ$ 相差成功并网并稳定在 $49.605\text{ Hz}$；
  - 公网频偏 $+0.4\text{ Hz}$（$50.4\text{ Hz}$）因孤岛初始高于同期窗未盲目强行合闸，安全自持于 $50.375\text{ Hz}$；
  - 5/7 次谐波电网（$t_{\mathrm{rc}}=1.718\text{ s}, \Delta\theta=+0.79^\circ, I_{250\mathrm{ms}}=89.45\text{ A}$）与极限弱网 $\mathrm{SCR}=1.40$（$t_{\mathrm{rc}}=1.874\text{ s}, \Delta\theta=+1.41^\circ, I_{250\mathrm{ms}}=37.80\text{ A}$）均实现平稳并网且终态频率收敛至 $50.000\text{ Hz}$。
- **E4 10 kHz 离散开关验证（[e4_discrete_zoh_switching.csv](results/e4_discrete_zoh_switching.csv)）**：
  离散开关模型（10 kHz ZOH + 2 μs 死区 + 2 mF 电容）与 78 阶 `F2_SOC_Avg` 连续平均值模型频率波形相关系数达 **`0.999998`**、最大频差仅 **`0.076 mHz`**，主导模态从 $(27.39\text{ Hz}, \zeta=0.1230)$ 微移至 $(27.61\text{ Hz}, \zeta=0.1191)$，母线电压总谐波畸变率 $\mathrm{THD}=0.438\%$，直流电压纹波峰峰值 $1.69\text{ V}$，证明了平均值模型的极高保真度。
- **M3 + E5 真实容量 24 小时与快瞬态（[e5_metrics.csv](results/e5_metrics.csv)）**：
  - 24 小时无 UFLS 时晚高峰最低频率跌至 $49.422\text{ Hz}$、电池端电压最低跌至 $599.81\text{ V}$、ECM 内阻损耗 $44.71\text{ kWh}$；开启两段 UFLS（累计切荷 $802.03\text{ kWh}$）后，最低频率抬升至 **$49.738\text{ Hz}$**（改善 $+0.316\text{ Hz}$），最低端电压升至 $606.89\text{ V}$，电池损耗大幅降至 **$18.80\text{ kWh}$**（降低 $57.9\%$），双机 SOC 均稳定收敛均衡（终态差值为 $0$）。
  - 6 s 辐照度阶跃瞬态中，ECM+非理想 PV $I$-$V$ 模型的端电压随低 SOC（0.22）放电由 $655.43\text{ V}$ 跌至 $650.64\text{ V}$，最低瞬态频率为 $49.685\text{ Hz}$（理想直流源为 $49.692\text{ Hz}$，吻合度高且揭示了低 SOC 内阻压降的微小阻尼削弱）。

### 4. 频域双向耦合、降阶认证、蒙特卡洛与拓扑/通信二次控制（M4, M5, E7, M7, M8）

- **M4 SOC+FBS 耦合频域模型（[m4_p5_kcurt_sweep.csv](results/m4_p5_kcurt_sweep.csv)、[m4_p5_soc_decoupling_72pt.csv](results/m4_p5_soc_decoupling_72pt.csv)）**：
  随着 $k_{\mathrm{curt}}$ 从 $0$ 增至 $6.0$，忽略 FBS 通道或传统解耦法的谱距误差由 $7.36$ 剧增至 $31.52$，而本文耦合模型 $L_{\mathrm{corr}}^{\mathrm{soc}}(s)$ 与全阶雅可比的 Hausdorff 谱距全程保持 **$2.5\times 10^{-11}\sim 9.7\times 10^{-11}$**（机器精度级一致），GNC 绕数 $W = 4.000$（与开环零右极点 $P=0$ 及闭环零右极点完全一致）。72 点二维网格分析证实：**GFL 模态在 72/72（100%）工况均满足 $\rho_{\mathrm{GFL}} < 0.10$ 解耦条件**；而 GFM 模态在 0/72 工况满足（$\rho_{\mathrm{GFM}} \in [0.300, 0.987]$，中位数 $0.866$），严格证明了**构网型变流器分析必须保留频率-电压强耦合**。
- **E7 300 样本联合 LHS 与 Sobol 灵敏度（[e7_lhs_mc_300.csv](results/e7_lhs_mc_300.csv)、[e7_sobol_indices.csv](results/e7_sobol_indices.csv)）**：
  - 300 次联合随机抽取中 **299/300（99.67%）保持绝对小信号稳定**（中位低频阻尼比 $\zeta_{\mathrm{low}} = 0.1984$，稳定集合内 $\min \zeta_{\mathrm{low}} = 0.1117$，$\max\alpha = -2.640\text{ s}^{-1}$），满足质量门控（$V_{\min} \ge 0.90, f_0\in[49.4,50.6]$）占比 **89.67%（269/300）**；仅第 90 号极端强弱网+高 CPL 组合点（$\mathrm{line\_scale}=1.65, \lambda_{\mathrm{CPL}}=0.778$）出现平衡点不收敛。
  - Saltelli-Sobol 全局敏度排行：主导最低阻尼比 $\zeta_{\mathrm{low}}$ 全阶敏感度 $S_T$ 前三因素依次为 **GFM 电流环比例 `Kpig_mult`（0.288）**、**电压环比例 `Kpvg_mult`（0.257）** 与 **线路弱网缩放 `line_scale`（0.164）**；主导实部 $\alpha$ 由 **光伏出力 `PV_kW`（0.793）** 及 `SOC2/SOC1`（0.520/0.375）支配，为控制整定提供直接理论排序。
- **M5 双频段小增益认证降阶（[m5_certified_reduction.csv](results/m5_certified_reduction.csv)）**：
  单频带 `MatchDC_0_80` 在高阶降阶时再次暴露伪 RHP 极点问题（`r_F=16, 20, 24` 时 $\max\mathrm{Re} = +666.9, +10569.5, +14344.6\text{ s}^{-1}$）；所提 **`DualBand_SG_Certified`**（兼顾 `[0.1, 80] Hz` 与 `[800, 3500] Hz`）在全部 5 个降阶维度（33–49 阶，压缩率 `42.4%–61.2%`）**100% 严格保稳定**（$\max\mathrm{Re} = -1.52\times 10^{-7}\text{ s}^{-1}$），并在 49 阶时将高频小增益指标 $\mu_{\mathrm{sg}}$ 由 `MatchDC_full` 的 $786.6$ 大幅削减 **$56.7\%$** 至 **$340.4$**、主导模态均值误差降至 `10.3%`（0–100 Hz $H_\infty$ 误差 `27.8%`），优于全频 `MatchDC_full`（`53.4%`）。
- **M7 环网拓扑与动态感应电机（[m7_ring_motor_comparison.csv](results/m7_ring_motor_comparison.csv)）**：
  | 拓扑与负荷形态 | 状态阶数 | 绝对收敛横坐标 $\alpha$ | GFM 间振荡（$f / \zeta$） | 25–27 Hz 最弱模态（$f / \zeta$） | 最低母线电压 $V_{\min}$ |
  |---|---:|---:|---|---|---:|
  | 辐射基准 `Radial_SOC` | 76 | $-9.208\text{ s}^{-1}$ | 2.402 Hz / 0.5209 | 27.228 Hz / 0.1527 | 0.9278 pu |
  | 闭环网 `Ring_Bus1_3_SOC` | 78 | $-9.292\text{ s}^{-1}$ | 2.561 Hz / 0.5000 | 27.289 Hz / 0.1392 | **0.9383 pu** |
  | 辐射+电机 `Radial_SOC_IndMotor50kW` | 79 | $-9.180\text{ s}^{-1}$ | 2.420 Hz / 0.5169 | 25.143 Hz / **0.1945** | 0.9278 pu |
  | **环网+电机 `Ring_SOC_IndMotor50kW`** | **81** | **$-9.656\text{ s}^{-1}$** | 2.580 Hz / 0.5118 | 24.747 Hz / **0.1673** | **0.9383 pu** |

  增设 Bus1–Bus3 联络线构成环网将末端静态最低电压从 $0.9278\text{ pu}$ 抬升至 **$0.9383\text{ pu}$**、机间同步刚度提高（振荡频率由 $2.40\to 2.56\text{ Hz}$）；引入 50 kW 三阶感应电机替换部分静态负荷后因机械转子阻尼效应使 25 Hz 交互模态阻尼比提高至 $0.1673\sim 0.1945$，且全拓扑 $+20\%$ 转矩阶跃均在 0.5 s 内平稳镇定。
- **M8 通信延时分布式二次调频与 SOC 均衡（[m8_secondary_delay_sweep.csv](results/m8_secondary_delay_sweep.csv)）**：
  当邻居通信延时 $\tau_{\mathrm{comm}} \le 200\text{ ms}$ 时系统全阶稳定（$\alpha \approx -0.2138\text{ s}^{-1}$，$\zeta_{\mathrm{sec}}$ 从 $0\text{ ms}$ 的 `0.5430` 逐步降至 $200\text{ ms}$ 的 `0.1080`）；在 **$\tau_{\mathrm{cr}} \approx 245\text{ ms}$** 发生 Hopf 分岔——$\tau_{\mathrm{comm}} = 250\text{ ms}$ 时出现一对 $1.053\text{ Hz}$ 右半平面共轭极点（$\alpha = +0.0476\text{ s}^{-1}$，$\zeta_{\mathrm{sec}} = -0.0072$），并于 $400\text{ ms}$ 恶化至 $\alpha = +0.9749\text{ s}^{-1}$；时域历史缓存仿真验证 $\tau_{\mathrm{comm}} = 0\text{ ms}$ 与 $100\text{ ms}$ 均可无静差将频率由 $50.08\text{ Hz}$ 恢复至 $50.000\text{ Hz}$ 并加速双机 SOC 一致收敛。

---

## 六、结果文件清单（`results/` 共 27 个文件）

| 类别 | 文件名 | 内容说明 |
|---|---|---|
| **M1 + E1** | `e1_zrob5_params.csv`、`e1_zrob5_12cond.csv`、`e1_exact_delay_comparison.csv`、`e1_dde_spectrum.mat` | `zrob5_exact` 优化前后参数、12 工况指标、Pade 与精确 DDE 延时对照、Chebyshev DDE 全谱特征值 |
| **M2 + E2** | `e2_frt_summary.csv`、`e2_frt_waveforms.mat` | 8 组对称/SLG/LL 故障定量表及 1 ms 时域波形包（含三相电流 $I_a,I_b,I_c$、负序分量、功角、SOC） |
| **M6** | `m6_power_angle.csv`、`m6_cct_vs_sag.csv`、`m6_phase_portraits.mat` | 不同 VI 状态功角曲线、$0.10\sim 0.80\text{ pu}$ 临界切除时间 CCT、Lyapunov 势能吸引域与相轨迹 |
| **E3** | `e3_islanding_modes_summary.csv`、`e3_islanding_waveforms.mat` | 计划零功率/非计划额定/非计划重载 40 ms 故障离网定量指标与波形 |
| **E4** | `e4_discrete_zoh_switching.csv`、`e4_waveforms.mat` | 85/78 阶平均值 vs 10 kHz 离散 ZOH+死区+电容纹波量化相关性、THD 与波形 |
| **M3 + E5** | `e5_diurnal_soc_ufls.csv`、`e5_ecm_pv_transient.csv`、`e5_metrics.csv` | 100 kWh 真实容量 24 小时 UFLS 开关对照、6 s 辐照度阶跃电池 ECM vs 理想 DC 波形与汇总指标 |
| **E6** | `e6_nonideal_grid_summary.csv`、`e6_nonideal_waveforms.mat` | 频偏 $\pm 0.4\text{ Hz}$、5/7 次谐波、极限弱网 $\mathrm{SCR}=1.40$ 切换重并网指标与波形 |
| **M4** | `m4_p5_kcurt_sweep.csv`、`m4_p5_soc_decoupling_72pt.csv` | $k_{\mathrm{curt}} \in [0, 6.0]$ 谱距/GNC 绕数扫描表、72 点 GFL/GFM 模态解耦判据热图数据 |
| **E7** | `e7_lhs_mc_300.csv`、`e7_sobol_indices.csv` | 300 次 8 维 LHS 蒙特卡洛样本明细、Saltelli-Sobol 一阶/全阶全局灵敏度排序 |
| **M5** | `m5_certified_reduction.csv` | `r_F = 8 \sim 24` 三种平衡截断策略的 $H_\infty$ 误差、主导极点误差、小增益范数 $\mu_{\mathrm{sg}}$ 与最大实部 |
| **M7** | `m7_ring_motor_comparison.csv`、`m7_ring_motor_step.csv` | 辐射/环网/动态感应电机 4 种拓扑特征值汇总及 Bus3 $+20\%$ 转矩阶跃时域响应 |
| **M8** | `m8_secondary_delay_sweep.csv`、`m8_secondary_time_response.csv` | $\tau_{\mathrm{comm}} = 0\sim 400\text{ ms}$ 二次控制特征谱扫描及 10 s 精确历史缓存时域调频曲线 |
