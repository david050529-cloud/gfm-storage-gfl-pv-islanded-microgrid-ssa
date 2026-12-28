# 孤岛 GFM 储能—GFL 光伏微电网小信号建模方案与技术路线（V2.2 修订版）

> 依据：[islanded_gfm_gfl_small_signal_criteria.md](https://www.google.com/search?q=islanded_gfm_gfl_small_signal_criteria.md)
>
> 本次范围：仅完成数学模型推导、拓扑与全阶状态空间建模方案、分析方法和后续技术路线；不进行仿真建模，不给出未经计算的数值稳定边界。
>
> **V2.2 修订记录（线路阻抗口径明确与主网并/离网扩展）**：① 在单机对模型（§2.1/§2.2.5/§2.3.4）显式明确馈线串联阻抗 $(R_{\rm line},L_{\rm line})$ 与 LCL 网侧电感的合并口径及参数分列规则，并与多母线动态线路（§3.3.1）衔接；② 新增 §3.7“主网并入接口与并/离网灵活切换扩展模型”，给出并网开关 $s_{\rm grid}\in\{0,1\}$、主网联络支路动态方程（NET-GRID）、并/离网参考系与有效阶数切换规律（并网比孤岛规范化模型多 3 阶）、孤岛→并网主动预同步控制及并网→孤岛无缝脱出机制；③ 在 §3.2 通用阶数公式、§8.2 工况矩阵（新增 C7）与 §10.1 输入清单中同步纳入并/离网扩展接口。
>
> **V2.1 校核定稿记录**：修正了 3 处数学/控制理论问题（洗出滤波截止频率与相位超前极限方向、阻尼强度指标 $\Gamma_D(\omega_d)$ 实部有效阻尼因子与 $2M_g\omega_d$ 归一化、Routh-Hurwitz 三/四阶首项系数）；补充了 3 处建模细节（GFM 电压外环输出电流前馈与电容交叉解耦开关、F1/F2 中 GFL 恒流源与 MPPT 恒功率负电阻差异接口、孤岛修正阻抗中网络支路与电容旋转频率耦合项）；修正了 4 处交叉引用与符号规范（§2.1、§2.2.5/§3.4、§5.4、§7.3.1）。
>
> **V2 修订记录**：① 将原参数共线的 $D_g(\omega_g-\omega_0)$ 改为洗出滤波瞬态阻尼并增加状态 $x_{wh,g}$；② 增补 GFM 虚拟阻抗、F 层一阶 Padé 数字延时与可配置阶数公式；③ 增补孤岛基波频率动态参与的“频率—电流”端口修正阻抗框架；④ 增补储能充/放电双向工况、CPL 比例扫描和非单调 PLL 双边界；⑤ 增补多机共模/差模、奇异摄动与两机等效降阶桥梁及 GFM 电流/阻尼强度指标；⑥ 给出四个可落地创新点及其在 P5–P8 的嵌入位置。文中涉及他人工作的作者/年份均按需求方提供的文献线索标注，具体卷期、页码和原命题在正式投稿前须回查原文，不把线索当成本文已证实结论。

## 0. 总体对象与交付目标

研究对象为无大电网支撑的孤岛交流微电网：

* $m$ 台构网型储能变流器（GFM-ESS，VSG/下垂 + 电压电流双闭环）；

* $n$ 台跟网型光伏变流器（GFL-PV，SRF-PLL + 电流闭环）；

* 交流线路、母线、滤波器和本地负荷构成的网络；

* 小信号研究对象是某一稳态平衡点附近由小扰动引起的模态稳定性，不包括暂态功角首摆、频率最低点、RoCoF、低频减载等大扰动指标，也不将 EMT 中的保护动作当作小信号稳定判据。

先建立一台 GFM + 一台 GFL 的“单机对”基准模型，再将设备模型作为端口模块嵌入 $n,m$ 网络，得到全阶状态空间。建议采用三层模型体系：

1. **R 层：降阶解析模型**（低阶、保留慢模态、Routh-Hurwitz/显式判据）。

2. **F 层：全阶平均值状态空间模型**（本文核心，用于特征值、参与因子、灵敏度、稳定边界）。

3. **E 层：电磁暂态详细模型**（用于闭环验证和小扰动辨识，不用于直接推导解析判据）。

三层模型共享同一套符号、基准值、坐标约定和工况定义。

## 1. 约定、符号与基本支路方程

### 1.1 相量/空间矢量与功率约定

设三相平衡正序，采用峰值不变的复空间矢量

$$
\bar x(t)=\frac{2}{3}\left(x_a+x_b e^{j2\pi/3}+x_c e^{-j2\pi/3}\right)e^{-j\theta}, \qquad \bar x=x_d+j x_q.
$$

在任意 $dq$ 坐标系中：

$$
p=\frac{3}{2}\operatorname{Re}(\bar v\,\bar i^*) =\frac{3}{2}(v_d i_d+v_q i_q), \qquad q=\frac{3}{2}\operatorname{Im}(\bar v\,\bar i^*) =\frac{3}{2}(v_q i_d-v_d i_q).
$$

约定 $p>0$ 为设备向母线注入有功，$q>0$ 为设备向母线注入无功（感性负荷吸收 $q>0$）。所有电流正方向均为变流器流向母线；负荷电流正方向为母线流向负荷。此约定贯穿 GFM、GFL、网络和阻抗模型，避免后续符号混用。

### 1.2 旋转坐标系中的 RLC 方程

对以角速度 $\omega$ 旋转的 $dq$ 坐标系，电阻 $R$、电感 $L$ 的支路电流由“从首端 $a$ 流向末端 $b$”定义时：

$$
L\frac{d\bar i}{dt}=\bar v_a-\bar v_b-R\bar i-j\omega L\bar i.
$$

写成实分量（令 $\bar i=i_d+ji_q$）：

$$
\begin{aligned} L\dot i_d&=v_{ad}-v_{bd}-Ri_d+\omega Li_q,\\ L\dot i_q&=v_{aq}-v_{bq}-Ri_q-\omega Li_d. \end{aligned}
$$

电容 $C$ 上，电流正方向为流入电容正极：

$$
C\frac{d\bar v}{dt}=\bar i_C-j\omega C\bar v \quad\Longleftrightarrow\quad \begin{aligned} C\dot v_d&=i_{Cd}+\omega Cv_q,\\ C\dot v_q&=i_{Cq}-\omega Cv_d. \end{aligned}
$$

若用公共参考轴系 $\theta_s$ 表示各设备，设备局部轴系角度为 $\delta_k$，则同一矢量满足

$$
\bar x^{c}=e^{j\delta_k}\bar x^{k},\qquad \bar x^{k}=e^{-j\delta_k}\bar x^{c},
$$

其中上标 $c$ 为公共轴系，上标 $k$ 为设备/控制器轴系。该旋转关系是非线性来源，也是线性化后角度状态与网络电压、电流产生耦合的根源。

### 1.3 稳态公共轴系的选取

孤岛 GFM 无无穷大母线，一次调频允许稳态频率 $\omega_s$ 偏离额定 $\omega_0$。构造固定平衡点时，公共轴系应取为以实际稳态频率 $\omega_s$ 恒速旋转的坐标系，即 $\theta_s(t)=\omega_s t$。这样稳态相对角度 $\delta_k^*=\theta_k^*-\theta_s^*$ 为常数，才存在自治系统的定常平衡点。

* $\omega_s$ 本身由稳态功率平衡和 GFM 下垂/阻尼关系确定，是平衡点求解的未知量之一。

* 若采用二次调频把稳态频率恢复到 $\omega_0$，则 $\omega_s=\omega_0$。

* 即使固定了轴系转速，整体同步旋转仍具有平移不变性：所有 $\delta_k$ 和网络电压相角同加一个常数，物理状态不变。因此含绝对角度的全阶 Jacobian 必然多一个与全局相角平移对应的结构零特征值。

* 建议在特征值计算时做规范化：选一台 GFM 的角度作为相对角零点，删去其绝对角度状态（或加一个角度约束），只保留各设备相对于该参考的角度和频率；报告原全阶矩阵时将该零特征值标注为“坐标规范零模”，不得误判为不稳定。

## 2. 一台 GFM + 一台 GFL 的数学模型（单机对基准）

### 2.1 主接线与建模假设

采用单交流母线（PCC）孤岛系统：

* 一台 GFM-ESS 经自身 LCL 滤波器（$L_{1g},C_{fg},L_{2g}$）及馈线阻抗（$R_{{\rm line},g},L_{{\rm line},g}$）接 PCC，输出电压由 GFM 建立；

* 一台 GFL-PV 经自身 LCL 滤波器（$L_{1p},C_{fp},L_{2p}$）及馈线阻抗（$R_{{\rm line},p},L_{{\rm line},p}$）接同一 PCC，采用 dq 电流控制向 PCC 注入功率；

* **单机对线路阻抗处理口径**：在共 PCC 单母线拓扑中，若忽略馈线对地杂散电容，各设备至 PCC 的馈线串联阻抗可直接与 LCL 网侧支路合并为等效网侧参数 $R_{2k,{\rm eq}}=R_{2k}+R_{{\rm line},k}$、$L_{2k,{\rm eq}}=L_{2k}+L_{{\rm line},k}$（$k\in\{g,p\}$），**不增加状态阶数**；但在参数台账中须将滤波器 $(R_{2k},L_{2k})$ 与馈线 $(R_{{\rm line},k},L_{{\rm line},k})$ 分列登记，避免扫描线路阻抗或 $R/X$ 比时误改 LCL 谐振参数。若馈线较长需计及 $\pi$ 型对地电容，或存在多母线联络线，则直接按第 3.3.1 节（NET-L）建立独立线路状态；

* PCC 有并联母线滤波/支撑电容 $C_b$ 与动态 RL 负荷 $R_L,L_L$（星形等值的一相）；需要恒功率负荷时用第 2.4 节扩展；

* 两台变流器均为三相平衡平均值模型，PWM 开关动态用平均值代替；直流侧先采用理想恒压假设，保留直流电压环扩展（第 2.3.5 节）；

* 控制器在各自 $dq$ 轴系中实现，PI 在平衡点邻域不饱和；若以后分析限流/饱和边界，需采用分段线性化。

符号：GFM 用下标 $g$；GFL 光伏用下标 $p$。复变量带横线，实向量用加粗小写字母；例如 $\mathbf v_c=[v_{cd},v_{cq}]^T$。

### 2.2 GFM 储能变流器子模型

#### 2.2.1 状态变量

取 GFM 局部 $dq$ 坐标系，其角度为 $\theta_g$，相对公共轴系的角度为 $\delta_g=\theta_g-\theta_s$。为消除虚拟阻尼与一次调频的共线性，推荐的全阶 VSG 版 GFM 增加一个洗出滤波（高通）辅助状态 $x_{wh,g}$，共 **15 阶**：

$$
\mathbf x_g=
[\delta_g,\omega_g,P_{fg},Q_{fg},x_{wh,g},\xi_{vd},\xi_{vq},\xi_{id},\xi_{iq},
i_{Ld},i_{Lq},v_{cd},v_{cq},i_{od},i_{oq}]^T\in\mathbb R^{15}.
$$

其中：$\delta_g$ 相对角；$\omega_g$ 为 GFM 内电势角频率；$P_{fg},Q_{fg}$ 为低通测量功率；$x_{wh,g}$ 为洗出滤波阻尼的慢状态；$\xi_{vd},\xi_{vq}$ 为外环电压 PI 积分状态；$\xi_{id},\xi_{iq}$ 为内环电流 PI 积分状态；$i_L$ 为逆变器侧电感电流，$v_c$ 为滤波电容电压，$i_o$ 为变流器输出电流（经 $L_2,R_2$ 流向 PCC）。

原 V1 的 14 阶“无洗出 VSG 核心”仍作为最简核心 F0；正式研究虚拟惯量与阻尼独立作用时，基准升级为上述 15 阶含洗出 VSG。若采用纯一阶下垂 GFM 而不含虚拟惯量，则去掉 $\omega_g$ 动态并用代数下垂，只作为独立降阶模型；该情形不含独立的动态阻尼自由度，不与 15 阶 VSG 混用同一参数解释。

#### 2.2.2 角度、频率与有功—无功测量

$$
\boxed{\dot\delta_g=\omega_g-\omega_s.}
$$

静止/端口功率（在 GFM 自身 $dq$ 轴系中）：

$$
p_g=\frac{3}{2}(\bar v_{cg}\bar i_{og}^*)_{\rm Re}
=\frac{3}{2}(v_{cd}i_{od}+v_{cq}i_{oq}),
$$

$$
q_g=\frac{3}{2}(\bar v_{cg}\bar i_{og}^*)_{\rm Im}
=\frac{3}{2}(v_{cq}i_{od}-v_{cd}i_{oq}).
$$

低通测量滤波器：

$$
\boxed{\begin{aligned}
\tau_{Pg}\dot P_f&=p_g-P_f,\\
\tau_{Qg}\dot Q_f&=q_g-Q_f.
\end{aligned}}
$$

若仿真/EMT 口径取 PCC 功率而非变流器出口功率，只需把 $p_g,q_g$ 换成并网点 $v_b^{g},i_o$ 计算；两口径在稳态差滤波器 $L_2,R_2$ 的损耗，建模前应固定一种并保持一致。

#### 2.2.3 VSG 摇摆方程与 P–ω/Q–V 控制

取虚拟惯量 $M_g>0$（$M_g=2H_gS_g/\omega_0$，量纲 W·s²/rad）、瞬态阻尼系数 $D_g\ge0$、有功下垂系数 $m_g>0$（rad/(s·W)），并引入洗出滤波（washout）状态 $x_{wh,g}$，其截止角频率 $\omega_{hp}=1/\tau_{wh}>0$：

$$
\boxed{
\begin{aligned}
\tau_{wh}\dot x_{wh,g}&=(\omega_g-\omega_0)-x_{wh,g},\\
M_g\dot\omega_g
&=P_{0g}-P_{fg}-\frac{1}{m_g}(\omega_g-\omega_0)
-D_g\big[(\omega_g-\omega_0)-x_{wh,g}\big].
\end{aligned}}
\tag{GFM-1'}
$$

等价地，$\dot x_{wh,g}=\omega_{hp}(\Delta\omega_g-x_{wh,g})$，阻尼通道的频域传递为

$$
T_{D,g}(s)=\frac{\Delta T_{D,g}(s)}{\Delta\omega_g(s)}
=D_g\frac{s}{s+\omega_{hp}}.
$$

因此：稳态 $s=0$ 时 $x_{wh,g}^*=\omega_g^*-\omega_0$，阻尼转矩恒为 0，**稳态频差只由** $m_g$ **决定**，$P_{fg}^*=P_{0g}-(\omega_g^*-\omega_0)/m_g$；暂态时 $s\ne0$ 的虚拟阻尼独立可调。原 V1 的共线方程 $M_g\dot\omega_g=P_{0g}-P_{fg}-D_g\Delta\omega_g-\Delta\omega_g/m_g$ 仅作为未加洗出的特例并置 $x_{wh,g}$ 不起作用，不再作为主模型。$D_g$ 本身是转矩/功率阻尼，若需要转矩形式的 $D_{\rm torque}$ 需按 $\Delta\omega$ 与功率增益换算并在参数表登记。

物理解释：$P_{0g}-P_{fg}$ 为虚拟机械—电磁不平衡功率；一次调频项只承担稳态频差—有功静特性；$D_g(\Delta\omega_g-x_{wh,g})$ 只对频率变化率/振荡分量提供阻尼。应检查洗出时间常数与目标振荡频段的分离：在振荡角频率 $\omega_d$ 处有 $T_{D,g}(j\omega_d)=D_g\frac{\omega_d^2}{\omega_d^2+\omega_{hp}^2}+jD_g\frac{\omega_d\omega_{hp}}{\omega_d^2+\omega_{hp}^2}$，其相位始终为超前（$0^\circ\sim+90^\circ$）。若 $\omega_{hp}$ 过小（$\tau_{wh}$ 过大），在 $\omega_d$ 处退化为近似纯阻尼 $D_g$，但洗出极点靠近原点会导致稳态频率恢复拖尾变长；若 $\omega_{hp}$ 过大（$\tau_{wh}$ 过小），实部有效阻尼 $D_g\frac{\omega_d^2}{\omega_d^2+\omega_{hp}^2}\to0$、阻尼被严重削弱，且传递特性趋近纯微分并放大高频噪声。因此 $\omega_{hp}$（或 $\tau_{wh}$）也列为灵敏度参数。

无功—电压下垂给出内电势幅值指令：

$$
\boxed{V_g^*=V_{0g}+n_{qg}(Q_{0g}-Q_{fg}),\qquad n_{qg}>0.}
\tag{GFM-2}
$$

当 GFM 发出无功大于参考时端电压降低，符合感性网络的无功—电压静特性；虚拟阻抗及电压前馈的坐标补偿见下一小节。

#### 2.2.4 外环电压 PI 与内环电流 PI

在 GFM 自身轴系中令 d 轴定向于内电势指令。为在低压高 $R/X$ 孤岛网络中显式描述 $P\!-\!Q$ 耦合、功率解耦与阻抗重塑，在电压外环参考处加入虚拟阻抗

$$
Z_{v,g}=R_{v,g}+jX_{v,g},\qquad X_{v,g}=\omega_gL_{v,g},
$$

并由 GFM 输出电流 $\bar i_{og}=i_{od}+ji_{oq}$ 产生虚拟压降。定义经虚拟阻抗修正后的滤波电容电压参考：

$$
\boxed{
\bar v_{cg}^{*,v}=V_g^*-(R_{v,g}+j\omega_gL_{v,g})\bar i_{og},
}
\tag{GFM-VI}
$$

即实分量

$$
v_{cd}^{*,v}=V_g^*-R_{v,g}i_{od}+\omega_gL_{v,g}i_{oq},\qquad
v_{cq}^{*,v}=-R_{v,g}i_{oq}-\omega_gL_{v,g}i_{od}.
$$

这里同时保留了 d、q 两轴耦合项；只写 d 轴公式会遗漏 $v_{cq}^{*,v}$ 的 $-X_vi_{od}-R_vi_{oq}$ 项。$R_v,L_v$ 为常值时仅改变代数参考、不增加状态；若采用一阶低通虚拟阻抗、微分/暂态虚拟电感或自适应虚拟阻抗，则每增加一个一阶动态轴需增加相应状态。V1 的无虚拟阻抗模型是 $R_{v,g}=L_{v,g}=0$ 的特例。

外环电压误差为

$$
e_{vd}=v_{cd}^{*,v}-v_{cd},\qquad e_{vq}=v_{cq}^{*,v}-v_{cq}.
$$

PI 积分状态（在非饱和线性区）：

$$
\boxed{\dot\xi_{vd}=e_{vd},\qquad \dot\xi_{vq}=e_{vq}.}
$$

外环输出为逆变器侧电感电流指令：

$$
\boxed{
i_{Ld}^*=\operatorname{Sat}_{I_{\max}}\!\left(K_{pvg}e_{vd}+K_{ivg}\xi_{vd}+\gamma_{iff}i_{od}-\gamma_{cdec}\omega_gC_{fg}v_{cq}\right),\quad
i_{Lq}^*=\operatorname{Sat}_{I_{\max}}\!\left(K_{pvg}e_{vq}+K_{ivg}\xi_{vq}+\gamma_{iff}i_{oq}+\gamma_{cdec}\omega_gC_{fg}v_{cd}\right).
}
\tag{GFM-3}
$$

其中 $\gamma_{iff},\gamma_{cdec}\in\{0,1\}$ 分别为外环输出电流前馈与滤波电容交叉解耦开关（基准推荐取 1，以降低输出阻抗并抑制 $d\!-\!q$ 耦合；若研究纯 PI 电压环，令两者为 0 即可）。

内环误差：

$$
e_{id}=i_{Ld}^*-i_{Ld},\qquad e_{iq}=i_{Lq}^*-i_{Lq},
$$

$$
\boxed{\dot\xi_{id}=e_{id},\qquad \dot\xi_{iq}=e_{iq}.}
$$

内环 PI 输出加解耦/电压前馈后给出变流器平均输出电压指令：

$$
\boxed{
\begin{aligned}
v_{id}&=K_{pig}e_{id}+K_{iig}\xi_{id}
       +\gamma_{ff}v_{cd}-\gamma_{dec}\omega_gL_{1g}i_{Lq},\\
v_{iq}&=K_{pig}e_{iq}+K_{iig}\xi_{iq}
       +\gamma_{ff}v_{cq}+\gamma_{dec}\omega_gL_{1g}i_{Ld}.
\end{aligned}}
\tag{GFM-4}
$$

基准全阶模型取 $\gamma_{ff}=\gamma_{dec}=1$（带滤波电容电压前馈和电感交叉解耦）；若研究对象为纯 PI 无前馈，令两者为 0 即可。限幅器用带条件积分的饱和函数表示：

$$
\operatorname{Sat}_{[-U,U]}(u)=\operatorname{sat}(u),\qquad
\dot\xi=e\ \text{当且仅当}\ (|K_pe+K_i\xi|<U)\ \text{或}\ e\ \text{使输出退出饱和};\ \text{否则}\ \dot\xi=0.
$$

小信号线性化仅在未限幅平衡点使用 $\dot\xi=e$；如果主导失稳伴随限流/饱和切换，应采用分段线性化、Filippov/互补条件或混合系统分析，不能直接套用单一切空间 Jacobian。

#### 2.2.5 GFM 的 LCL 滤波器微分方程

在 GFM 自身旋转轴系（角速度 $\omega_g$，平衡点线性化时记 $\omega_g=\omega_s+\Delta\omega_g$）中：

$$
\boxed{
L_{1g}\frac{d\bar i_{Lg}}{dt}
=\bar v_{ig}-\bar v_{cg}-R_{1g}\bar i_{Lg}-j\omega_gL_{1g}\bar i_{Lg}.
}
$$

$$
\boxed{
C_{fg}\frac{d\bar v_{cg}}{dt}
=\bar i_{Lg}-\bar i_{og}-j\omega_gC_{fg}\bar v_{cg}.
}
$$

$$
\boxed{
L_{2g}\frac{d\bar i_{og}}{dt}
=\bar v_{cg}-\bar v_{bg}-R_{2g}\bar i_{og}-j\omega_gL_{2g}\bar i_{og},
\qquad \bar v_{bg}=e^{-j\delta_g}\bar v_b^c.
}
\tag{GFM-5}
$$

其中 $\bar v_{ig}=v_{id}+jv_{iq}$ 为平均桥臂电压，$\bar v_b^c$ 为公共轴系 PCC 电压；若计及设备至 PCC 的串联馈线阻抗，式中的 $R_{2g},L_{2g}$ 取等效网侧阻抗 $R_{2g,{\rm eq}}=R_{2g}+R_{{\rm line},g}$、$L_{2g,{\rm eq}}=L_{2g}+L_{{\rm line},g}$（GFL 侧式 (GFL-3) 的 $R_{2p},L_{2p}$ 同理）。上述三式展开为 6 个一阶实微分方程，是 GFM 的物理滤波状态；即使 GFM 控制退化为理想电压源，也保留 LCL 与网络动态，以覆盖高频谐振和宽频交互。

#### 2.2.6 F 层的数字控制延时（一阶 Padé 预留）

实际数字控制器存在采样、计算、PWM 零阶保持延时，等效 $T_d\approx1.5T_s$（具体系数由调制方式和采样时刻决定）。V1 的瞬时 F 层在 300 Hz–1.5 kHz 频段会高估相位裕度/阻尼。V2 在每个变流器的调制电压指令后预留一阶 Padé 全通延时模块：

$$
e^{-sT_d}\approx\frac{1-sT_d/2}{1+sT_d/2}
=-1+\frac{2}{1+sT_d/2}.
$$

令 $a_d=T_d/2>0$，对 $dq$ 两轴分别引入延时状态 $\mathbf x_{\tau g}=[x_{\tau d,g},x_{\tau q,g}]^T$。若 GFM-4 算出的电压指令为 $v_{id}^{\rm cmd},v_{iq}^{\rm cmd}$，则实际作用于 LCL 的平均桥臂电压为

$$
\boxed{
\begin{aligned}
a_d\dot x_{\tau d,g}&=-x_{\tau d,g}+v_{id}^{\rm cmd},&
v_{id}&=2x_{\tau d,g}-v_{id}^{\rm cmd},\\
a_d\dot x_{\tau q,g}&=-x_{\tau q,g}+v_{iq}^{\rm cmd},&
v_{iq}&=2x_{\tau q,g}-v_{iq}^{\rm cmd}.
\end{aligned}}
\tag{DELAY}
$$

GFL 的电压指令 $v_{idp}^{\rm cmd},v_{iqp}^{\rm cmd}$ 在送入其 LCL 前同样经过该模块，并以其 PLL 轴系为基准。每个变流器启用延时后增加 2 个实状态；记 $\epsilon_d\in\{0,1\}$ 为延时开关，则每台设备增加 $2\epsilon_d$ 阶。低频、低于约 200 Hz 的慢模态可先令 $\epsilon_d=0$ 作降阶/Routh 分析；涉及宽频阻抗、LCL 谐振或与 E2 对比时必须令 $\epsilon_d=1$。若一阶 Padé 在高频误差大，可升级为二阶 Padé（每个 dq 通道 2 个状态，共 +4 阶/设备）或显式 $e^{-sT_d}$ 离散延迟；$T_d$ 应作为不确定参数扫描，而不是固定唯一常数。

### 2.3 GFL 光伏变流器子模型（电流源型核心）

#### 2.3.1 状态变量

取 GFL 的 SRF-PLL 轴系角速度 $\omega_{pll}$、角度 $\theta_{pll}$、相对公共轴系角度 $\delta_p=\theta_{pll}-\theta_s$。核心 GFL（PQ/电流调度，直流侧恒压）共 10 阶：

$$
\mathbf x_p=
[\delta_p,\xi_{pll},\xi_{idp},\xi_{iqp},
i_{Ldp},i_{Lqp},v_{cdp},v_{cqp},i_{odp},i_{oqp}]^T\in\mathbb R^{10}.
$$

其中 $\xi_{pll}$ 为 PLL 积分状态，$\xi_{idp},\xi_{iqp}$ 为电流 PI 积分状态；其余 6 个为 GFL 的 LCL 状态。

#### 2.3.2 SRF-PLL 方程

PCC 电压旋转到 PLL 轴系：

$$
\bar v_b^{pll}=e^{-j\delta_p}\bar v_b^c=v_{bd}^{pll}+jv_{bq}^{pll}.
$$

标准 SRF-PLL（使 q 轴电压趋于 0）：

$$
\boxed{
\begin{aligned}
\dot\xi_{pll}&=v_{bq}^{pll},\\
\omega_{pll}&=\omega_0+K_{p,pll}\,v_{bq}^{pll}+K_{i,pll}\,\xi_{pll},\\
\dot\delta_p&=\omega_{pll}-\omega_s
=(\omega_0-\omega_s)+K_{p,pll}v_{bq}^{pll}+K_{i,pll}\xi_{pll}.
\end{aligned}}
\tag{GFL-1}
$$

稳态 $\theta_{pll}^*=\arg\bar v_b^*$（PLL d 轴对齐 PCC 电压），$v_{bq}^{pll,*}=0$，积分器稳态值满足 $\omega_{pll}^*=\omega_s$。

小信号口径：对 PLL 线性化时 $v_{bq}^{pll}$ 同时受网络电压幅值/相角和 PLL 角 $\delta_p$ 影响。后者产生 PLL 的同步负阻尼/负电导效应，是弱孤岛网络中的关键交互来源，必须在 Jacobian 中保留，不能用理想电压源代替 PCC。

#### 2.3.3 电流内环与调制

核心模型中取调度电流指令 $i_{Ldp}^*,i_{Lqp}^*$ 为常量（或由缓变功率外环给定）。需注意：当 $\epsilon_{dc}=0$（F0/F1/F2）且直接固定 $i_{Ldp}^*$ 为常量时，GFL 在母线电压扰动下表现为恒流源，会丢失光伏 MPPT 恒功率运行引入的负增量电阻效应；因此在研究弱网、低电压或高光伏渗透率失稳时，建议在 F1/F2 中预留恒功率电流指令接口 $i_{Ldp}^*=\frac{2P_{{\rm ref},p}}{3v_{bd}^{pll}}$（或附加有功/无功外环 PI），并与含直流电压环的 F3 模型交叉校核。电流误差

$$
e_{idp}=i_{Ldp}^*-i_{Ldp},\qquad
e_{iqp}=i_{Lqp}^*-i_{Lqp}.
$$

$$
\boxed{\dot\xi_{idp}=e_{idp},\qquad \dot\xi_{iqp}=e_{iqp}.}
$$

采用带前馈/解耦的 PI：

$$
\boxed{
\begin{aligned}
v_{idp}&=K_{pip}e_{idp}+K_{iip}\xi_{idp}
       +\gamma_{ffp}v_{cdp}-\gamma_{decp}\omega_{pll}L_{1p}i_{Lqp},\\
v_{iqp}&=K_{pip}e_{iqp}+K_{iip}\xi_{iqp}
       +\gamma_{ffp}v_{cqp}+\gamma_{decp}\omega_{pll}L_{1p}i_{Ldp}.
\end{aligned}}
\tag{GFL-2}
$$

同样，线性小信号基准取 $\gamma_{ffp}=\gamma_{decp}=1$；若研究无前馈/无解耦的 GFL，可令为 0。电压/电流限幅器在平衡点未饱和时不影响线性化，饱和时需要单独处理。

#### 2.3.4 GFL 的 LCL 微分方程

在 PLL 旋转轴系中：

$$
\boxed{
\begin{aligned}
L_{1p}\dot{\bar i}_{Lp}&=\bar v_{ip}-\bar v_{cp}-R_{1p}\bar i_{Lp}-j\omega_{pll}L_{1p}\bar i_{Lp},\\
C_{fp}\dot{\bar v}_{cp}&=\bar i_{Lp}-\bar i_{op}-j\omega_{pll}C_{fp}\bar v_{cp},\\
L_{2p}\dot{\bar i}_{op}&=\bar v_{cp}-\bar v_b^{pll}-R_{2p}\bar i_{op}-j\omega_{pll}L_{2p}\bar i_{op}.
\end{aligned}}
\tag{GFL-3}
$$

展开为 6 个实微分方程。GFL 注入 PCC 的电流回到公共轴系为

$$
\bar i_{op}^c=e^{j\delta_p}\bar i_{op}.
$$

#### 2.3.5 GFL 直流侧/PV 外环扩展

若后续要复现直流电压环、MPPT 与直流电容模态，在核心 10 阶上每台 GFL 增加状态：

$$
(v_{dc,p},\ \xi_{dc,p})
$$

其中 $v_{dc,p}$ 为直流母线电容电压，$\xi_{dc,p}$ 为直流电压 PI 积分状态。可取

$$
\boxed{
\begin{aligned}
C_{dc,p}v_{dc,p}\dot v_{dc,p}&=P_{pv,p}(v_{dc,p})-p_{pv,p}^{ac}-P_{loss,p},\\
e_{dc,p}&=v_{dc,p}-V_{dc,p}^*,\\
i_{Ldp}^*&=K_{p,dc}e_{dc,p}+K_{i,dc}\xi_{dc,p},\\
\dot\xi_{dc,p}&=e_{dc,p}.
\end{aligned}}
\tag{GFL-4}
$$

$P_{pv,p}(v_{dc})$ 为光伏阵列端口 $P\!-\!V$ 特性在运行点附近的函数（直接功率控制/MPPT 下垂等可替换该式），$p_{pv,p}^{ac}=\frac32\operatorname{Re}(\bar v_{cp}\bar i_{op}^*)$ 为交流输出功率。此时每台 GFL 由核心 10 阶增至 12 阶（若加测量功率滤波、直流斩波器/MPPT 状态则继续增加并逐项登记）。GFM 若也不采用理想直流恒压源，可类似增加 $v_{dc,g},\xi_{dc,g},i_{bat}$ 等状态；但为避免模型失焦，建议把 V1 最小核心 28 阶、含洗出 VSG 的 29 阶、含 Padé 延时的 33 阶及含直流/电池的扩展阶分版本报告；所有比较必须写明是否含洗出、延时、直流环三个开关。

### 2.4 PCC、网络与负荷（单机对）

公共轴系中，PCC 并联电容方程：

$$
\boxed{
C_b\frac{d\bar v_b^c}{dt}
=e^{j\delta_g}\bar i_{og}+e^{j\delta_p}\bar i_{op}-\bar i_L
-j\omega_sC_b\bar v_b^c.
}
\tag{PCC-1}
$$

动态 RL 负荷电流（从母线流向负荷）：

$$
\boxed{
L_L\frac{d\bar i_L}{dt}=\bar v_b^c-R_L\bar i_L-j\omega_sL_L\bar i_L.
}
\tag{LOAD-1}
$$

如果负荷为恒定功率 $S_L=P_L+jQ_L$，用一阶测量/电流响应表示为

$$
\boxed{
\bar i_L^*(t)=\frac{P_L-jQ_L}{\frac32\,(\bar v_b^c)^*},\qquad
\tau_L\frac{d\bar i_L}{dt}=\bar i_L^*(t)-\bar i_L.
}
\tag{LOAD-2}
$$

式 (LOAD-2) 含 $1/\bar v_b^*$，必须在平衡点线性化，其增量导纳体现恒功率负荷的负电阻特性；如果直接采用代数恒功率模型，则全阶方程变为微分—代数方程（DAE），应使用描述系统 $E\dot x=f(x,z)$ 或消去代数变量后再求 Schur 补 Jacobian。

### 2.5 单机对的全阶状态空间与阶数

合并得到单机对通用形式

$$
\mathbf x=[\mathbf x_g^T,\mathbf x_p^T,\mathbf v_b^c,\mathbf i_L]^T,\qquad
N_x=n_g+n_p+2+2.
$$

为消除版本歧义，定义 F 层的阶数族（虚拟阻抗 $R_v,L_v$ 为常值时不计状态；动态虚拟阻抗每轴另加一阶）：

| 版本 | GFM $n_g$ | GFL $n_p$ | 单机对总阶数 | 启用模块 | 
| ----- | ----- | ----- | ----- | ----- | 
| F0 最小核心 | 14 | 10 | 28 | 无洗出、无 Padé、无直流环 | 
| **F1 基准（推荐用于模态/解析）** | **15** | **10** | **29** | VSG 洗出阻尼 1 状态 | 
| **F2 宽频（推荐用于阻抗/延时对比）** | **17** | **12** | **33** | F1 + 每台变流器一阶 Padé dq 两轴 +2 | 
| F3 含 GFL 直流环 | 17 | 14 | 35 | F2 + 每台 GFL 的 $(v_{dc,p},\xi_{dc,p})$ +2 | 

若 GFM 用纯下垂代替 VSG，则为独立的 13 阶/台变体，单机对为 27 阶；若 GFM 再加直流母线/电池控制、动态虚拟阻抗、二阶 Padé 等，按第3.2节的可配置公式逐项累加。忽略 PCC 电容或动态负荷时必须改用 DAE/代数消元，不能简单继续按 ODE 阶数计数。后续所有“全阶”比较必须注明 F0/F1/F2/F3 中的哪一版。

将全部复方程展开为实分量，可写成

$$
\boxed{\dot{\mathbf x}=\mathbf f(\mathbf x,\mathbf u;\boldsymbol\rho),\qquad
\mathbf y=\mathbf g(\mathbf x,\mathbf u;\boldsymbol\rho),}
$$

其中 $\boldsymbol\rho$ 为参数向量，$\mathbf u$ 为外部小扰动输入（如负荷有功/无功、辐照/光伏功率、下垂参考等）。在平衡点 $(x_0,u_0)$：

$$
\mathbf f(x_0,u_0;\rho)=0,\qquad
\Delta\dot{\mathbf x}=A\Delta\mathbf x+B\Delta\mathbf u,\qquad A=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_0,\quad B=\left.\frac{\partial\mathbf f}{\partial\mathbf u}\right|_0.
$$

基准 F1 与宽频 F2 的计数对比如下（F1 每台为 GFM15/GFL10；F2 每台为 GFM17/GFL12，相对 F1 每台均 +2 延时状态）：

| 子模块 | 状态数 | 主要微分方程 | 
| ----- | ----- | ----- | 
| GFM VSG+洗出 | 15（F2 +2=17） | δ,ω；P/Q 滤波2；洗出1；电压PI2；电流PI2；LCL6；F2 加 Padé dq 2 | 
| GFL SRF-PLL+电流环 | 10（F2 +2=12） | δ\_pll,ξ\_pll；电流PI2；LCL6；F2 加 Padé dq 2 | 
| PCC 母线 | 2 | 母线电容 $v_{bd},v_{bq}$ | 
| 动态负荷 | 2 | RL 或一阶 CPL 电流 $i_{Ld},i_{Lq}$ | 
| **F1 / F2 合计** | **29 / 33** | ODE；若采用限幅分段则另记饱和子空间 | 

### 2.6 平衡点求解步骤（单机对）

平衡点不是简单把所有状态置零，而是必须求自治方程的定常解：

1. 设公共轴系角速度 $\omega_s$，令所有设备角加速度、电流/电压微分、PI 积分导数为零；所有稳态频率 $\omega_g=\omega_{pll}=\omega_s$。

2. 稳态 PLL 使 PCC 电压 q 分量 $v_{bq}^{pll}=0$，故 GFL 的 d 轴对齐 PCC 电压；GFL 电流内环 d/q 跟踪其调度值，给定 PLL 角/电压幅值即可求端口功率。

3. GFM 静态关系：洗出阻尼稳态为零，故 $x_{wh,g}^*=\omega_s-\omega_0$，$P_{fg}=P_{0g}-(\omega_s-\omega_0)/m_g$（不再含 $D_g$），$V_g^*=V_{0g}+n_{qg}(Q_{0g}-Q_{fg})$。若采用 V1 无洗出特例，才另用 $P_{fg}=P_{0g}-(D_g+1/m_g)(\omega_s-\omega_0)$。

4. 在相量域用牛顿法求母线电压相量、各变流器相对角、$\omega_s$ 和端口功率，使功率平衡/KCL 与上述下垂关系同时成立：

   $$
   F_{\rm ss}(\mathbf z_{\rm ss})=0,\qquad
   \mathbf z_{\rm ss}=[\omega_s,\{V_b,\phi_b\},\{\delta_k\},\{P,Q\}]^T.
   $$

   这是低维实数非线性方程组，可用阻尼牛顿/信赖域求解，不用时域仿真。

5. 由各稳态电压/电流反求滤波、PI 与延时状态：某 PI 输出稳态 $u_0=K_pe_0+K_i\xi_0$，误差 $e_0=0$ 时 $\xi_0=u_0/K_i$；GFM 电压外环在虚拟阻抗下满足 $v_{cd}=v_{cd}^{*,v}=V_g^*-R_{v,g}i_{od}+\omega_sL_{v,g}i_{oq}$、$v_{cq}=v_{cq}^{*,v}=-R_{v,g}i_{oq}-\omega_sL_{v,g}i_{od}$（无虚拟阻抗时退化为 $V_g^*,0$），且积分器稳态满足 $\xi_{vd}^*=(i_{Ld}^*-\gamma_{iff}i_{od}^*+\gamma_{cdec}\omega_sC_{fg}v_{cq}^*)/K_{ivg}$、$\xi_{vq}^*=(i_{Lq}^*-\gamma_{iff}i_{oq}^*-\gamma_{cdec}\omega_sC_{fg}v_{cd}^*)/K_{ivg}$，电流内环满足 $i_L=i_L^*$；PLL 稳态 $\xi_{pll}=(\omega_s-\omega_0)/K_{i,pll}$；Padé 延时在定常 dq 指令下 $x_{\tau d}=v_{id}^{\rm cmd},x_{\tau q}=v_{iq}^{\rm cmd}$。不要把所有积分器/滤波/延时状态初值零化。

6. 将所有状态、方程代入残差 $\|f(x_0,u_0)\|_\infty$ 检查，建议目标 $<10^{-10}$（按变量标幺量级），并检查 Jacobian 的条件数/秩；分别对 F0/F1/F2/F3 记录状态清单和残差。

### 2.7 GFM 纯下垂降阶变体

若本文的“构网型储能”最终采用一阶下垂而非 VSG：

$$
\omega_g=\omega_0+m_g(P_{0g}-P_{fg})\quad(m_g>0)
$$

并去掉状态 $\omega_g$，令 $\dot\delta_g=\omega_g-\omega_s$。这时每台 GFM 有 13 个状态，单机对 ODE 27 阶。若参数中同时有虚拟惯性/阻尼要求，则保留第 2.2 节 VSG 版。后续所有状态表以“所选模型族+参数口径”为准，不把两种模型混在同一 Jacobian 中。

## 3. $m$ 台储能 + $n$ 台光伏的通用数学模型

### 3.1 网络拓扑的图表示

设：

* 母线集合 $\mathcal B=\{1,\dots,N_B\}$；

* 交流支路集合 $\mathcal L=\{1,\dots,N_\ell\}$，第 $\ell$ 条支路首末端为 $a(\ell),b(\ell)$，参数 $R_\ell,L_\ell$（可扩展并联电容/变压器变比）；

* 有 $m$ 台 GFM，$g=1,\dots,m$，接入母线 $\beta(g)\in\mathcal B$；

* 有 $n$ 台 GFL，$p=1,\dots,n$，接入母线 $\beta(p)\in\mathcal B$；

* 动态负荷支路集合 $\mathcal Z$，接入母线 $\beta(z)$，先取 RL 或一阶 CPL 模型。

定义母线—支路关联矩阵 $\mathbf B\in\mathbb R^{N_B\times N_\ell}$，按“支路电流从首端流到末端”约定：

$$
B_{k\ell}=\begin{cases}
+1,&k=a(\ell),\\
-1,&k=b(\ell),\\
0,&\text{其他}.
\end{cases}
$$

则 $B^T\mathbf i_\ell$ 的第 $k$ 个分量为从母线 $k$ 经所有线路流出的净电流，KCL 中出现负号。

### 3.2 通用全阶状态向量与阶数公式

$$
\boxed{
\mathbf x=\big[
\mathbf x_{g,1}^T,\dots,\mathbf x_{g,m}^T,
\mathbf x_{p,1}^T,\dots,\mathbf x_{p,n}^T,
\{\mathbf v_{b,k}^c\}_{k=1}^{N_B},
\{\mathbf i_{\ell}^c\}_{\ell=1}^{N_\ell},
\{\mathbf i_{L,z}^c\}_{z\in\mathcal Z}
\big]^T.
}
$$

各子模块沿用第 2 节：

* 每台 GFM：V1 最小核心 14；推荐 $n_g=14+\epsilon_{wh}+2\epsilon_d+2\epsilon_{zv}$，其中 $\epsilon_{wh}=1$ 表示含洗出状态 $x_{wh,g}$，$\epsilon_d=1$ 表示含一阶 Padé 数字延时，$\epsilon_{zv}=1$ 表示采用动态虚拟阻抗（每个 dq 轴 1 阶）；静态 $R_v,L_v$ 不增加状态。推荐 F1 取 $n_g=15$、F2 取17；纯下垂变体独立取13；

* 每台 GFL：电流源型核心 $n_p=10$，计入延时/直流环后 $n_p=10+2\epsilon_d+2\epsilon_{dc}$，其中 $\epsilon_{dc}=1$ 表示含 $(v_{dc,p},\xi_{dc,p})$；F2 取12、F3取14；

* 每条线路：2 个 dq 电流状态；

* 每个有并联电容的母线：2 个 dq 电压状态；

* 每个动态负荷：2 个 dq 电流状态（RL 或一阶 CPL）。

因此通用可配置阶数为

$$
\boxed{
N_x=(14+\epsilon_{wh}+2\epsilon_d+2\epsilon_{zv})m
+(10+2\epsilon_{dc}+2\epsilon_d)n
+2N_B+2N_\ell+2|\mathcal Z|+2s_{\rm grid}+N_{\rm extra}.
}
\tag{ORDER}
$$

其中 $s_{\rm grid}\in\{0,1\}$ 为主网并网开关状态（孤岛模式 $s_{\rm grid}=0$；并网模式 $s_{\rm grid}=1$ 时新增主网联络支路 2 个 $dq$ 电流状态，详见 §3.7），$N_{\rm extra}$ 登记 GFM 直流母线/电池斩波器、MPPT、测量滤波、二阶 Padé 等逐项阶数。典型组合：F0（最小核心，所有 $\epsilon=0$）$N_x=14m+10n+\cdots$；**F1（推荐模态/Routh 基准，仅** $\epsilon_{wh}=1$**）**$N_x=15m+10n+\cdots$；**F2（宽频/延时，**$\epsilon_{wh}=\epsilon_d=1$**）**$N_x=17m+12n+\cdots$；**F3（再加 GFL 直流环，**$\epsilon_{wh}=\epsilon_d=\epsilon_{dc}=1$**）**$N_x=17m+14n+\cdots$。纯下垂变体 $13m+\cdots$。静态虚拟阻抗不改变阶数，动态虚拟阻抗已由 $2\epsilon_{zv}$ 计入。对完全对称、同参数的设备存在相同模态时，特征值可能重根，参与因子必须用子空间/群组参与率解释，不能只依赖单个特征向量的任意基。

### 3.3 通用网络方程

#### 3.3.1 线路支路

第 $\ell$ 条线路（公共轴系角速度 $\omega_s$）：

$$
\boxed{
L_\ell\frac{d\bar i_\ell^c}{dt}
=\bar v_{a(\ell)}^c-\bar v_{b(\ell)}^c-R_\ell\bar i_\ell^c-j\omega_sL_\ell\bar i_\ell^c.
}
\tag{NET-L}
$$

展开为 dq：

$$
\begin{aligned}
L_\ell\dot i_{\ell d}&=v_{a d}-v_{b d}-R_\ell i_{\ell d}+\omega_sL_\ell i_{\ell q},\\
L_\ell\dot i_{\ell q}&=v_{a q}-v_{b q}-R_\ell i_{\ell q}-\omega_sL_\ell i_{\ell d}.
\end{aligned}
$$

#### 3.3.2 母线并联电容/KCL

对第 $k$ 个母线，$\mathcal G_k=\{g:\beta(g)=k\}$、$\mathcal P_k=\{p:\beta(p)=k\}$、$\mathcal Z_k=\{z:\beta(z)=k\}$：

$$
\boxed{
C_k\frac{d\bar v_{b,k}^c}{dt}
=\sum_{g\in\mathcal G_k}e^{j\delta_g}\bar i_{og}
+\sum_{p\in\mathcal P_k}e^{j\delta_p}\bar i_{op}
-\sum_{z\in\mathcal Z_k}\bar i_{L,z}
-\left(B^T\bar{\mathbf i}_\ell\right)_k
-j\omega_s C_k\bar v_{b,k}^c.
}
\tag{NET-KCL}
$$

其中 $(B^T\bar i_\ell)_k=\sum_{\ell}B_{k\ell}\bar i_\ell^c$。若某母线无并联电容，令 $C_k=0$，该式变为代数 KCL 约束，系统成为半显式 DAE；不建议为凑 ODE 随意加小电容而不检查其高频模态敏感性。实际建模应把真实母线电容/滤波电容参数或采用 DAE 描述系统。

#### 3.3.3 负荷支路

RL 负荷 $z$：

$$
\boxed{L_{Lz}\dot{\bar i}_{Lz}=\bar v_{b,\beta(z)}^c-R_{Lz}\bar i_{Lz}-j\omega_sL_{Lz}\bar i_{Lz}.}
\tag{NET-RL}
$$

恒功率负荷 $S_{Lz}=P_{Lz}+jQ_{Lz}$：

$$
\boxed{\tau_{Lz}\dot{\bar i}_{Lz}=\frac{P_{Lz}-jQ_{Lz}}{\frac32(\bar v_{b,\beta(z)}^c)^*}-\bar i_{Lz}.}
\tag{NET-CPL}
$$

若要 Z 负荷（恒阻抗）不增加状态，可直接把其导纳并入母线 $C_k$ 或增加并联导体；若为异步电机/电力电子负荷，建议在扩展模型中按其实际外特性增加状态，不把它们都归为“静态恒功率”。

### 3.4 每台变流器的局部—公共轴系接口

对任意 GFM $g$：

$$
\bar v_{b}^{g}=e^{-j\delta_g}\bar v_{b,\beta(g)}^c,
\qquad
\bar i_{og}^{c}=e^{j\delta_g}\bar i_{og},
\qquad
\omega_g\text{（非线性状态量；平衡点线性化记 }\omega_g=\omega_s+\Delta\omega_g\text{）}.
$$

其 $n_g$ 个状态按照第 2.2 节以自身轴系写出（含洗出、Padé、动态虚拟阻抗的对应状态）；PCC 电压只在 LCL 的 $L_2$ 方程中以 $\bar v_b^g$ 出现。对 GFL $p$：

$$
\bar v_{b}^{pll,p}=e^{-j\delta_p}\bar v_{b,\beta(p)}^c,\qquad
\bar i_{op}^{c}=e^{j\delta_p}\bar i_{op}^{pll},\qquad
\omega_{pll}=\omega_0+K_{p,pll}v_{bq}^{pll}+K_{i,pll}\xi_{pll}.
$$

其 $n_p$ 个状态按第 2.3 节写出（可含 Padé、直流电压环状态）。该接口保证每台设备的局部控制器仍工作在自己的 PLL/VSG 轴系，同时网络在统一公共轴系中满足 KCL；这比把所有设备都强行写在同一个固定坐标系更便于处理多 PLL/多 VSG 的相对角度，也避免错误地忽略转动惯性的轴系转换项。

### 3.5 GFM 与 GFL 的通用模块化方程汇总

对每个 $g=1,\dots,m$，$\mathbf x_g\in\mathbb R^{n_g}$ 的独立子模型可抽象为

$$
\dot{\mathbf x}_g=\mathbf f_g(\mathbf x_g,\bar v_{b,\beta(g)}^c;\boldsymbol\rho_g),
\qquad
\bar i_{og}^c=\mathbf h_{ig}(\mathbf x_g,\delta_g).
$$

对每个 $p=1,\dots,n$：

$$
\dot{\mathbf x}_p=\mathbf f_p(\mathbf x_p,\bar v_{b,\beta(p)}^c;\boldsymbol\rho_p),
\qquad
\bar i_{op}^c=\mathbf h_{ip}(\mathbf x_p,\delta_p).
$$

网络的每个母线/线路/负荷状态写为前面显式方程。把各子模型联立，即得到第 3.2 节的全局非线性系统

$$
\boxed{\dot{\mathbf x}=\mathbf F(\mathbf x;\boldsymbol\rho).}
$$

该写法支持任意 $m,n$ 和任意接入位置；当 $m=1,n=1,N_B=1,N_\ell=0$ 时按阶数开关退化为第 2 节 F0 的28阶、F1的29阶、F2的33阶或F3的35阶单机对模型，可作为模型实现的第一道单元测试。验收时先用 F0 与 V1 逐项对齐，再逐次打开洗出、Padé、直流环开关，检查新增状态只引入预期的新模态/相位滞后。

### 3.6 不同设备数量下的典型拓扑

| 编号 | $(m,n)$ | 典型拓扑 | 主要新增模态/问题 | 
| ----- | ----- | ----- | ----- | 
| T1 | (1,1) | 单母线共 PCC | GFM 虚拟同步模态、GFL PLL 模态、LCL 谐振 | 
| T2 | (1,n) | 单 GFM 带多 GFL，共母线或链式馈线 | PLL×n 群组模态、PV 占比/接入位置、电流汇集对母线阻抗影响 | 
| T3 | (m,1) | 多 GFM 一 GFL | GFM 间有功/无功分配、相对功角模态、均流/环流 | 
| T4 | (m,n) | 多 GFM 多 GFL 环/辐射网络 | 多机相对模态、网络谐振、模态局部化/参与因子分散、对称重根 | 
| T5 | (m,n) 变拓扑 | 分段开关、源荷位置变化 | 结构变化引起拓扑模态、N-1 稳定性边界 | 

建议先做 T1 的解析与全阶一致性验证，再逐步增加 n、m，不直接跳到大规模网络。

### 3.7 主网并入接口与并/离网灵活切换扩展模型（V2.2 增补）

本课题以**孤岛运行（$s_{\rm grid}=0$）为核心主线**；若后续需要拓展研究微电网并入主电网以及并/离网灵活切换，可在不改动 GFM/GFL 底层设备模块的前提下，在公共并网母线 $k_{\rm pcc}\in\mathcal B$ 处增加“主网戴维南等值支路 + 并网开关 + 预同步模块”实现无缝兼容。

#### 3.7.1 主网戴维南等值与联络支路方程

设主电网等效为理想三相电压源 $\bar v_{\rm grid}^c$（额定角频率 $\omega_{\rm grid}=\omega_0$，幅值 $V_{\rm grid}$）串联等效电网/变压器阻抗 $(R_{\rm grid},L_{\rm grid})$，经静态并网开关（STS，状态 $s_{\rm grid}\in\{0,1\}$）接入母线 $k_{\rm pcc}$。约定联络线电流 $\bar i_{\rm grid}^c$ 正方向为由微网 PCC 流向主网：

* **并网模式（$s_{\rm grid}=1$）**：新增 2 个 $dq$ 电流状态 $\mathbf i_{\rm grid}^c=[i_{{\rm grid},d},i_{{\rm grid},q}]^T$，满足动态支路方程：

$$
\boxed{
L_{\rm grid}\frac{d\bar i_{\rm grid}^c}{dt}
=\bar v_{b,k_{\rm pcc}}^c-\bar v_{\rm grid}^c-R_{\rm grid}\bar i_{\rm grid}^c-j\omega_sL_{\rm grid}\bar i_{\rm grid}^c.
}
\tag{NET-GRID}
$$

  同时在母线 $k_{\rm pcc}$ 的 KCL 方程（NET-KCL）右端减去 $s_{\rm grid}\bar i_{\rm grid}^c$。此时主网侧短路比定义为 $\mathrm{SCR}_{\rm grid}=\frac{V_{\rm grid}^2}{|R_{\rm grid}+j\omega_0L_{\rm grid}|\cdot S_{\rm conv,total}}$，可通过调节 $(R_{\rm grid},L_{\rm grid})$ 覆盖强网到极弱网工况。

* **孤岛模式（$s_{\rm grid}=0$）**：支路断开，$\bar i_{\rm grid}^c\equiv 0$，从状态向量中剔除该 2 个状态，模型精确退化为原 V2.1 孤岛方程。

#### 3.7.2 并网与孤岛模式的参考轴系及有效阶数切换规律

两类运行模式在数学结构上存在本质差异，编程实现时必须显式区分：

| 对比维度 | 孤岛模式（$s_{\rm grid}=0$） | 并网模式（$s_{\rm grid}=1$） |
|---|---|---|
| **公共参考轴系** | 以一次调频后的实际稳态频率 $\omega_s$ 旋转（$\omega_s$ 随负荷/出力变化） | 由主网刚性钳位，$\omega_s\equiv\omega_{\rm grid}=\omega_0$，公共 $d$ 轴对齐主网电压（$\bar v_{\rm grid}^c=V_{\rm grid}+j0$） |
| **坐标规范零特征值** | 存在 1 个全局旋转平移零模；特征值计算须删去参考机 GFM-1 的 $\delta_1$ 进行规范化 | **无全局平移零模**；所有 GFM（含 GFM-1）相对主网的功角 $\delta_g=\theta_g-\theta_{\rm grid}$ 均为独立物理状态 |
| **有效非零状态阶数** | $N_x(s_{\rm grid}=0)-1$（规范化后） | $N_x(s_{\rm grid}=0)+2$，即比孤岛规范化模型**多 3 阶**（保留 $\delta_1$ +1 阶，联络线电流 +2 阶） |
| **频域阻抗退化关系** | 母线频率动态变化，须使用 §7.3.1 的“频率—电流”修正阻抗 $Y_\omega$ | 主网钳位频率（$\Delta\omega_{\rm ref}\equiv 0$），§7.3.1 增广阻抗自然退化为传统固定 SRF 阻抗 |

#### 3.7.3 灵活接入（主动预同步）与灵活脱出（无缝离网）机制

* **小信号分析与切换暂态的分层边界**：F 层小信号线性化分别针对 $s_{\rm grid}=0$（孤岛平衡点）与 $s_{\rm grid}=1$（并网平衡点）各自独立展开；开关合闸与分闸瞬间属于**拓扑突变引起的非光滑切换暂态过程**，不能用单平衡点线性化矩阵 $A$ 直接描述，须在 E 层（EMT）中验证。

* **灵活接入（孤岛 → 预同步 → 并网）**：孤岛下微网与主网存在频差、相角差与幅值差，直接合闸会引发严重冲击电流。须在参考机 GFM（或微网预同步控制器）外环增设使能开关控制的**主动预同步模块**（合闸前投入，合闸后斜坡退出）：

$$
\boxed{
\begin{aligned}
\Delta\omega_{\rm sync}&=\left(K_{p,\theta}+\frac{K_{i,\theta}}{s}\right)\sin(\theta_{\rm grid}-\theta_{\rm pcc}),\\
\Delta V_{\rm sync}&=\left(K_{p,V}+\frac{K_{i,V}}{s}\right)(V_{\rm grid}-V_{\rm pcc}),
\end{aligned}}
\tag{PRE-SYNC}
$$

  将 $\Delta\omega_{\rm sync}$、$\Delta V_{\rm sync}$ 分别叠加至 GFM 频率参考与电压幅值参考 $V_g^*$（或经平滑限幅作用于功率参考）。当开关两侧满足同期判据（如 $|\Delta V|<2\%$、$|\Delta f|<0.05\text{ Hz}$、$|\Delta\theta|<2^\circ$）时闭合 $s_{\rm grid}=0\to1$，随后平滑退出预同步修正量，切入并网功率调度。

* **灵活脱出（并网 → 孤岛）**：得益于 GFM-ESS 的电压源自同步外特性（VSG 摇摆与下垂），底层双环控制**无需切换结构**即可实现无缝离网：
  * **计划离网**：先调整 GFM 功率参考 $(P_{0g},Q_{0g})$ 使联络线潮流 $P_{\rm grid},Q_{\rm grid}\to0$，再分闸 $s_{\rm grid}=1\to0$，几乎无暂态冲击；
  * **非计划离网**：带联络线潮流直接分闸，功率缺额瞬间由 GFM-ESS 虚拟惯量、洗出阻尼与一次调频自主承接，在 E 层重点校核电流限幅、频率/电压跌落及离网后进入新孤岛平衡点的小信号收敛性。

## 4. 全阶线性化与状态矩阵的构造方法

### 4.1 平衡点

对给定参数 $\boldsymbol\rho$ 和工况（负荷视在功率/功率因数、PV 出力、GFM 台数/容量、下垂参考、线路投切）：

$$
\mathbf F(\mathbf x_0;\boldsymbol\rho)=0
$$

与单机对相同，需联合求稳态频率 $\omega_s$（或由二次调频固定）、网络潮流、各设备相对角和 PI 积分器稳态值。对多机网络，推荐采用“相量域 Newton 预求解 + 全状态残差 Newton 抛光”的两阶段：

1. 相量潮流求母线电压、功率分配、$\omega_s$；

2. 用第 2.6 节反求各设备积分器/滤波器/LCL 稳态；

3. 用全阶残差迭代使各状态满足 $\mathbf F=0$。

### 4.2 旋转项与角度耦合的线性化

以 GFM 输出电流到公共轴系为例：

$$
\bar i_{og}^{c}=e^{j\delta_g}\bar i_{og}.
$$

小的增量记为 $\Delta\delta_g,\Delta\bar i_{og}$。则

$$
\Delta\bar i_{og}^{c}
=e^{j\delta_g^*}\left(\Delta\bar i_{og}
+j\bar i_{og}^*\Delta\delta_g\right).
$$

在实 dq 向量形式中：

$$
\Delta\mathbf i_{og}^{c}
=R(\delta_g^*)\left[\Delta\mathbf i_{og}
+J\mathbf i_{og}^*\Delta\delta_g\right],\quad
R(\delta)=\begin{bmatrix}\cos\delta&-\sin\delta\\ \sin\delta&\cos\delta\end{bmatrix},\
J=\begin{bmatrix}0&-1\\1&0\end{bmatrix}.
$$

同理：

$$
\Delta\bar v_b^{g}=e^{-j\delta_g^*}\left(\Delta\bar v_b^c
-j\bar v_b^*\Delta\delta_g\right).
$$

这些项使 GFM 的 $\delta_g$、GFL 的 $\delta_p$ 与 PCC 电压、输出电流产生交叉耦合，是 GFM–GFM、GFM–GFL、GFL–GFL 功角/同步交互的核心 Jacobian 块，禁止在手工推导中把 $e^{j\delta}$ 当作常数。

### 4.3 功率/控制环节的增量形式

GFM/GFL 的功率测量增量（以 GFM 为例）：

$$
\Delta p_g=\frac32\left(
i_{od}^*\Delta v_{cd}+v_{cd}^*\Delta i_{od}
+i_{oq}^*\Delta v_{cq}+v_{cq}^*\Delta i_{oq}\right),
$$

$$
\Delta q_g=\frac32\left(
i_{od}^*\Delta v_{cq}+v_{cq}^*\Delta i_{od}
-i_{oq}^*\Delta v_{cd}-v_{cd}^*\Delta i_{oq}\right).
$$

因此

$$
\tau_{Pg}\Delta\dot P_f=\Delta p_g-\Delta P_f,\quad
\Delta V_g^*=-n_{qg}\Delta Q_f.
$$

洗出滤波与摇摆方程的增量（$\omega_{hp}=1/\tau_{wh}$）：

$$
\Delta\dot x_{wh,g}=\omega_{hp}\big(\Delta\omega_g-\Delta x_{wh,g}\big),
$$

$$
M_g\Delta\dot\omega_g=-\Delta P_{fg}
-\left(\frac{1}{m_g}+D_g\right)\Delta\omega_g
+D_g\Delta x_{wh,g}.
$$

可见 $D_g$ 只通过 $\Delta\omega_g$ 与 $\Delta x_{wh,g}$ 之差起作用，与 $1/m_g$ 的静态通道在传递函数上分别为 $D_gs/(s+\omega_{hp})$ 与常数 $1/m_g$，不再共线；在低频 $s\to0$ 时阻尼通道趋零。

静态虚拟阻抗下的电压参考增量（保留 $\omega_g$ 变化对 $X_v=\omega_gL_v$ 的乘积项）：

$$
\begin{aligned}
\Delta v_{cd}^{*,v}&=\Delta V_g^*-R_{v,g}\Delta i_{od}+\omega_sL_{v,g}\Delta i_{oq}
+L_{v,g}i_{oq}^*\Delta\omega_g,\\
\Delta v_{cq}^{*,v}&=-R_{v,g}\Delta i_{oq}-\omega_sL_{v,g}\Delta i_{od}
-L_{v,g}i_{od}^*\Delta\omega_g.
\end{aligned}
$$

PI 在未饱和区：

$$
\begin{aligned}
\Delta i_{Ld}^*&=K_{pvg}\Delta e_{vd}+K_{ivg}\Delta\xi_{vd}+\gamma_{iff}\Delta i_{od}-\gamma_{cdec}\big(\omega_sC_{fg}\Delta v_{cq}+C_{fg}v_{cq}^*\Delta\omega_g\big),\\
\Delta i_{Lq}^*&=K_{pvg}\Delta e_{vq}+K_{ivg}\Delta\xi_{vq}+\gamma_{iff}\Delta i_{oq}+\gamma_{cdec}\big(\omega_sC_{fg}\Delta v_{cd}+C_{fg}v_{cd}^*\Delta\omega_g\big),
\end{aligned}
\qquad \Delta e_{vd}=\Delta v_{cd}^{*,v}-\Delta v_{cd},\quad \Delta e_{vq}=\Delta v_{cq}^{*,v}-\Delta v_{cq},
$$

其余 PI 轴同理。若启用一阶 Padé，其增量状态满足

$$
a_d\Delta\dot x_{\tau d}=- \Delta x_{\tau d}+\Delta v_{id}^{\rm cmd},\quad
\Delta v_{id}=2\Delta x_{\tau d}-\Delta v_{id}^{\rm cmd},
$$

q 轴及 GFL 同理。若启用动态虚拟阻抗（如 $\tau_v\dot{\bar z}_v=-\bar z_v+\bar z_{v0}$ 或高通瞬态虚拟电感），必须将其内部状态纳入 $A$ 并对 $\Delta e_{vd},\Delta e_{vq}$ 添加相应偏导，不可只改静态代数项。

PLL 增量：

$$
\Delta v_{bq}^{pll}
=\operatorname{Im}\left[e^{-j\delta_p^*}
(\Delta\bar v_b^c-j\bar v_b^*\Delta\delta_p)\right],
$$

$$
\Delta\dot\delta_p=\Delta\omega_{pll}-\Delta\omega_s,\quad
\Delta\omega_{pll}=K_{p,pll}\Delta v_{bq}^{pll}+K_{i,pll}\Delta\xi_{pll},\quad
\Delta\dot\xi_{pll}=\Delta v_{bq}^{pll}.
$$

若公共轴系为固定 $\omega_s$（稳态值），$\Delta\omega_s=0$；若把 $\omega_s$ 当参数研究平衡点漂移，则在求平衡点/A 矩阵时保持其对该点常数。

### 4.4 全阶 Jacobian 的稀疏结构

全阶矩阵 $A$ 可按“设备—网络”分块：

$$
A=
\begin{bmatrix}
A_{gg} & 0 & A_{gv}\\
0 & A_{pp} & A_{pv}\\
A_{vg} & A_{vp} & A_{vv}
\end{bmatrix},
$$

其中 $A_{gg}=\operatorname{diag}(A_{g1},\dots,A_{gm})$、$A_{pp}=\operatorname{diag}(A_{p1},\dots,A_{pn})$ 为各设备局部自治 Jacobian；$A_{gv},A_{pv}$ 来自 PCC 电压旋转到设备轴系后的反馈；$A_{vg},A_{vp}$ 来自各设备输出电流旋转到公共轴系后对母线 KCL 的注入；$A_{vv}$ 为线路/母线电容/负荷网络 Jacobian；若线路和负荷也在公共轴系内互相耦合，则归入 $A_{vv}$。这种分块既可用于稀疏特征值计算，也是后续将阻抗模型和状态空间模型相互嵌入的接口。

### 4.5 线性化实现与独立校核

推荐不要完全依赖数值有限差分作为最终模型，优先采用以下两条独立路径：

1. **解析/自动微分**：手工写出每个微分方程的偏导，或使用前向模式自动微分/双数（dual number）对右端向量求 Jacobian；旋转项采用第 4.2 节解析公式。

2. **高精度中心差分校核**：

   $$
   A_{\cdot j}\approx \frac{f(x_0+h e_j)-f(x_0-h e_j)}{2h},
   \qquad h_j=\epsilon^{1/3}\max(1,|x_{0j}|),
   $$

   对每个有量纲状态按其特征量纲缩放后再选 $h$，比较 Frobenius 范数和逐块最大相对误差；建议调参分析前要求相对误差 $<10^{-6}$。

3. 校验平衡点残差、Jacobian 秩、实特征值/复共轭成对性、坐标规范零特征值位置；用状态缩放矩阵 $D$ 检查 $D^{-1}AD$ 的数值条件，避免大电压/小电流单位差异造成病态。

## 5. 主导模态识别与交互机理解析

### 5.1 特征量

对每个特征值 $\lambda_i=\sigma_i+j\omega_{di}$：

$$
f_{\rm osc}=\frac{|\omega_{di}|}{2\pi},\qquad
\zeta_i=\frac{-\sigma_i}{|\lambda_i|}\quad(\lambda_i\text{为非实复根}).
$$

* 稳定性判据：$\max_i\sigma_i<0$ 为严格小信号稳定；存在 $\sigma_i>0$ 为不稳定；$\max_i \sigma_i=0$ 为临界，需要检查高阶项/非线性与失稳方向。

* 实特征值：无振荡阻尼比，用衰减/增长时间常数 $\tau_i=1/|\lambda_i|$ 报告；不要强行把非振荡实根叫作“阻尼比 0”。

* 建议同时报告：谱横坐标 $\alpha=\max_i\Re\lambda_i$、最小振荡阻尼比 $\zeta_{\min}=\min_{\Im\lambda_i\ne0}\zeta_i$、对应频率/模态/敏感参数。

### 5.2 参与因子与模态形状

设 $A v_i=\lambda_i v_i,\quad w_i^T A=\lambda_i w_i^T$（或共轭转置定义），归一化 $w_i^Tv_i=1$。参与因子

$$
p_{ki}=\frac{|v_{ki}w_{ki}|}{\sum_k|v_{ki}w_{ki}|}
$$

（实系统使用复模态的模；有重根时改用谱投影矩阵/群组参与因子）。解释：

* $p_{ki}$ 大：状态 $k$ 参与该模态强，可用于定位“谁主导”。

* 按子模块汇总：$P_{\rm GFM}=\sum_{k\in G}p_{ki}$、$P_{\rm GFL}$、$P_{\rm LCL}$、$P_{\rm net}$，得到设备/控制层级参与率。

* 振型相位差：比较 GFM 相对角与 GFL PLL 角、PCC 电压相角的相位；同相/反相/正交可区分共模/差模、同步功率/阻尼/无功电压模式。

* 频率不是唯一分类依据：同一频段可能有不同设备模态，必须以参与状态和可控性/可观性佐证。

### 5.3 “主导模态”的筛选规则

建议按以下优先级筛选候选主导模态：

1. 最接近虚轴的 $\max\Re\lambda_i$（小信号稳定裕度最小）；

2. $|\Im\lambda_i|$ 明显的振荡模态中 $\zeta_i$ 最小者；

3. 在参数扫描范围内穿越虚轴或与其他模态靠近/交换特征向量方向者（模态耦合/避免交叉）；

4. 对关键稳定提升参数灵敏度高、且在 EMT 小扰动中可被辨识/可观的模态。

对每个工况保存“模态指纹”：$\lambda$、$\zeta$、$f$、主参与状态、敏感参数、对应 EMT 曲线频率。

### 5.4 交互机理解析

建议采用三条互相印证的证据链，而不是只报参与因子：

1. **状态空间模态耦合结构**：检查 GFM 角 $\delta_g$、$\omega_g$、PLL 角 $\delta_p$、电压外环/PI 状态在同一特征向量中的相对幅值与相位；用“保留/关闭某控制环”的反事实模型比较 $\lambda_i$ 位移（例如令 PLL 带宽→0、关闭 GFM 电压环、把 GFL 改为理想电流源）识别交互通道。若 $m,n$ 多台，对同类型设备振型分解为共模/差模。

2. **灵敏度/根轨迹**：对关键耦合参数（线路 $L/R$、PLL 增益、GFM 下垂/虚拟惯量/阻尼、PV 注入）做连续追踪，观察复根移动方向、实轴穿越、根靠近及模态交换；由 $\partial\Re\lambda/\partial p$ 的符号判断哪个参数提供正/负阻尼。对二阶近似模态可定义同步系数 $K_s$ 和阻尼系数 $D_\Sigma$，但只作物理解释，最终以全阶导数/特征值证明。

3. **端口阻抗/返回比交叉验证**：在第 7.3 节给出 GFM/GFL dq 阻抗和阻抗比形态，查看与可疑模态同频段的谐振峰、相位裕度和特征轨迹；与状态空间特征值逐一对应，形成“时域/状态空间/频域”三角验证。

GFM–GFL 低频交互的典型物理解释（作为待检验假设，不作为既定数值结论）：GFM 功角/频率环提供同步恢复作用，GFL 的 SRF-PLL 在弱 PCC 下会向母线呈现与电压相角相关的附加动态导纳，可能削弱系统阻尼；当 PV 占比上升、GFM 减少或线路阻抗增大时，PLL 动态与 GFM 摇摆/电压环模态可能靠近，出现弱阻尼甚至 Hopf 振荡。该假设必须由全阶特征值/参与因子/阻抗和 EMT 验证，不能仅凭文献类比下定论。

## 6. 多维度参数灵敏度与稳定边界分析

### 6.1 参数分组与工况维度

建议建立四层参数清单并编号管理：

| 层级 | 参数 | 典型作用 | 
| ----- | ----- | ----- | 
| GFM 控制 | $M_g,D_g,m_g,\tau_{wh}(\omega_{hp}),n_{qg},R_{v,g},L_{v,g},K_{pvg},K_{ivg},K_{pig},K_{iig},\tau_{Pg},\tau_{Qg},\gamma_{iff},\gamma_{cdec},\gamma_{ff},\gamma_{dec},\epsilon_d,T_d$ | 虚拟惯量、独立瞬态阻尼、下垂、虚拟阻抗/压降、电压/电流环带宽、采样延时 | 
| GFL 控制 | $K_{p,pll},K_{i,pll}$、$K_{pip},K_{iip}$、$K_{p,dc},K_{i,dc}$、电流/直流指令、延时 $T_d$ | PLL 同步与负阻尼、电流环、直流电压环、采样延时 | 
| 电气网络与负荷 | 各线路 $R_\ell,X_\ell$、$L_\ell/C_\ell$、负荷 $P_L,Q_L,R_L,L_L$、恒功率负荷占比 $\lambda_{\rm CPL}\in[0,1]$、负荷动态时间常数 $\tau_L$、变压器/杂散电容 | 系统强度、谐振频率、负增量电阻、功率分配 | 
| 结构与工况 | $m,n$、容量配比 $S_g,S_p$、接入位置、光伏出力/总负荷比 $\rho_{\rm PV}$、储能净功率 $P_{g}$ 的充/放电符号、开关拓扑 | GFM 占比上下界、潮流双向性、模态维数 | 

### 6.2 灵敏度指标

对简单特征值 $\lambda_i$（复根或实根）及实参数 $p$：

$$
\boxed{\frac{\partial\lambda_i}{\partial p}
=\frac{w_i^T(\partial A/\partial p)v_i}{w_i^Tv_i}.}
$$

$w_i^T,v_i$ 分别为左、右特征向量。若参数通过平衡点 $x_0(p)$ 变化，则需用全导数：

$$
\frac{dA}{dp}=\frac{\partial A}{\partial p}
+\sum_k\frac{\partial A}{\partial x_k}\frac{dx_{0k}}{dp},
\qquad
\frac{dx_0}{dp}=-\left(\frac{\partial F}{\partial x}\right)^{-1}\frac{\partial F}{\partial p},
$$

即必须同时计入“重新求平衡点”的影响；不能只在旧平衡点改参数。对重根/近重根用特征值条件数/谱投影，避免按排序配对产生假根轨迹交叉。

报告指标：

* 实部灵敏度 $S_{\alpha,p}=\partial\Re\lambda_i/\partial p$ 或弹性 $p\partial\Re\lambda_i/\partial p$；

* 阻尼灵敏度 $\partial\zeta_i/\partial p$（可由 $\lambda_i$ 导数解析得到）；

* 归一化频移/幅值灵敏度；

* 参数筛选：按 $|S|$、主导模态最大变化、工程可调范围综合排序，再对前几名做全参数扫描，不必对全部几十个参数盲目穷举。

### 6.3 稳定边界的数值延拓

稳定裕度函数

$$
\alpha(\boldsymbol\rho)=\max_i\Re\lambda_i(A(\boldsymbol\rho)),\qquad
\text{稳定}\Longleftrightarrow \alpha(\boldsymbol\rho)<0.
$$

对单参数/双参数边界，推荐“求解平衡点 + 临界特征值条件”的增广系统延拓，而不是粗网格找最大值：

* **Hopf 边界（一对复根穿虚轴）**：未知量 $(x_0,\omega_c,p)$，满足

  $$
  F(x_0;p)=0,\qquad
  A(x_0;p)v=j\omega_c v,\quad v^Hv=1,\quad
  \Re\lambda_{\rm dom}(p)=0.
  $$

  需验证横截条件 $\Re(d\lambda_{\rm dom}/dp)\ne0$，且在边界上其余特征值均严格左半平面。

* **实根边界（单调失稳/鞍结）**：$F=0,\ A v=0,\ \|v\|=1$ 或 $\det A=0$，判别是否零特征根对应真实频率/功角失稳，并与坐标规范零模区分。

* **阻尼边界**：将 $\Re\lambda_i=-\zeta_c|\lambda_i|$ 与 $F=0$ 联立，求指定阻尼比的安全域；工程上可先定 $\zeta_c$（如0.05/0.1，最终按研究目标设定）。

* 多参数边界用预测—校正连续延拓画 $(p_1,p_2)$ 曲线，标注稳定侧/不稳定侧、各段对应的主导模态；伪弧长参数化可在折叠处继续追踪。

**非单调/双边界规定**：不能预设“增大或减小某参数必然致稳”。对 PLL 带宽/增益 $K_{p,pll}$（以及可能的 $M_g,D_g,\eta_{\rm GFM},R_v,L_v$）应在可行域从下界到上界连续追踪全部实根/Hopf 穿越，记录稳定区间的连通分量：

$$
\mathcal S_{K_{pll}}=\{K>0:\alpha(K)<0\}
\quad\text{可写成}\quad \bigcup_q(K^-_{q},K^+_{q}).
$$

若存在多个稳定窗，必须同时报告各窗的上下边界、对应主导模态与不稳定类型，而不是只报最高/最低边界。按需求方提供的 Wu(2024 TPEL) 线索，GFM–GFL 互联中 PLL 带宽可能呈“过高阻抗交互失稳、过低同步环耦合失稳”的双向非单调性；本文将其作为必须由全阶模型检验的工作假设：C4/P6 应分别扫描低频段与高频段，确认是否出现两个独立 Hopf 边界及其对 GFM 参数/线路阻抗的依赖。同理，$\eta_{\rm GFM}$ 不预设“越高越好”，应追踪其可能的下限 $\eta_{\rm low}$（GFM支撑不足）与上限 $\eta_{\rm high}$（多GFM间/强连接负阻尼或模态耦合），以及上下界处主导模态是否不同。若扫描范围内仅出现单边界，也应明确报告并给出原因，不强行制造非单调结论。

### 6.4 全局/多维度组合分析

在局部灵敏度基础上再做：

* 单因素全范围扫描（OAT）+ 两两多参数热图/稳定域；

* 拉丁超立方/Sobol 方差分解，量化 $m,n$、GFM占比、线路强度、PLL/GFM增益等对 $\alpha,\zeta_{\min}$ 的主效应和交互效应；

* 最坏工况鲁棒边界：$\max_{\rho\in\Pi}\alpha(\rho)$ 或 $\min_{\rho\in\Pi}\zeta_{\min}(\rho)$，用于避免只在一个额定工况得出“稳定即普遍稳定”。

### 6.5 工程衍生指标：最小 GFM 占比与等效短路比

定义容量 GFM 占比

$$
\boxed{\eta_{\rm GFM}=\frac{\sum_{g=1}^m S_g}
{\sum_{g=1}^m S_g+\sum_{p=1}^n S_p}.}
$$

在固定总容量/总负荷/控制与线路参数下，用第6.3节追踪 $\alpha(\eta)=0$ 得全部临界值；不建议先验地只写单一“$\eta_{\rm GFM}>\eta_{\rm cr}$”。V2 要求将可行稳定集写成

$$
\eta_{\rm low}<\eta_{\rm GFM}<\eta_{\rm high}
\quad\text{或更一般的}\quad
\bigcup_q(\eta^-_q,\eta^+_q),
$$

并分别报告下边界的主导模态（典型假设：GFM 电压/同步支撑不足、GFL-PLL 负阻尼占优）与可能的上边界模态（典型假设：多 GFM 间相对摇摆/强连接负阻尼、控制环交互）。若计算表明上边界在所研究范围之外，则明确退化单边界。所有临界值必须注明依赖的 PLL 带宽、GFM 惯量/阻尼/洗出时间常数、线路阻抗、负荷类型与充/放电工况，不能作为普适常数。

孤岛微网没有传统大电网短路比，可用等效系统强度：

$$
S_{\rm sc,eq}\approx\frac{V_b^2}{|Z_{\rm eq}|},\qquad
\mathrm{SCR}_{\rm eq}=\frac{S_{\rm sc,eq}}{S_{\rm conv,total}},
$$

其中 $Z_{\rm eq}$ 可从 PCC 看入网络的等效戴维南/驱动点阻抗（需说明是否包含 GFM 闭环输出阻抗、在哪个端口、是否正序）。与 GFM 虚拟阻抗、容量支撑修正后的临界值记为 CSCR，仅在给定时域/特征值验证后使用 $\mathrm{SCR}_{\rm eq}>\mathrm{CSCR}$ 作为关联性指标，不能替代全阶特征值判据。

**面向 GFM 的电流强度与阻尼强度补充指标**：$\mathrm{SCR}_{\rm eq}$ 主要刻画电压源/网络强度，对多 GFM 自身间的相对摇摆、限流余量和虚拟阻尼配置并不敏感。受需求方提供的 Leng(2026 TSTE)“电流/阻尼强度”思路启发，本文建议同时定义并检验以下候选无量纲量（最终命名、归一化与是否纳入判据须回查原文献并在全阶/EMT中检验）：

$$
\boxed{
\Gamma_I=\frac{\sum_{g=1}^m I_{g,\max}}
{\sum_{g=1}^m I_{g,N}+\sum_{p=1}^n I_{p,N}},
\qquad
\Gamma_D(\omega_d)=
\frac{\sum_{g=1}^mD_g\,\omega_d^2/(\omega_d^2+\omega_{hp}^2)}
{2\sum_{g=1}^mM_g\,\omega_d}.
}
$$

* $\Gamma_I$：GFM 总可用限流/支撑电流相对全部变流器额定电流的“电流支撑强度”；研究限流/饱和对小扰动边界影响时可改用实际限流后的分段线性模型。还可定义频域端口电流刚度

  $$
  \Gamma_Z(\omega)=\frac{\sum_{g=1}^m|Z_{g,\rm out}^{\rm GFM}(j\omega)|^{-1}}{S_B/V_B^2},
  $$

  其中 $Z_{g,\rm out}^{\rm GFM}$ 须注明是否包含虚拟阻抗/闭环控制、端口在何处。

* $\Gamma_D(\omega_d)$：计及洗出高通在目标振荡频率 $\omega_d$ 处实部有效阻尼因子 $\omega_d^2/(\omega_d^2+\omega_{hp}^2)$ 并按 $2\sum M_g\omega_d$ 归一化的阻尼强度，其量级与模态阻尼比 $\zeta$ 直接对齐。若研究纯 GFM 摇摆模态，应与主导 GFM 模态频率/参与率联合使用，不能把不同频率的阻尼简单平均。

* 候选关联式可为 $\Gamma_I>\Gamma_{I,\rm cr}$、$\Gamma_D>\Gamma_{D,\rm cr}$ 或二维 $(\mathrm{SCR}_{\rm eq},\Gamma_D)$ 稳定域；它们属于待验证的工程关联指标，必须与第6.3节全阶边界联合评估，不作为独立充要条件。

## 7. 降阶解析判据、频域交叉验证与稳定性提升策略

### 7.1 从全阶到降阶

基于全阶参与因子/主导模态分析，保留慢变主导状态，奇异摄动消除快变状态（电压/电流内环、LCL 高频动态），形成降阶模型（例如保留 GFM 的 $\delta_g,\omega_g/P_f$、GFL 的 $\delta_p,\xi_{pll}$ 以及必要的无功/电压慢状态）。降阶必须按以下门限验证：

* 低频频段（关注的主导模态）的保留特征值与全阶偏差小（建议相对误差 $|\lambda_r-\lambda_f|/|\lambda_f|\lesssim5\%$，实部/阻尼误差另行报告）；

* 被消去快模态与其他保留模态分离充分，且参与率低；

* 降阶模型不能漏掉可能导致失稳的 PLL/电压/直流环模态，否则仅能作为低频近似。

**从** $14m+10n+\cdots$ **到3–4阶的具体降阶桥梁（V2增补）**：

1. **模态筛选与快慢分块**：对给定工况求全阶特征值，按第5节参与因子选定待保留的 $r$ 个慢/主导模态（建议先 $r=3\!-\!4$），其余为快稳定子空间。重排 $A$ 为慢、快两块：

   $$
   \begin{bmatrix}\dot x_s\\ \dot x_f\end{bmatrix}
   =\begin{bmatrix}A_{ss}&A_{sf}\\A_{fs}&A_{ff}\end{bmatrix}
   \begin{bmatrix}x_s\\x_f\end{bmatrix}.
   $$

2. **奇异摄动/准稳态消元**：若快子系统谱与慢模态明显分离，令快状态准稳态 $\dot x_f\approx0$（或引入小参数 $\varepsilon\dot x_f=A_{fs}x_s+A_{ff}x_f$），得到Schur补降阶矩阵

   $$
   A_{\rm red}=A_{ss}-A_{sf}A_{ff}^{-1}A_{fs},\qquad
   \Delta\dot x_s=A_{\rm red}\Delta x_s.
   $$

   这是标准奇异摄动/Kron约化；可再取一阶动态修正以提高中频精度。消去的必须是稳定快子系统，且 $\lambda_{\rm slow}/\lambda_{\rm fast}$ 足够小。

3. **多机共模/差模分解**：对同型、同参数且接入对称的多台 GFM/GFL，按设备序号作相似变换（如2台时 $\delta_\Sigma=\delta_1+\delta_2,\delta_\Delta=\delta_1-\delta_2$，频率/功率状态同型变换）。对称时共模与差模块解耦：共模对应全系统频率/总功率支撑，差模对应机间相对摇摆/环流。对 $m,n$ 台可用群组参与率或慢相干性聚类，先分簇再在簇内/簇间定义加权共模、差模坐标；非同参数时这是近似相似变换，必须检查耦合项是否足够小。

4. **两机等效子系统（SEMS类思路）**：受需求方提供的 Hu(2026) 两机等效子系统（SEMS）思想启发，可把高维网络按主导模态参与率聚合成“等效 GFM 子系统—等效 GFL/网络子系统”的二机系统：等效转动惯量/阻尼/下垂按参与率或容量加权，等效线路/端口阻抗由网络戴维南等值或频域匹配得到。等效参数不凭容量简单平均，而应满足目标模态特征值/留数匹配条件；这比直接截断降阶更有物理意义，但其适用性必须用全阶特征值/时域响应验证。

5. **保留坐标规范**：降阶后仍需去除/标记全局角度零模；以一台等效 GFM 角为参考，避免将规范零根误纳入 Routh 判据。

推荐先对 T1 单机对给出保留状态集合（如 GFM $\delta_g,\Delta\omega_g,x_{wh,g}$、GFL $\delta_p,\xi_{pll}$ 和无功慢状态；不含 LCL 高频状态）的显式符号 $A_{\rm red}=A_{ss}-A_{sf}A_{ff}^{-1}A_{fs}$，再对多机采用“共模块 + 最关键差模块”各得3–4阶模型；最终所有降阶都对照全阶特征值、参与率和时域，不以降阶模型单独下全系统稳定结论。

### 7.2 Routh-Hurwitz 与显式判据

降阶闭环特征方程

$$
a_rs^r+a_{r-1}s^{r-1}+\cdots+a_1s+a_0=0,\qquad a_r>0.
$$

全稳定充要条件：Routh 表第一列全部非零同号（或全部 Hurwitz 行列式 $\Delta_k>0$）。常用显式条件：

* 三阶（$a_3>0$）：$a_2>0,a_1>0,a_0>0$ 且 $a_2a_1>a_3a_0$（首一归一化 $a_3=1$ 时退化为 $a_2a_1>a_0$）；

* 四阶（$a_4>0$）：$a_3,a_2,a_1,a_0>0$ 且 $a_3a_2>a_4a_1$、$a_3a_2a_1>a_4a_1^2+a_3^2a_0$（首一归一化 $a_4=1$ 时退化为 $a_3a_2>a_1$、$a_3a_2a_1>a_1^2+a_3^2a_0$）。

对于二阶 VSG 类摇摆模态，若降阶可写成

$$
\ddot x+2\zeta\omega_n\dot x+\omega_n^2x=0,
$$

则稳定条件 $\zeta>0,\omega_n>0$（同步系数 $K_s>0$，阻尼系数 $D_\Sigma>0$），可据此定义 GFM 最小阻尼/惯量约束并要求消去快动态的稳定裕度。建议最终给出单机对的解析式 $\eta_{\rm cr}(K_{pll},L_\ell,\dots)$ 和 $n,m$ 网络下“各模态解耦近似 + 最弱模态”的近似判据；所有 Routh 条件均用全阶特征值网格复核（稳定/不稳定分类一致，临界边界相对误差建议 $<5\%$ 作为阶段验收目标）。

### 7.3 频域阻抗/阻抗比交叉验证

对每个端口/每台变流器在平衡点附近小信号化，定义 dq 阻抗矩阵：

$$
Z_k(s)=
\begin{bmatrix}Z_{dd,k}(s)&Z_{dq,k}(s)\\Z_{qd,k}(s)&Z_{qq,k}(s)\end{bmatrix},
\qquad
Y_k(s)=Z_k^{-1}(s).
$$

可由线性化状态空间 $\Delta\dot x_k=A_k\Delta x_k+B_k\Delta u_k$ 计算，例如端口电压扰动为输入、端口电流为输出：

$$
Y_k(s)=C_{i,k}(sI-A_k)^{-1}B_{v,k}+D_{v,k}.
$$

频域判据的推荐用法：

* 将“GFM + 网络/其余设备”聚合成戴维南源阻抗 $Z_g(s)$，将 GFL 作为负载导纳 $Y_c(s)$，检查

  $$
  \det\left(I+Z_g(s)Y_c(s)\right)\ne0
  $$

  在右半平面零点数/广义 Nyquist 轨迹不包围临界点；多机时用 MIMO 返回比 $L=Z_gY_c$ 的特征轨迹（不将标量 SISO 判据错误套用到多变量）。

* 对强频率耦合/不平衡/需要宽频振荡解释时，扩展为频率耦合 MIMO 阻抗（如正负序/谐波域矩阵），并保持与状态空间相同平衡点、轴系、滤波/控制参数。

* 状态空间与阻抗判据应共享同一线性化模型，检查相同频段的谐振峰/相位穿越与对应特征值；特征值阻抗比 EIR 可作为连接二者的诊断量。阻抗判据主要解释端口交互，最终稳定性仍以全阶特征值和 EMT 为准。

#### 7.3.1 孤岛基波频率动态与“频率—电流”导纳修正（创新点1的核心）

上述固定 SRF 的 $\det(I+Z_gY_c)$ 形式在并网大电网中很自然：外部电网频率/相角可作为刚性参考。但在孤岛微网中，没有外部无穷大母线固定基波频率，公共 SRF 的基波频率 $\omega_b$ 是由 GFM 功率不平衡决定的动态量。若仍直接套用传统“虚拟 SRF”dq 阻抗，会出现两类问题：① 将某一 GFM 的虚拟转子角既当作参考又当作受扰状态，产生冗余虚拟转子角/零特征值；② 忽略母线频率扰动通过网络和 GFL-PLL 产生的附加电流，使低频返回比与全阶 $A$ 矩阵不一致。按需求方提供的尚佳宇(2025，《电力系统自动化》)文献线索，这种直接套用可能导致稳定性误判；V2 将其列为必须在 P5 用数值实验检验和量化的核心假设。

**推荐修正框架**：取参考机 GFM-1 的频率作为系统 SRF 定义（或取相对其的角度坐标），将其频率偏差 $\Delta\omega_{\rm ref}$ 显式作为第二个端口变量，与端口电压扰动向量 $\Delta\mathbf v_k^{dq}(s)\in\mathbb C^2$ 一起进入设备与网络小信号模型。对第 $k$ 台设备（含 GFL 与除参考机外的 GFM）定义**频率—电流附加导纳**（$2\times1$ 传递矩阵）：

$$
\boxed{
\Delta\mathbf i_k^{dq}(s)
=Y_{v,k}(s)\Delta\mathbf v_k^{dq}(s)
+Y_{\omega,k}(s)\Delta\omega_{\rm ref}(s).
}
\tag{FREQ-ADM}
$$

同时需注意：在随参考机频率 $\omega_{\rm ref}$ 旋转的公共轴系中，交流线路（NET-L）、母线电容（NET-KCL）和 RL 负荷（NET-RL）的旋转交叉耦合项线性化后会分别产生 $-jL_\ell\bar i_\ell^*\Delta\omega_{\rm ref}$、$-jC_k\bar v_{b,k}^*\Delta\omega_{\rm ref}$ 与 $-jL_{Lz}\bar i_{Lz}^*\Delta\omega_{\rm ref}$ 附加项，构造增广回路时必须一并计入网络频率耦合，否则 P5 修正阻抗与 P4 全阶特征值在低频段会出现残余偏差。

其中 $Y_{v,k}(s)\in\mathbb C^{2\times2}$ 是传统 dq 电压—电流导纳，$Y_{\omega,k}(s)\in\mathbb C^{2\times1}$ 是参考频率到该设备并网电流的传递。可在同一线性化状态空间中把 $\Delta\omega_{\rm ref}$ 作为附加输入直接提取：

$$
Y_{\omega,k}(s)=C_{i,k}(sI-A_k)^{-1}B_{\omega,k}+D_{\omega,k}.
$$

$B_{\omega,k}$ 来自设备坐标相对于参考机旋转的项、PLL 对 PCC 相角/频率的响应、LCL/控制器的轴系旋转项以及参考机功角/频率摆动对公共电压相角的影响。参考机 GFM-1 本身不再同时作为普通导纳源和独立虚拟转子；其摇摆方程与洗出阻尼作为闭合频率端口的动态约束（功率—频率导纳 $H_{\rm sw}(s)$），从而消除绝对虚拟转子角冗余。将电压端口与频率端口联合，可写为增广的端口/返回比关系：

$$
\begin{bmatrix}\Delta i\\ \Delta p_{\rm syn}\end{bmatrix}
=\underbrace{\begin{bmatrix}Y_v(s)&Y_\omega(s)\\G_{\omega v}(s)&G_{\omega\omega}(s)\end{bmatrix}}_{\mathcal Y_{\rm aug}(s)}
\begin{bmatrix}\Delta v\\ \Delta\omega_{\rm ref}\end{bmatrix},
\qquad
\Delta\omega_{\rm ref}=H_{\rm sw}(s)\Delta p_{\rm syn},
$$

其中 $p_{\rm syn}$ 为参考机同步/不平衡功率端口，$G_{\omega v},G_{\omega\omega}$ 由全阶线性化得到，符号必须与所采用功率/电流正方向一致。对“网络+GFM-1源侧”的增广导纳与 GFL/其余设备侧的增广导纳构造返回比 $\mathcal L_{\rm isl}(s)$，在包含频率端口的增广回路上应用广义 Nyquist 行列式判据。工程实现可直接在全阶状态空间上计算“含 $\Delta\omega_{\rm ref}$ 端口的特征轨迹”，等价地通过消去频率端口得到修正导纳：

$$
Y_{\rm corr}(s)=Y_v(s)+Y_\omega(s)\cdot
\big[\text{频率端口闭合关系给出的 }\Delta\omega_{\rm ref}/\Delta v\text{ 传递}\big],
$$

再代入 $\det(I+Z_NY_{\rm corr})$；Schur 补的具体写法取决于端口划分，必须与状态空间的特征方程逐项核对。其核心不是额外拟合参数，而是把原来丢弃的频率端口动态补回，使低频返回差与全阶 $\det(sI-A)$ 具有相同的零极点/临界穿越。

**必须做的三方法对比**（P5交付）：

1. **传统虚拟 SRF 阻抗**：固定/冗余角度处理，忽略 $Y_\omega$；记录其是否产生伪零模、低频极点/阻尼误差。

2. **频率—电流修正孤岛阻抗**：式(FREQ-ADM)+增广返回比；检查与全阶特征值的临界频率、相位穿越、稳定侧一致。

3. **全阶状态空间特征值**：基准真值。

输出误差表应按频段（低频<20 Hz、中频20–200 Hz、高频>200 Hz）报告 $|\omega_c^{\rm imp}-\omega_c^{\rm full}|$、阻尼/实部误差及稳定性误判案例；同时给出传统法失效边界（如频率动态不可忽略的 $\eta_{\rm GFM}$、线路阻抗/GFM虚拟惯量范围）。GFM 的频率-电流导纳应使用含洗出函数的 $T_D(s)=D_gs/(s+\omega_{hp})$、虚拟阻抗和（F2时）Padé延时；若仍用 V1 的常数阻尼或忽略延时，修正阻抗也会与 F1/F2 不一致。

#### 7.3.2 解耦近似边界（创新点1的另一半）

在什么条件下可把 GFM 与 GFL 分成独立等效源/负载（或忽略非对角耦合项）而不产生错误结论？建议以全阶 $A$ 为基准，利用参与因子与矩阵摄动给出定量判据：对目标低频模态 $i$，把系统分块为 GFM 慢子系统 $A_{gg}$、GFL-PLL 慢子系统 $A_{pp}$ 和耦合块 $A_{gp},A_{pg}$；当

$$
\rho_{gp,i}=\frac{|w_{g,i}^TA_{gp}v_{p,i}|+|\cdots|}{|\lambda_i|}
\quad\text{或耦合适配界}\quad\ll1
$$

（具体以第4章右/左投影与奇异值界严格定义）时可使用解耦根轨迹近似。以线路 $R/X$、GFM 虚拟阻抗 $R_v,L_v$、惯量/阻尼、GFL 功率因数/PLL带宽为轴，沿第6.3节边界追踪，找 $\rho_{gp,i}=\rho_{\rm tol}$（如给定误差允差0.1）的边界，输出“解耦判据适用域图”。与频率修正阻抗相比，这回答的是另一个问题：不是“如何算对”，而是“何时可以把两个子系统分开算”。解耦指标与 GNC 误差必须同时报告，不能用解耦模型给出的稳定性代替全阶校正。

### 7.4 稳定性提升策略（待后续定量排序）

| 策略 | 作用机理 | 主要代价/风险 | 验证指标 | 
| ----- | ----- | ----- | ----- | 
| 调整 GFM 洗出瞬态阻尼 $D_g$（独立于下垂 $m_g$） | $T_D(s)=D_gs/(s+\omega_{hp})$ 增加摇摆/低频模态动态阻尼；稳态频差只由 $m_g$ 决定，实现惯量—阻尼—调频解耦 | 截止频率 $\omega_{hp}$ 过低（$\tau_{wh}$ 过大）退化为近似纯阻尼且稳态频率恢复慢，过高（$\tau_{wh}$ 过小）则实部有效阻尼被削弱、趋近纯微分并放大噪声（相位始终超前）；过高 $D_g$ 可能引入高频/电压环交互；需检查暂态与稳态指标 | 全阶 $\partial\alpha/\partial D,\partial\zeta/\partial\omega_{hp}$、固定 $m_g$ 下稳态频差不变、EMT弱阻尼衰减 | 
| 调整 GFM 虚拟惯量 $M_g$ | 改变机电时间常数/惯量支撑 | 惯量并非越大越稳，可能与 PLL/电压环形成低频或次同步相互作用 | 根轨迹、Hopf 边界、RoCoF/频率暂态 | 
| **在可行窗内优化** GFL PLL 增益/带宽 $K_{p,pll},K_{i,pll}$（不是简单越小越好） | 过高可能引发端口阻抗/宽频交互，过低可能削弱 GFM–PLL 同步环阻尼；求稳定区间 $\mathcal S_{K_{pll}}$ | PLL 跟踪速度、弱网相位裕度与另一侧 Hopf 边界的折中 | 从低到高全范围扫描、上下双边界/Hopf、PLL模态参与率 | 
| GFM/GFL 电压电流环带宽分离、增加前馈/解耦 | 减小控制环相互作用与 LCL 激励 | 噪声放大、稳定性对采样/延迟敏感 | 模态分离、相位裕度、EMT | 
| GFM 虚拟阻抗 $R_v,L_v$/前馈修正、自适应惯量阻尼 | 重塑低压线路 $P\!-\!Q$ 耦合与端口阻抗，提供暂态阻尼/限流支撑；前馈补偿可减轻固定大虚拟阻抗对 GFL/PLL 的负作用 | 固定虚拟阻抗增大可能恶化 GFL 交互；参数切换产生非光滑/切换稳定问题 | 分段线性化、$\partial\alpha/\partial R_v,\partial\alpha/\partial L_v$、时域多工况 | 
| LCL 无源/有源阻尼 | 抑制滤波谐振 | 增加损耗或控制复杂度 | 谐振模态阻尼、THD/EMT | 
| 增加 GFM 容量/占比 $\eta_{\rm GFM}$ 或调整 GFM/GFL 接入位置 | 提升电压支撑与同步强度，改变模态局部化 | 经济性、冗余、选址约束 | 多参数稳定域、最小占比边界 | 
| 增强网络（降低线路阻抗/改善 $X/R$）或优化负荷分布 | 提升等效系统强度，改变谐振/功率流 | 线路投资、保护配合改变 | SCR_eq、特征值轨迹 | 
| 对恒功率负荷增加就地储能/电压支撑或动态负荷治理 | 削弱负增量电阻/负阻尼 | 增加设备成本/控制协调 | CPL系数扫描、阻抗判据 | 

### 7.5 双层协同致稳控制与参数协同优化（创新点3落地）

**控制层候选方案**（需与第2章模型一一对应，不能只在框图上改名）：① GFM 侧采用洗出瞬态阻尼，使 $D_g$ 只作用动态、$m_g$ 保持稳态调频；② GFM 采用虚拟阻抗 $R_v+j\omega L_v$（可加低通/高通前馈修正，使虚拟阻抗只在目标频段/暂态有效，避免固定大阻抗在稳态或高频恶化 GFL/PLL 稳定裕度）；③ 前馈/解耦与虚拟阻抗协同，用 PCC 电压/滤波电容电压前馈和电感交叉解耦降低 $P\!-\!Q$ 耦合，同时限制虚拟阻抗对 GFL 端口的负作用；④ GFL 侧只使用全阶稳定窗内的 PLL 带宽/增益，必要时加自适应/分段切换并做混合系统稳定分析。

**优化层**：决策变量可取

$$
\boldsymbol\theta=[M_g,D_g,\tau_{wh},R_v,L_v,K_{p,pll},K_{i,pll}]^T
$$

（多机时可取分组/每机参数，规模大时先按参与率降维）。在参数可行域、全阶稳定、稳态频率/电压/无功分配、限幅与暂态阻尼约束下，目标采用全阶最小振荡阻尼比与谱裕度加权，而不是只看一个模态：

$$
\boxed{
\begin{aligned}
\max_{\boldsymbol\theta\in\Pi}\quad&
J(\boldsymbol\theta)=\min_{i:\Im\lambda_i\ne0}\zeta_i(\boldsymbol\theta)
+\epsilon_{\alpha}\,\alpha_{\rm margin}(\boldsymbol\theta),\\
\text{s.t.}\quad&
F(x_0;\boldsymbol\theta)=0,\quad
\Re\lambda_i<-\sigma_{\min}\ \forall i,\\
&|\Delta V_b|\le\Delta V_{\max},\quad |\Delta f|\le\Delta f_{\max},\\
&\int_0^{T}(\Delta f)^2dt\ \text{或等效惯量/频率最低点约束},\\
&I\le I_{\max},\quad V_i\le V_{\max},\quad
K_{p,pll}\in\mathcal S_{K_{pll}},\quad R_v,L_v,M_g,D_g\in\Pi,
\end{aligned}}
\tag{OPT}
$$

其中 $\alpha_{\rm margin}=-\max_i\Re\lambda_i>0$、$\epsilon_\alpha$ 为归一化权重；多目标时可画 Pareto 前沿（阻尼 vs 惯量/频差/成本）。求解建议先 Sobol/灵敏度筛变量，再用差分进化/粒子群全局搜索找多起点，最后用梯度/序列二次规划在最优附近精修；每个候选解都必须回到 F1/F2 全阶特征值复核，不能只用降阶 Routh 或单一指标评价。

**验证层**：优化前后在相同工况对比 $\zeta_{\min}$、$\alpha_{\rm margin}$、稳定域面积/宽度、稳态频差/电压偏差、限流余量；在 P8 用光照阶跃、负荷突切、储能充/放电切换、CPL 接入验证振荡抑制与稳定域扩张。报告改进控制框图、投入前后参数表、全阶根轨迹/参与因子变化和 EMT 指标；若改进只在平均值模型有效而开关级 EMT 无效，应分析延时/饱和/直流环原因，不得宣称已验证。

## 8. 电磁暂态多工况仿真闭环验证方案（后续执行）

### 8.1 EMT 模型分层

1. **E1a 平均值时域模型（基准）**：交流侧平均值变流器 + 完整电磁暂态滤波器/网络，控制采样/PWM平均值；用于确认平衡点、线性化 A 矩阵、小扰动响应和模态辨识。E1a 可与 F0/F1/F2 开关逐项对应，检验加洗出、虚拟阻抗、Padé 后的差异。

2. **E1b 平均值+采样延时模型**：保留平均值主电路，但显式加入数字采样保持/计算/PWM延时 $T_d$、可选 GFL 直流电压外环和限幅抗饱和；用于隔离“延时/直流环”而非开关非线性的影响，与 F2/F3 对齐。

3. **E2 开关级 EMT 模型**：IGBT/MOSFET 桥、PWM、死区、直流母线电容、双向 DC/DC 与电池、PV 阵列/MPPT、采样保持、限幅抗积分饱和、锁相环；用于检验平均值模型未覆盖的高频/非线性效应，对标 F2/F3 的高频段。若 P&O MPPT 等开关/采样非线性不可微，可先固定占空比或采用小信号线性化的平均 DVC 模型，不把 MPPT 开关极限环当作小信号模态。

4. 可在实时仿真/HIL上重复关键工况。各层必须共享主电路参数、控制带宽/采样频率、基准功率与初始条件；若开关模型与平均值模型存在稳态偏差，先解释/校准，不强行让模态一致。E2 与 F1/F2/F3 的差异应按低频/中频/高频分频段归因，而不是仅报一个全频总误差。

### 8.2 多工况矩阵

| 工况组 | 变量 | 目的 | 
| ----- | ----- | ----- | 
| C0 基准 | (m,n)=(1,1)，额定负荷/PV，稳定平衡点；分别记录 F0/F1/F2/F3 与 E1a/E1b/E2 | 平衡点、稳态电压/频率、THD、全阶模态与分频段误差对照 | 
| C1 小扰动辨识 | 在平衡点施加小幅负荷有功/无功阶跃、PV功率阶跃、控制参考微扰；另做小幅光照阶跃（保持未饱和线性区，逐次单变量） | Prony/ERA辨识频率/阻尼，与 A 特征值对比；对应创新4分层误差归因 | 
| **C2 PV占比、储能双向与GFM占比** | 固定总负荷：扫 $\rho_{\rm PV}=P_{pv}/P_{L}$ 从0到约1.2，覆盖 GFM 满额放电 $P_g>0$ → 零功率浮充 $P_g\approx0$ → 光伏过剩时 GFM 吸收功率充电 $P_g<0$；同时改变 $n,m$、容量配比及 $\eta_{\rm GFM}$ 稳定侧/边界/不稳定侧。充电稳态需说明 SOC/能量约束，研究小信号时可在给定 SOC 的恒定功率平衡点局部线性化，或配以能量上限的短时验证 | 验证主导模态迁移、充/放电双向失稳模式差异、GFM 占比上下限及 P-L 型充放电根轨迹；不预设“占比越高越稳” | 
| C3 台数/拓扑 | (1,1)→(1,n)→(m,1)→(m,n)，共母线/辐射/分段，改变接入位置/线路阻抗 | 多机交互、相对模态、网络强度/谐振 | 
| C4 控制参数 | GFM $M_g,D_g,\omega_{hp},m_g,n_{qg},R_v,L_v$、电压/电流环带宽；GFL PLL带宽/阻尼从低到高全扫、电流环、直流电压环、数字延时 $T_d$ | 验证灵敏度、洗出阻尼独立性、虚拟阻抗利弊、PLL上下双边界、延时对中高频的影响；记录非单调/多稳定窗 | 
| C5 直流/MPPT/饱和与 **CPL比例** | 光照渐变、恒功率/限流/饱和切换、直流电压环参数；固定总负荷逐步把 RL 负荷替换为恒功率负荷 $\lambda_{\rm CPL}\in[0,1]$，分别与充电/放电工况交叉 | 检验直流模态、饱和非线性与 CPL 负增量电阻叠加效应；识别稳定域收缩、Hopf/电压失稳/代数奇异，区分小信号与大扰动 | 
| C6 大扰动工程验证（与小信号判据分开报告） | 大型负荷投切、辐照骤变、GFM退出/限流、短路故障及清除、保护动作 | 评估暂态电压/频率、电流限幅、恢复和工程鲁棒性，不用来替代小信号判据 | 
| **C7 并/离网切换与弱并网拓展对照（可选）** | $s_{\rm grid}=1$ 强/弱并网（扫 $\mathrm{SCR}_{\rm grid}$）；孤岛→预同步→合闸并网；并网→计划/非计划分闸离网 | 对照并网与孤岛的模态及阻抗退化规律（支撑创新1）；验证主动预同步平滑接入与 VSG 无缝脱出暂态性能 | 

每个工况至少记录：稳态工作点（含 $P_{pv},P_g$ 符号、SOC/直流电压）、关键电气量、控制限幅状态；小扰动采用足够长观测窗和合适采样率，确保目标模态可辨识且不淹没于开关纹波。若 EMT 含高频开关，做模态辨识前可用平均值模型或滤波/降采样预处理，避免把开关谐波误判为小信号模态。C2/C5 涉及储能充电时应在 E1/E2 中采用能量守恒的双向 DC/DC 和电池 SOC 状态；若把 SOC 视为准常量求局部小信号模态，需在报告中注明观测时间窗小于 SOC 显著变化时间，并在长时域中检查能量/荷电状态约束。

### 8.3 小扰动模态辨识与对照指标

对 C1/C2 的小扰动响应可采用 Prony、Matrix Pencil、ERA/N4SID 或频域拟合，提取 $\hat f_i,\hat\zeta_i,\hat\sigma_i$；在相同工况与物理参数下与线性化 A 的 $f_i,\zeta_i,\sigma_i$ 对比。建议阶段验收目标（可在建模前与导师确认后固化）：

* 平衡点：EMT 稳态 P/Q、母线电压、频率与相量/状态空间平衡点偏差在模型允许误差内（如电压/频率 $<0.5\%$、功率 $<1\%$，以仿真基线最终确定）；

* 主导低频模态频率相对误差建议 $\le5\%$，阻尼比绝对误差建议 $\le0.03$ 或相对误差约 $10\%\sim15\%$（弱阻尼模态适当放宽并说明开关/采样影响）；

* 稳定/不稳定定性与边界走势一致：全阶预测稳定侧 EMT 不发散，临界附近出现对应频率的增幅/减幅振荡，主导模态随参数迁移趋势一致；

* 改进策略在 EMT 中同时满足：目标模态阻尼提升、其他模态不被激发、限幅/饱和/过电压/过电流及稳态指标合格。

**分层模型误差边界量化（创新点4，可选进阶）**：在同一工况下对四层模型做对照：① F0 最小核心（无洗出/延时/直流环）；② F1 含洗出；③ F2 含洗出+$1.5T_s$ 一阶 Padé 数字延时；④ F3/F4 再含 GFL 直流电容电压外环（以及可选双向储能 DC/DC/SOC 动态）；⑤ E1b/E2 平均值/开关级 EMT。按频段统计模态预测误差：

* 低频 $f<20$ Hz：主要检验 GFM 摇摆、洗出阻尼、潮流双向、CPL 与 GFL PLL 慢交互；预期 F1 已较准确，延时影响小；

* 中频 $20\le f\le200$ Hz：检验电压/电流环、PLL、虚拟阻抗与直流环交互；F2/F3 相对 F0/F1 的改进应量化；

* 高频 $f>200$ Hz（重点300 Hz–1.5 kHz）：检验 LCL 谐振、采样/PWM延时与死区；F2 的一阶 Padé 应改善相位/阻尼预测，若仍偏差大则比较二阶 Padé/显式采样保持。

输出“模型层次—频段—误差”矩阵/热图，误差用模态频率相对误差、阻尼比绝对/相对误差、实部误差及稳定边界临界参数误差表示，并据此给出**最小必要建模深度准则**（例如：仅研究<20 Hz慢模态可用F1；涉及中频/边界需F2/F3；高频EMT结论不能由未含延时的F0替代）。此创新点依赖E1/E2与参数辨识，建议作为工程验证亮点而非替代创新1–3的主线。

## 9. 详细技术路线与阶段验收

### 9.1 阶段路线图

```
P0 约定与参数台账
    ↓（统一 ω_s 轴系/符号/基准；确定 F0/F1/F2/F3 版本及 ε_wh,ε_d,ε_dc,ε_zv）
P1 一台GFM+一台GFL非线性模型（F0=28；F1含洗出=29；F2含Padé=33）
    ↓（F0→F1→F2逐项开关验证；加入虚拟阻抗、双向功率与CPL模型）
P2 m台GFM+n台GFL图论网络模型（通用 N_x 公式）
    ↓（m=n=1 退化到 P1；共模/差模与等效子系统接口预留）
P3 求解平衡点 + 解析/AD Jacobian A、B
    ↓（解析 vs 中心差分；检查洗出/延时/虚拟阻抗/CPL偏导）
P4 全阶特征值 + 阻尼/参与因子/模态形状/参数根轨迹
    ↓（识别 GFM 摇摆、PLL、电压/电流环、LCL、直流、双向模态）
P5 创新1：传统SRF阻抗 vs 频率-电流修正孤岛返回比 vs 全阶A
    ↓（频率导纳Yω、增广GNC、零模核对、解耦近似适用域）
P6 灵敏度/延拓：双向充放电×GFM占比×线路R/X×CPL比例；PLL上下双边界
    ↓（Hopf/实根边界、ηlow/ηhigh、SCR/ΓI/ΓD；创新2）
P7 多机共模/差模+SEMS/奇异摄动降阶→Routh/显式判据
    ↓（降阶误差、边界吻合；创新1解耦边界落地）
P7.5 创新3：洗出阻尼+前馈修正虚拟阻抗+参数协同优化
    ↓（全阶稳健寻优、Pareto/约束、优化前后稳定域对比）
P8 E1a/E1b/E2多工况闭环：小扰动辨识/充放电/CPL/饱和/优化前后
    ↓（创新4：F0/F1/F2/F3分频段误差边界与最小建模深度）
交付：V2公式与状态清单、代码/矩阵、平衡点、模态表、稳定域、判据、优化策略、EMT报告

```

### 9.2 阶段交付物与验收门槛

| 阶段 | 主要工作 | 交付物 | 建议验收门槛 | 
| ----- | ----- | ----- | ----- | 
| P0 | 定义 GFM 控制族、GFL外环、负荷、网络、基准/单位、参数范围；确定 F0/F1/F2/F3 开关及洗出、虚拟阻抗、Padé、直流环 | 符号表、参数台账、拓扑/工况清单、版本开关表、假设与不纳入范围 | 每个参数有物理意义/单位/来源；无符号冲突；D与m不共线；双向功率符号清楚 | 
| P1 | 推导单机对 F0/F1/F2（28/29/33阶）方程；纳入虚拟阻抗参考、洗出、Padé；可加RL→CPL负荷模型 | $\mathbf f(x)$ 与状态表、各版本阶数表、平衡点求解说明、洗出稳态证明 | 所有方程量纲一致；F0→F1→F2逐项新增状态可追踪；D与m独立；与平均值/EMT参考模型接线对应 | 
| P2 | 图论网络、通用可配置 $N_x(m,n)$、端口接口、共模/差模变换接口 | 通用状态空间/DAE 白皮书 | (1,1)代入与P1各版本逐项一致；(m,n)阶数及 $\epsilon$ 开关自动计算正确 | 
| P3 | 平衡点求解、Jacobian解析/AD及差分校验 | $x_0$、$A,B$、残差/误差报告 | 残差 $<10^{-10}$（标幺化）；Jacobian相对误差 $<10^{-6}$；无非物理零根/病态 | 
| P4 | 全阶特征值、阻尼、参与因子、模态形状、参数根轨迹 | 模态表、参与因子热图/稀疏模式、根轨迹数据 | 稳定判定与全阶特征值一致；主导模态有可解释状态证据 | 
| P5 | 创新1：建立GFL与GFM端口dq导纳、显式参考机GFM1 SRF、提取 $Y_\omega$ 与增广返回比；与传统虚拟SRF/全阶A对照；推导矩阵摄动解耦适用域 | 传统阻抗 vs 修正孤岛阻抗 vs 全阶误差表、频率端口增广阻抗、解耦误差界/适用域图 | 同一线性化模型；修正法在低频段消除/解释伪零模；临界频率/相位/稳定性与P4一致；给出传统法失效边界 | 
| P6 | 创新2：多参数延拓；PV出力0→1.2PL、储能放电/浮充/充电；GFM占比上下界；PLL带宽上下双边界；RL/CPL比例、R/X、惯量/阻尼、虚拟阻抗敏感度；Hopf/实根 | 灵敏度排序、充放电根轨迹、多维稳定域/边界、ηlow/high、PLL稳定窗、SCR/ΓI/ΓD | 边界经独立网格/全特征值复核；明确主导模态/失稳类型；若仅单边界需证据说明；CPL负增量电阻趋势可解释 | 
| P7 | 多机慢/快分块、共模/差模、奇异摄动Schur补、SEMS两机等效、Routh-Hurwitz显式判据；创新3控制与优化设计 | 降阶矩阵/近似条件、3–4阶Routh条件、解耦判据适用域、洗出阻尼+前馈修正虚拟阻抗框图、优化前后参数/Pareto | 降阶频率/阻尼误差达阈值；降阶判据与全阶分类一致；协同控制在约束内提升 $\zeta_{\min}$/谱裕度且不恶化其他模态 | 
| P8 | E1a/E1b/E2平均值→开关级多工况：小扰动辨识、双向充放电、CPL、饱和/延时、优化前后；创新4分频段误差归因 | 工况库、波形/频谱/Prony-ERA辨识、F0/F1/F2/F3误差矩阵、最小必要建模深度准则 | 模态频率/阻尼/边界趋势满足约定误差；优化在E2中有效；高频偏差归因于延时/LCL/开关并明确模型适用频段 | 

### 9.3 建议的建模实现架构（后续）

* 语言/工具：MATLAB/Simulink 控制与全阶模型，Python/Julia（或 MATLAB）符号/数值计算，PSCAD/EMTDC 或 Simulink Simscape Electrical 用于 EMT；具体工具以课题组现有许可为准。

* 代码模块：`params/`（参数与工况、双向储能功率映射）、`device_gfm.m`（含洗出、虚拟阻抗、Padé开关）、`device_gfl.m`（含PLL、可选DVC/Padé）、`load_cpl.m`（RL/CPL混合与 $\lambda_{\rm CPL}$）、`network_model.m`、`equilibrium.m`、`rhs_full.m`、`jacobian_ad.m`、`eigen_analysis.m`、`impedance_extract.m`（传统dq与 $Y_\omega$ 修正）、`frequency_port_model.m`、`continuation_boundary.m`（上下双边界/多稳定窗）、`gf_m_strength.py/.m`（$\Gamma_I,\Gamma_D$）、`multi_machine_reduction.m`（共模/差模、Schur/SEMS）、`co_design_opt.m`、`emt_identify.py/.m`。

* 每个版本保存：模型方程版本号、参数快照、工况编号、平衡点残差、A矩阵哈希/维度、特征值结果；同一稳定边界必须可由脚本重新生成，保证可追溯。

## 10. 建模前必须确认的输入与主要风险

### 10.1 需要课题组确认/提供的资料

1. GFM 采用 VSG 二阶摇摆还是纯一阶下垂；是否采用洗出（高通）瞬态阻尼及可用截止频率 $\omega_{hp}$；是否含二次调频、自适应惯量/阻尼；虚拟阻抗 $R_v,L_v$ 形式（静态/一阶动态/前馈修正）；电流限幅；外环电压/内环电流采样与具体解耦/前馈结构。

2. GFL 光伏的直流侧建模深度：理想恒压/恒功率电流源，或含直流电容电压环、MPPT/光照模型；是否含无功控制/功率外环；数字控制采样频率、计算与PWM延时 $T_d$（是否约 $1.5T_s$）。

3. 额定容量、线电压/频率、GFM/GFL台数及接入位置、LCL滤波器 $(L_1,C_f,L_2)$ 与馈线/母线间线路 $(R_{\rm line},L_{\rm line})$ 分列参数、变压器参数、储能双向DC/DC与电池容量/SOC范围、负荷组成及 RL/CPL 可调比例、CPL 电流响应时间常数；若启用 §3.7 并/离网拓展，还需确认主网等值阻抗 $(R_{\rm grid},L_{\rm grid})$（或目标 $\mathrm{SCR}_{\rm grid}$ 范围）及同期合闸阈值。

4. GFM/GFL PI参数、PLL带宽/阻尼、限幅/采样/控制延迟，以及哪些参数允许作为灵敏度/优化变量；PLL带宽可调下界/上界。

5. 基准工况及待研究工况（PV出力0至约1.2倍负荷、储能充电/放电/浮充、GFM台数/容量上下界、线路投切、负荷功率因数、CPL比例）及能量约束；长时充电时的SOC上限/限功率策略。

6. 最终 EMT 软件/平台及验收误差指标；是否后续需要 HIL；文献线索的正式出处（尚佳宇2025、郭小龙2025、Liu R. 2026 TPEL、Hu 2026、Leng 2026 TSTE、Wu 2024 TPEL）需补全题名/卷期/DOI并核对原文命题。

### 10.2 主要数学与数值风险

* **坐标与符号错误**：GFM/PLL 角度方向、q 轴定义、P/Q 正方向、$3/2$ 系数不统一会造成错误负阻尼结论。P0 阶段必须用简单平衡点功率/支路方程手算核对。

* **参数共线性与洗出相位**：V1 的 $D$ 与 $1/m$ 共线；V2 必须用 $x_{wh}$ 分离。但洗出滤波相位始终超前：截止频率 $\omega_{hp}$ 过小（$\tau_{wh}$ 过大）退化为近似纯阻尼且稳态频率恢复拖尾长，$\omega_{hp}$ 过大（$\tau_{wh}$ 过小）则实部有效阻尼被严重削弱并趋近纯微分放大噪声，故需扫描 $\omega_{hp}$ 并检查其模态参与；不能把 $D_g$ 当作任意大的“万能致稳”旋钮。

* **虚拟阻抗符号/作用**：必须同时实现 dq 两轴虚拟压降并保留 $\omega_g$ 变化对 $X_v=\omega_gL_v$ 的乘积项；固定大虚拟阻抗可能改善 GFM 电压刚度却恶化 GFL/PLL 交互，因此静态/动态/前馈修正应作为不同对照方案分别建模。

* **延时近似适用范围**：一阶 Padé 只在低频段相位近似良好，高频可能相位/幅度误差甚至非最小相位行为；F2/E2 对高频模态的偏差应比较二阶 Padé/显式离散延迟。Td 应实测/由定时确定并做不确定性扫描，不能假定 F2 一定比 F1 更准而无验证。

* **轴系频率偏移**：孤岛一次调频稳态频率非额定；公共轴系必须取 $\omega_s$，否则没有定常平衡点。整体旋转对称零特征值须规范剔除并明确报告。

* **积分器稳态**：求平衡点时不能把 PI 积分状态/滤波状态置零；要用稳态输出回代。

* **平衡点漂移**：参数灵敏度/稳定边界必须重新求 $x_0(p)$，只用旧平衡点的 $A(p)$ 会产生假边界。

* **全阶 vs 平均值/开关级**：平均值全阶模型无法预测开关纹波、超高频谐振、采样混叠、死区、饱和切换；这些只在 EMT 层检验，且不应把 EMT 高频数值振荡当成低频 Hopf。

* **DAE与零电容**：无并联电容母线会产生代数约束；强行加极小电容会引入非物理高频模态，需用描述系统或实测杂散参数。

* **重根/近重根**：多台同参数变流器会有近重/重特征值，参与因子/根轨迹排序会病态，应采用子空间/群组指标和足够精度。

* **Routh 数值病态与降阶错配**：高阶直接 Routh 不可靠；降阶必须由全阶参与因子/奇异摄动验证，符号计算帮助显式边界，但最终仍以全阶数值复核。

* **阻抗分块**：多机不能简单把各机 SISO 阻抗相加；必须用 MIMO 返回比/网络阻抗，并核对电流正方向和是否包含 GFM 闭环阻抗。

* **孤岛频域遗漏与伪零模**：固定SRF/冗余虚拟转子角的传统dq阻抗与本孤岛模型的公共轴系/频率端口不一致时，会产生冗余零特征值和低频误差。必须以参考机GFM1频率定义SRF，显式提取 $Y_\omega$ 并做增广返回比；传统法、修正法、全阶A三种结果必须同点同参数对照，零特征值须去规范后再比较。

* **非单调与多边界**：PLL带宽/增益、GFM占比、惯量/阻尼、虚拟阻抗均可能非单调；参数扫描必须覆盖整个可行域并记录所有稳定区间及对应主导模态，不能用局部单调假设外推。双边界结论也需警惕数值伪根/网格漏根，应结合连续延拓与边界转置性校验。

* **双向功率与CPL**：储能充电 $P_g<0$ 时直流/电池功率符号、电流限幅和双向DC/DC控制可能改变工作点稳定性质；不能只扫描放电侧。CPL 负增量电阻在低压/高占比时可能造成Hopf或电压失稳/代数奇异，$\lambda_{\rm CPL}$扫描需排除奇异点并区分小信号振荡与电压崩溃。SOC不应在短时小信号模型中当作快状态，但长时EMT/充电工况必须加能量约束。

* **EMT误差评价**：开关级模型含有PWM/采样延迟，小扰动模态辨识需保证线性区、足够信噪比和观测窗，频率/阻尼误差门限需事先约定。

## 11. 结论性建模路线摘要

建议以“**可配置 F0/F1/F2/F3 平均值全阶模型（单机对 F0=28、F1含洗出=29、F2含Padé=33、F3含GFL直流环=35；一般** $m,n$ **用 N_x 公式）→ 解析/AD Jacobian → 全阶特征值/参与因子 → 计及频率—电流导纳的孤岛修正阻抗与传统法对照 → 双向/CPL/非单调上下边界延拓 → 共模差模/SEMS降阶与Routh判据、解耦适用域 → 洗出阻尼+前馈修正虚拟阻抗协同优化 → E1a/E1b/E2分频段EMT验证**”为主线。先打通单机对 F0 到 F1/F2 的逐步开关与符号/数值一致性，再扩展多机并检验主导模态/稳定边界；Routh、最小GFM占比上下界、等效短路比/CSCR、GFM电流/阻尼强度 $\Gamma_I,\Gamma_D$ 都只作为经过全阶与EMT验证的解析/工程判据，不替代全阶特征值基准。

## 12. V2 关键缺口—修订位置—创新点落地矩阵

### 12.1 六处缺口的闭环处理清单

| 编号 | V1缺口 | V2修订位置 | 具体模型增补 | 后续验证产出 | 
| ----- | ----- | ----- | ----- | ----- | 
| G1 | $D_g$与$1/m_g$共线，灵敏度不可辨识 | §2.2.1/2.2.3、§4.3、P1 | 增加 $x_{wh,g}$，式(GFM-1')/洗出传递 $D_gs/(s+\omega_{hp})$；稳态频差仅由$m_g$决定；F1由28→29阶 | 固定$m_g$扫$D_g,\omega_{hp}$，稳态频差不变而动态阻尼变化；参与因子/根轨迹 | 
| G2 | 孤岛频域未含基波频率动态、冗余虚拟转子零模 | §7.3.1/7.3.2、P5 | 参考GFM1定义SRF；显式 $Y_{\omega,k}$ 频率—电流导纳与增广返回比；传统/修正/全阶三方法对比 | 低频/中频误差表、伪零模消除、传统法失效边界（创新1） | 
| G3 | 核心方程缺虚拟阻抗与数字延时 | §2.2.4(GFM-VI)、§4.3、§2.2.6(DELAY)、P1–P3 | d/q两轴 $R_v+j\omega_gL_v$ 虚拟压降；每轴一阶Padé全通延时状态 $x_{\tau d},x_{\tau q}$，$T_d\approx1.5T_s$；可配置阶数 $\epsilon_d,\epsilon_{zv}$ | F1/F2/E2频谱对比；300Hz–1.5kHz相位/阻尼误差量化（创新4） | 
| G4 | 工况缺储能双向与CPL比例 | §8.2 C2/C4/C5、§10 | $P_g>0$放电、≈0浮充、<0充电；$\lambda_{\rm CPL}\in[0,1]$；E2加双向DC/DC、SOC、DVC | 充/放电根轨迹、稳定域偏移、CPL负阻尼叠加/Hopf/奇异点（创新2） | 
| G5 | 多机降阶与GFM强度缺桥梁 | §7.1降阶五步、§6.5 $\Gamma_I,\Gamma_D,\Gamma_Z$、P6/P7 | 慢/快块Schur补、共模/差模、SEMS等效；候选GFM电流/阻尼强度与上下界 | 3–4阶Routh条件与全阶误差；多机算例的等效降阶、$\Gamma$边界 | 
| G6 | PLL“越低越好”误导，缺非单调双边界 | §6.3、§7.4、P6/C4 | 全范围追踪 $S_{K_{pll}}$，记录稳定窗/上下界/模态迁移；GFM占比也查上下界 | PLL上/下Hopf边界、$\eta_{\rm low},\eta_{\rm high}$、运行窗建议 | 

### 12.2 四个创新点及可落地边界

| 创新点 | 核心科学问题/增量 | 嵌入阶段 | 核心产出与对照 | 推荐度/难度与风险 | 
| ----- | ----- | ----- | ----- | ----- | 
| **创新1：计及母线频率动态的孤岛状态空间—广义阻抗统一分析与解耦边界** | 传统虚拟SRF阻抗丢频率动态易误判；回答修正阻抗与全阶一致性、何时可解耦/降阶 | P5、P7；§7.3.1–7.3.2、§7.1 | 频率—电流导纳 $Y_\omega$ 与无冗余零模增广返回比；传统阻抗/修正阻抗/全阶误差表；参与因子/矩阵摄动给出解耦适用域图 | ★★★★★，偏理论易出彩；主要风险是频率端口符号/分块与文献命题须核实，不能只讲概念必须给数值对照 | 
| **创新2：计及储能双向功率流与模式迁移的多维稳定运行域** | 题目是光储而非抽象GFM/GFL；充放电方向改变同步耦合/模态；GFM占比和PLL可能双边界 | P6、P8；§6.3/6.5、§8.2 C2/C4/C5 | 固定总负荷扫描$\rho_{\rm PV}=0\sim1.2$覆盖满放→浮充→满充；$\eta_{\rm GFM}$上下界、PLL上下双边界、R/X与CPL比例多维Hopf域；选址量化结论 | ★★★★★，紧扣题目、工作量最顺；风险是维度组合爆炸，应先用灵敏度筛参数、再用延拓而非全网格；SOC/能量约束说明清楚 | 
| **创新3：兼顾P–Q解耦与惯量—阻尼权衡的双层协同致稳控制与参数优化** | 从策略罗列升级为自己的控制结构+优化准则；解决阻尼/调频共线、虚拟阻抗对GFL负作用 | P7.5、P8；§7.4–7.5、§2.2 | 洗出瞬态阻尼+前馈修正虚拟阻抗/解耦；以最小阻尼比最大/谱裕度+惯量/频差/限幅约束优化 $(M_g,D_g,\tau_{wh},R_v,L_v,K_{pll})$；优化前后稳定域扩张与EMT验证 | ★★★★★，工科答辩最讨喜；风险是过拟合/参数切换不稳定，需全阶复核、EMT多工况、报告Pareto与物理可调范围 | 
| **创新4（可选进阶）：计及数字延时与直流侧动态的分层模型误差边界量化** | 平均值F层未计延时/DVC，中高频与开关级EMT偏差；需要最小必要建模深度准则 | P8、§2.2.6、§2.3.5、§8.1–8.3 | F1/F2/F3含 $1.5T_s$ Padé、光伏DVC/直流电容；分低<20Hz中20–200Hz高>200Hz对照F0/F1/F2/F3/E1b/E2的Prony/ERA误差矩阵与模型选择准则 | ★★★★☆，偏工程验证，可作锦上添花；风险是E2/慢仿真耗时与参数辨识误差，需控制工况规模，先把创新1–3主线做扎实 | 

### 12.3 创新点之间的递进关系与论文组织建议

四个创新不是并列堆砌，而是“**理论修正（创新1）→ 问题揭示（创新2）→ 控制提升（创新3）→ 模型可信度闭环（创新4）**”的递进：

1. 先用创新1解决“频域判据为何与全阶不一致、降阶/解耦何时可信”，为后续所有频域/解析结论提供可信框架。

2. 在该框架下用创新2系统揭示光储充放电双向、GFM占比上下限、PLL双边界、CPL/RX的稳定域与主模态迁移，形成论文的核心物理发现。

3. 针对创新2暴露的矛盾（$D$-$m$共线、惯量-阻尼、虚拟阻抗利弊、P-Q耦合），用创新3提出并验证自己的协同致稳结构与优化参数，形成工程贡献。

4. 创新4作为可选的验证深化，量化不同频段该用哪一层模型，给出方法适用边界；若时间紧可只做F1/F2/E1a/E1b延时+DVC对照，不必一开始做全量开关级扫参。

### 12.4 建议的论文/研究任务优先级

* **必做主线（建议先完成）**：G1洗出处理（P1）→ G2频率修正阻抗与解耦边界（P5/P7）→ G4双向/CPL工况与G6双边界（P6）→ 创新3协同控制（P7.5）→ P8平均值EMT闭环。该路线足以支撑一篇有理论深度和工程价值的硕士论文。

* **高性价比加做**：G3虚拟阻抗全阶嵌入与G5多机SEMS/共模差模降阶；使创新3/1落地更扎实。

* **可选加深/工程亮点**：G3延时F2与创新4的直流环/开关级误差边界；视计算资源、E2建模进度和论文篇幅决定。

* **不要提前宣称**：任何“GFM占比越高越稳/越低越稳”“PLL带宽越低越好”“某修正阻抗已在所有工况优于传统法”“优化后一定提升EMT阻尼”等结论，都必须等待相应阶段计算/仿真证据；本V2只规定检验方法与判定口径。