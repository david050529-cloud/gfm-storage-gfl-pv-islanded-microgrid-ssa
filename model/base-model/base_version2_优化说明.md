# base_version2：1 台 GFM-ESS + 1 台 GFL-PV 孤岛微电网模型（V2）

依据 `../稳定性判据和技术路线/gfm_gfl_v2_2.md` 的 F1/F2/F3 建模口径，在 `base_version1.slx` 基础上重建。
详细公式、结果、实验与未完成项见 `../analysis/建模与实验报告.md`；P5/P6完善/P7/P8扩展见 `../analysis/P5_P6P7P8_进阶实验报告.md`；最新整改（zrob3、高频/延时审计、有源阻尼、独立 Simscape 对照、E2 改进辨识）与统一清单见 `../analysis/不足问题改进实施报告.md` 和 `../analysis/模型与实验总台账.md`。

## 文件

| 文件 | 阶数 | 说明 |
|---|---:|---|
| `base_version1.slx` | 14+13 内部状态 | **原始模型，保留未改**（审查报告见 `base_version1_模型审查报告.md`） |
| `base_version2_F0.slx` | 28 | 无洗出（V1 共线阻尼特例） |
| **`base_version2_F1.slx`** | **29** | **推荐基准**：VSG 洗出 + 虚拟阻抗 + 电压/电流双 PI + LCL；GFL SRF-PLL + 电流 PI + LCL + 恒功率电流指令 |
| `base_version2_F2.slx` | 33 | F1 + 一阶 Padé 数字延时（Td=150 µs，dq 两轴各 1 状态/台） |
| `base_version2_F3.slx` | 35 | F2 + GFL 直流电压环（v_dc、ξ_dc） |
| `base_version2_E2_lite.slx` | 29 | E2-lite 理想三相两电平 SPWM 开关函数（Vdc=800 V、10 kHz、固定步长 2 µs、log_ts=10 µs；无直流电容/死区/限流），用于开关纹波/静态均值及 3% 阶跃频率模态辨识；默认 StopTime=1.35 s（0.7 s 预稳态 + 0.6 s 阶跃） |
| `independent_1gfm_1gfl_simscape.slx` | Simscape 物理 | 1 GFM + 1 GFL 单母线独立 Simscape 物理电路与 abc/dq 控制器（不调用 `mg_core_impl.m` 积分），用于跨平台交叉校验 |

## 相对 v1 的主要优化

1. **GFM 由一阶下垂升级为 VSG + 洗出**：Mω̇ = P₀−P_f−Δω/m−D(Δω−x_wh)，τ_wh ẋ_wh=Δω−x_wh；稳态频率只由 m 决定，D 只提供暂态阻尼（md §2.2.3 / GFM-1′）。
2. **加入静态虚拟阻抗**：v_c*^v = V* − (R_v+jω_g L_v)i_o，dq 两轴保留 ω_g L_v 乘积项（GFM-VI）。
3. **完整电压/电流双 PI + LCL**：外环带入电流前馈、电容交叉解耦；内环带电感解耦、电容电压前馈；6 个 LCL 物理状态（L1,R1,Cf,L2,R2）。
4. **GFL 升级**：SRF-PLL（δ_p、ξ_pll）+ 电流 PI + LCL；默认 MPPT 恒功率电流指令 i_Ld*=2P_pv/(3v_bd^pll)，保留恒功率负增量电阻效应。
5. **网络/负荷**：100 µF 母线电容 + 80 kW+j20 kvar 动态 RL 负荷（支持 λ_CPL 一阶 CPL 扩展）；τ_P=τ_Q=10 ms 功率测量低通。
6. **参数化**：全部参数由 `analysis/mg_default_params.m` 管理；Simulink 模型工作区变量 `parvec`、`x0`、`u_ts`、`log_ts` 可由 `Simulink.SimulationInput.setVariable(...,'Workspace',模型名)` 覆盖，便于批量工况实验。
7. **F/E 同源**：模型中的 `MicrogridRHS` MATLAB Function 由 `analysis/mg_core_impl.m` 自动生成（开关/维数固化），与 F 层矩阵使用完全相同的方程。

## 关键整定结论（务必注意）

- v1 的 PI（0.01/50、3/2000）不能直接用于含内环+LCL+虚拟阻抗的 F1：初始会激发 55–62 Hz GFM 电压/电流环交互失稳；最终采用 `Kpvg=0.10, Kivg=20, Kpig=2.0, Kiig=600`。
- **默认 `gamma_dec=0`**（电感交叉解耦关闭）：在单机对中取 1 也稳定，但在 2 GFM 扩展网络中取 1 会激发约 21 Hz 的交互失稳（α=+57.8 s⁻¹、ζ=−0.398）。为保持两套模型控制器参数一致，基准也取 0。若课题组希望保留 γ_dec=1，需要重新整定并复核（本次未找到同时满足 F1/F2 延时的低增益组合；强行提高内环增益会使 F2 失稳）。
- R1=0.10 Ω、R2=0.05 Ω 作为无源阻尼；LCL 高频模态阻尼仍较低（F1 ζ_min=0.031 @1.77 kHz），属平均值模型的正常现象，需有源阻尼/开关级模型进一步研究。

## 基线验证（F1 默认工况）

- 平衡点：f₀=50.021544 Hz，ω_s=314.294633 rad/s，P_g=35.691 kW，Q_g=12.704 kvar，P_pv=40.602 kW，Q_pv=3.579 kvar，V_bus=316.87 V（相电压峰值，约 388.2 V 线电压 rms；因线路/虚拟阻抗压降及 Q-V 下垂略低于 400 V）。
- 残差 max|dx|=2.18×10⁻⁹；复步 vs 中心差分 Jacobian 相对 Frobenius 误差 5.6×10⁻¹¹；规范零模 −1.08×10⁻¹⁴。
- 全阶特征值：α=−10.723 s⁻¹（GFM1 洗出慢实模）；低频（<500 Hz）最小阻尼 ζ=0.2608 @34.87 Hz（GFM 电压/电流环模态）；还有 GFL PLL 模态 7.893 Hz、ζ=0.5671。全频段最小 ζ=0.031 @1.77 kHz（LCL）。
- `model_check(["all"]) = healthy`；平衡点初值下 0.5/1.2 s 仿真状态漂移 0；+0.2% 负荷导纳阶跃时，Simulink 非线性响应与全阶线性化模型所有输出相对 Frobenius 误差 2.33×10⁻⁴，状态 1.84×10⁻⁴；Prony 辨识 34.769 Hz、ζ=0.2598，与特征值误差 0.29%/0.0010。
- 主要参数扫描：洗出 D/τ_wh、PLL 上边界（275.4 Hz）、PV 双向、GFM 容量占比（η_low≈0.0081）、CPL、线路/RX、虚拟阻抗、数字延时（失稳区间 500–600 µs 之间）详见报告 §6。

## 使用

```matlab
addpath('D:\private\david\model\analysis');
p = mg_default_params('base'); [x0,ws,info] = mg_equilibrium(p);
u0=info.u0; u1=u0; u1(1)=1.002;
ut = timeseries([u0';u0';u1'],[0;0.049999;0.05]);
S = mg_sim_run('base_version2_F1', info.p, x0, ut, 1.2, 2e-4);
```

模型内部结构：`Parameters(Constant parvec)`, `Disturbance(From Workspace u_ts)`, `Clock`, `MicrogridRHS(x,t,par,u) -> dx,y`, `Integrator(IC=x0)`, `log_x`, `log_y`, `Scope_y`。求解器 Fixed-step ode4、FixedStep=1e-5 s、默认 StopTime=2 s；To Workspace 采样 log_ts=2e-4 s（Array）。输出 y 顺序：
`[Pg; Qg; ωg; Ppv; Qpv; ωpll; Vbus; fbus; Prl; Qrl]`（基准：10 个通道；ω 为 rad/s，fbus 为 Hz，Vbus 为相电压峰值，Prl/Qrl 为 RL 负荷实际功率）。
