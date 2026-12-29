# 孤岛 GFM-ESS / GFL-PV 微电网 V2 建模与实验代码

本目录是 V2.2 技术路线（`../稳定性判据和技术路线/gfm_gfl_v2_2.md`）的 F 层/ E1a 层实现与实验复现代码。
详细结果、公式说明与未完成项见 **[建模与实验报告.md](建模与实验报告.md)**；模型/口径/状态的统一清单见 **[模型与实验总台账.md](模型与实验总台账.md)**；针对不足问题报告的逐项整改见 **[不足问题改进实施报告.md](不足问题改进实施报告.md)**。

## 目录

| 路径 | 内容 |
|---|---|
| `mg_default_params.m` | P0 参数台账（`'base'` 1 GFM + 1 GFL；`'extension'` 2 GFM + 3 GFL 三母线辐射网） |
| `mg_core_impl.m` | 全阶非线性 RHS（F 层与 Simulink 内嵌 RHS 的唯一来源） |
| `mg_pack.m`, `mg_layout.m` | 参数向量打包；状态索引/标签/数值尺度 |
| `mg_init_guess.m`, `mg_equilibrium.m` | 平启动初值与平衡点（含 ω_s、坐标规范） |
| `mg_jacobian.m`, `mg_jac_check.m`, `mg_eigs.m` | 复步/中心差分 Jacobian、独立校核、特征值与参与因子 |
| `mg_probe.m`, `mg_lin_model.m`, `mg_sim_run.m` | 一步分析；线性化 A,B,C,D；Simulink 批量运行封装 |
| `build_simulink_model.m` | 由 `mg_core_impl.m` 自动生成 `.slx`（RHS 代码内嵌到 MATLAB Function） |
| `run_baseline_analysis.m` | P0–P4：F0/F1/F2/F3 平衡点、Jacobian 校核、全阶模态、极点图/参与因子图 |
| `run_simulink_validation.m` | P8/E1a：Simulink vs 线性化、Prony 辨识、F0–F3 对照、PV 双向、扩展 F1/F2 |
| `run_sensitivity_core.m` | P6：洗出 D/τ_wh、PLL 带宽与 Hopf 上边界、PV 比例双向、GFM 容量占比边界 |
| `run_sensitivity_extra.m` | P6：CPL、PV×CPL 二维、线路阻抗/RX、虚拟阻抗、数字延时 Td、电感解耦 γ_dec |
| `run_gfm_share_plot.m` | 由 `sweep_gfm_share.csv` 重算 GFM 占比下边界并重绘图 |
| `run_p14_optimization_search.m`、`run_p14_finalize.m`、`mg_cosim_robust_objective4.m` | zrob4 10 维鲁棒优化与最终折中固化 |
| `run_p14_acceptance.m`、`run_p14_monte_carlo.m`、`run_p14_physical_mask.m`、`run_p14_exact_delay.m` | zrob4 12 工况/200 组 MC/物理可行域/精确纯延时复核 |
| `run_p15_soc_analysis.m` | SOC 分层控制 S1/S2 时域仿真与图件 |
| `run_all_p14p15.m` | 既有 16 步 `run_all` + zrob4/SOC 新分析的一键复现入口 |
| `run_all.m` | 一键重建模型 + 复现全部结果（约数分钟，需 MATLAB 工具箱） |
| `results/` | `baseline_summary.csv`、`modes_*.csv`、`sweep_*.csv`、`validation_*.csv`、`*.mat` |
| `figures/` | 20 张结果图（极点、参与因子、各扫描、EMT 对照） |

## 快速开始

```matlab
cd('D:\private\david\model\analysis');
addpath(pwd);

% 1) 平衡点与特征值（以基准 F1 为例）
p = mg_default_params('base');          % 'extension' 为扩展模型
[x0, ws, info] = mg_equilibrium(p);     % info.p 为含 ω_s 的参数结构体
R = mg_eigs(info.p, x0);                % R.lam / R.zeta / R.freq / R.pf / R.labels
disp(table(R.lam, R.zeta, R.freq));      % 含 1 个坐标规范零模

% 2) 运行已交付的 Simulink 模型（+0.2% 负荷导纳阶跃）
u0 = info.u0; u1 = u0; u1(1) = 1.002;
ut = timeseries([u0'; u0'; u1'], [0; 0.049999; 0.05]);
S = mg_sim_run('base_version2_F1', info.p, x0, ut, 1.2, 2e-4);
% S.X: N×Nt 状态, S.Y: ny×Nt 输出, S.t: 时间

% 3) 重建模型（可选）
build_simulink_model('base', struct('name','base_version2_F1','eps_d',0,'stop_time','2'));
```

Simulink 模型工作区变量：`parvec`（参数向量）、`x0`（平衡点初值）、`u_ts`（From Workspace 输入，默认常值 u₀）、`log_ts`（To Workspace 采样周期，默认 2e-4 s）。
用 `Simulink.SimulationInput` 可覆盖，例如：

```matlab
in = Simulink.SimulationInput('base_version2_F1');
in = in.setModelParameter('StopTime','1.2');
in = in.setVariable('u_ts', ut, 'Workspace', 'base_version2_F1');
out = sim(in);                        % out.log_x / out.log_y 为 Array 格式
```

## 模型开关与阶数

| 模型 | GFM 状态/台 | GFL 状态/台 | 总阶数 | 说明 |
|---|---:|---:|---:|---|
| base_version2_F0 | 14 | 10 | 28 | 无洗出（D 与 m 共线） |
| **base_version2_F1** | **15** | **10** | **29** | 推荐基准；洗出 + 虚拟阻抗 + 双 PI + LCL |
| base_version2_F2 | 17 | 12 | 33 | F1 + 一阶 Padé（Td=150 µs，dq 两轴各 +1） |
| base_version2_F3 | 17 | 14 | 35 | F2 + GFL 直流电压环（v_dc, ξ_dc） |
| extension_2gfm_3gfl_F0 | 14 | 10 | 74 | m=2, n=3, NB=3, NL=2 |
| **extension_2gfm_3gfl_F1** | **15** | **10** | **76** | 推荐扩展 |
| extension_2gfm_3gfl_F2 | 17 | 12 | 86 | 含 Td=150 µs Padé |
| extension_2gfm_3gfl_F3 | 17 | 14 | 92 | F2 + GFL 直流电压环，已生成 `.slx` |

其他 V2 模型（2026-12-27 整改后）：
- `base-model/base_version2_E2_lite.slx`：29 阶平均值 + 理想三相两电平 SPWM（Vdc=800 V、fc=10 kHz、固定步长 2 µs、默认停机 1.35 s；无直流电容/死区/限流）。
- `base-model/independent_1gfm_1gfl_simscape.slx`：1 GFM + 1 GFL 单母线 Simscape 物理 R/L/C 对照模型，独立 abc/dq 控制器，不调用 `mg_core_impl` 积分。
- `extension-model/extension_2gfm_3gfl_F1_opt.slx`、`_F2_opt.slx`：**zrob4** 改进鲁棒优化（k_ad=0.5 Ω、vset=1.08、Kpig=2.67、M=0.95×）。
- `extension-model/extension_2gfm_3gfl_F1_soc.slx`：78 阶 SOC 分层控制 E 层模型（76 电气 + 2 SOC）；`run_p15_soc_analysis.m` 复现 S1/S2。

全部 13 个 V2 模型已通过 `model_check(["all"]) = healthy`；总清单见 [模型与实验总台账.md](模型与实验总台账.md)。
zrob4/SOC 实施结果、未达标项与偏差说明见 [zrob4_soc改进实施报告.md](zrob4_soc改进实施报告.md)。

## 默认控制参数（节选）

`Kpvg=0.10, Kivg=20, Kpig=2.0, Kiig=600, gamma_iff=gamma_cdec=gamma_ff=1, gamma_dec=0`；
`Kp_pll=0.2177, Ki_pll=11.62, Kpip=2.0, Kiip=1500, gamma_ffp=gamma_decp=1`；
`D=3000, tau_wh=0.08, M=1273.24`；LCL `L1=1mH,R1=0.10Ω,Cf=50µF,L2=0.35mH,R2=0.05Ω`。
**注意 `gamma_dec=0`**：在 2 GFM 扩展网络中取 1 会激发约 21 Hz 交互失稳（见报告 §6.8）；这是基于全阶特征值的设计选择，不是笔误。

## 进阶实验（P5 / P6 完善 / P7 / P8 扩展）

详细结果见 **[P5_P6P7P8_进阶实验报告.md](P5_P6P7P8_进阶实验报告.md)**。新增脚本与数据：

| 脚本/文件 | 内容 |
|---|---|
| `mg_p5_build.m`, `mg_p5_tf.m`, `mg_p5_winding.m`, `mg_p5_eigerr.m`, `mg_coupling_index.m` | P5 设备/网络端口子模型、Y_ω、Z_s/H_s、返回比、广义 Nyquist 绕数、频段误差、模态耦合指标 ρ |
| `run_p5_impedance.m` | P5：修正 vs 传统 SRF vs 全阶、增广 GNC、临界边界对比、解耦适用域（`p5_*.csv`, `fig_p5_*.png`） |
| `mg_modify_param.m`, `run_p6_enhancements.m` | P6 完善：灵敏度排序、PLL/GFM 边界随线路阻抗延拓、工程裕度、Lv×Rv 二维图（`p6_*.csv`, `fig_p6_*.png`） |
| `mg_schur_reduce.m`, `mg_sems_reduce.m`, `run_p7_reduction.m` | P7：Schur r=4 降阶、四阶 Routh-Hurwitz 显式判据、共模/差模、SEMS 两子系统平衡截断（`p7_*.csv`） |
| `mg_cosim_objective.m`, `mg_cosim_robust_objective.m`, `mg_apply_z.m`, `run_p7_optimization_search.m`, `run_p7_optimization.m` | P7.5：9 参数协同优化（局部名义 + 8 工况鲁棒）、前后对比与稳定域边界（`p7_opt_*.csv`） |
| `run_p8_layers.m` | P8：F0–F3 相对 F1 的频段误差矩阵、各层 E1a Prony、F1 多工况 Prony、E2-lite 开关级小阶跃验证（`p8_*.csv`, `fig_p8_E2_lite_step.png`） |

## 针对《不足问题与改进建议报告》的整改（当前最终版）

详细报告见 **[不足问题改进实施报告.md](不足问题改进实施报告.md)**。新增/更新内容：

| 脚本/文件 | 内容 |
|---|---|
| `mg_cosim_robust_objective3.m`, `run_p12_optimization_search.m` | 新 9 工况鲁棒优化（加入 PV0.2、电压/频率/有源阻尼/惯量约束，k_ad=2 Ω、vset=1.07），输出 `p7_opt_ext_robust3.mat` |
| `run_p9_highfreq.m`, `run_p9_opt_summary.m` | 全频段/高频 LCL、k_ad 扫掠、Padé 临界延时扫描；zrob3 参数/工况/边界汇总 |
| `run_p10_E2_improved.m` | E2-lite 0.7 s 预稳态 + 3% 阶跃 + 100 µs 开关周期同步平均 + GFM 频率 Prony |
| `ind_gfm_ctrl.m`, `ind_gfl_ctrl.m`, `ind_prepare.m`, `build_independent_simscape.m`, `run_independent_validation.m` | 独立 Simscape 物理电路（1 GFM+1 GFL）及跨平台校验 |
| `run_p11_p1_checks.m`, `run_p11_mac_layers.m`, `run_p11_kjump.m` | 灵敏度排序、GNC W=P−Z/P=0 校验、参与因子 MAC（pMAC）配对、η_low(k) 跳变机理 |
| `run_p12_monte_carlo.m`, `run_p12_loadstep.m` | 200 组 ±15% MC；10% 负荷阶跃基线/优化对比 |
| `build_all_models.m` | 重新生成全部 12 个 V2 模型 |

**已知限制（改进后仍保留）**：E1b 以 F2/F3 平均值+Padé/DVC 近似，未独立实现采样保持/限幅/抗饱和；精确 e^{-jωTd} 返回比替换未做（一阶 Padé 在 1455.6 Hz 相位误差 9.71°、2000 Hz 21.39°）；E2-lite 无完整直流侧/器件/死区/限流，且 Prony 对阶次/窗敏感；紧凑 SEMS 等效未完成；C6/C7/非线性 PV/并离网未做。新 zrob3 的临界延时约 191 µs（1.28×150 µs，基线 533 µs），是残余 P0 风险；10% 负荷阶跃下新方案 RoCoF/最低点比基线差（惯量代价）；见改进实施报告 §2.1、§2.6、§4。

## 复现完整结果

```matlab
cd('D:\private\david\model\analysis');
run_all;
```

`run_all` 会自动调用 `build_all_models()` 重建 12 个 V2 `.slx`，重跑基线/验证/P5/P6/P7/P8 与全部整改实验；完整结果写入 `results/` 与 `figures/`。新优化搜索约 3 分钟，单独放在 `run_p12_optimization_search.m`（若 `results/p7_opt_ext_robust3.mat` 不存在，`run_all` 会跳过改进版汇总）。若只需快速检查：`run_baseline_analysis; run_simulink_validation;`。

## 环境

- MATLAB R2027a Prerelease (27.1) / Simulink 27.1（本次验证环境）
- Optimization Toolbox（fsolve）、Control System Toolbox（ss/lsim）、Signal Processing Toolbox（prony, butter, filtfilt）
- 所有计算均为 SI 单位、峰值不变空间矢量；详细公式、参数与结果解释见 [建模与实验报告.md](建模与实验报告.md)。
