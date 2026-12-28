# extension-model：2 台 GFM-ESS + 3 台 GFL-PV 孤岛微电网（三母线辐射网络）

依据 `../稳定性判据和技术路线/gfm_gfl_v2_2.md` §3（通用 m 台 GFM + n 台 GFL 图论网络）搭建；设备模型与基准 `../base-model/base_version2_*.slx` 同源同参数。
详细公式、特征值、实验与未完成项见 `../analysis/建模与实验报告.md`；P5/P6完善/P7/P8扩展见 `../analysis/P5_P6P7P8_进阶实验报告.md`（历史快照，含 GFM 占比下界、PLL 上界、旧 `zrob2` 优化对照）；当前最新整改（`zrob3`、高频/延时审计、有源阻尼、10% 负荷阶跃与蒙特卡洛）见 `../analysis/不足问题改进实施报告.md` 与 `../analysis/模型与实验总台账.md`。

## 拓扑

```
Bus1 (Cb=100uF) ──Line1 (R=0.05Ω, L=0.4mH)── Bus2 (Cb=100uF) ──Line2 (R=0.08Ω, L=0.6mH)── Bus3 (Cb=100uF)
 ├─ GFM-ESS1 (100 kVA, P0=60kW)                ├─ GFM-ESS2 (100 kVA, P0=60kW)                └─ GFL-PV3 (60 kVA, 60kW)
 ├─ GFL-PV1 (60 kVA, 60kW)                     ├─ GFL-PV2 (60 kVA, 60kW)
 └─ RL Load1 (120kW+j30kvar)                   └─ RL Load2 (100kW+j30kvar)                    └─ RL Load3 (80kW+j20kvar)
```

- 所有设备经自身 LCL（L1=1 mH, R1=0.10 Ω, Cf=50 µF, L2=0.35 mH, R2=0.05 Ω）接入所连母线；每台 GFM/GFL 通过 `bus_gfm`/`bus_gfl` 指定接入母线。
- 母线电容 100 µF/母线；联络线为公共 dq 轴系动态 RL 支路（2 条线、4 个状态）；RL 负荷 3 条（6 个状态）。
- 总容量：GFM 2×100=200 kVA，GFL 3×60=180 kVA，η_GFM=0.5263；总负荷 300 kW + j80 kvar。

## 文件与阶数

| 文件 | GFM/台 | GFL/台 | 总阶数 | 说明 |
|---|---:|---:|---:|---|
| `extension_2gfm_3gfl_F0.slx` | 14 | 10 | 74 | 无洗出 |
| **`extension_2gfm_3gfl_F1.slx`** | **15** | **10** | **76** | **推荐基准**；洗出 + 虚拟阻抗 + 双 PI + LCL |
| `extension_2gfm_3gfl_F2.slx` | 17 | 12 | 86 | F1 + 一阶 Padé（Td=150 µs，dq 两轴/台） |
| `extension_2gfm_3gfl_F3.slx` | 17 | 14 | 92 | 加 GFL 直流环（DC 环 v_dc、ξ_dc） |
| `extension_2gfm_3gfl_F1_opt.slx` / `_F2_opt.slx` | 15/17 | 10/12 | 76/86 | `zrob3` 九工况改进鲁棒协同优化参数模型（`k_ad=2 Ω`、`vset=1.07`、默认 `gamma_dec=0`；复现参数：`R3 = load('results/p7_opt_ext_robust3.mat'); p = mg_default_params('extension','k_ad',R3.k_ad); p.Vpk = R3.vset*p.Vpk; p = mg_apply_z(p, R3.zrob3);`，旧 `zrob2` 仅保存在 `results/p7_opt_ext_robust2.mat` 作历史对照） |

状态排列（F1，76 阶）：GFM1/GFM2 各 15 状态（1–15、16–30）；GFL1/GFL2/GFL3 各 10 状态（31–40、41–50、51–60）；Bus1–3 的 v_d,v_q（61–66）；Line1–2 的 i_d,i_q（67–70）；Load1–3 的 RL 电流（71–76）。详细索引与标签见 `../analysis/mg_layout.m` / `results/modes_ext_*.csv`。

## 基线结果

- 平衡点：ω_s=314.663362 rad/s（f₀=50.08023 Hz），最大残差 7.3×10⁻¹⁰；Jacobian 复步 vs 差分相对误差 6.4×10⁻¹¹（F1）。规范零模 8.1×10⁻¹⁴。
- 稳态功率（F1）：GFM1 43.954 kW + j26.713 kvar，GFM2 43.954 kW + j28.405 kvar；GFL1–3 分别 61.359/61.365/61.415 kW（Q 5.084/5.086/5.110 kvar）；母线电压峰值 309.79/309.05/303.06 V（对应线电压约 379.4/378.5/371.2 V rms，Bus3 最低）。
- 全阶特征值：α=−10.437 s⁻¹；低频（<500 Hz）最小阻尼 **ζ=0.1527 @27.226 Hz**（GFM1/GFM2 的 xi_id/xi_vd 主导，两台 GFM 经网络耦合）；GFM 机间相对摆模 2.776 Hz、ζ=0.513（GFM1/GFM2 delta 主导）；三台 GFL 的 PLL 模态 7.71/7.84/7.89 Hz、ζ≈0.54–0.56；全频段最小 ζ=0.0077 @1455.6 Hz（GFL3 末端 LCL 模态）。F2：α=−10.437 s⁻¹、全频段 ζ_min=0.0329 @2119 Hz、低频 ζ=0.1230 @27.39 Hz。
- **重要：默认 `gamma_dec=0`**。在扩展模型中若 γ_dec=1，F1 出现 α=+57.83 s⁻¹、21.19 Hz、ζ=−0.398 的交互失稳（F2 α=+56.73、20.83 Hz），故最终统一取 0；基准单机对中 γ_dec=1 也稳定，但为保持两套模型控制参数一致也取 0。详见报告 §3.3/§6.8。
- `model_check(["all"]) = healthy`；F1 Simulink 与全阶线性化在 +0.2% 负荷阶跃下输出相对误差 4.77×10⁻⁴、状态 3.94×10⁻⁴；F2 同样稳定运行且末态频率与 F1 一致。

## 扩展模型上做的关键扫描（详见报告 §6–§7）

- PLL 固有频率上界 Hopf：F1 **139.32 Hz**、F2 **151.61 Hz**（ζ_pll=0.707 同步缩放）；0.02 Hz 到上界内无下边界 Hopf，但低带宽时 α→0⁻、ζ_min 在 30–40 Hz 出现低谷（F1 0.0697@30.57 Hz、F2 0.0445@30.52 Hz）。
- PV 比例 0→1.2：GFM 总有功 +251.58→−72.39 kW（放电→浮充→充电），f₀ 49.671→50.481 Hz，ζ_min,low 0.259→0.083；ρ=1.2 时 α 由 −10.44 升至 −9.43（仍稳定）。扫描范围内无失稳，但充电侧阻尼下降趋势明确。
- GFM 容量占比（固定 GFL 60 kVA/台，缩放 Sg 与 M、m、n_q）：**下边界 η_low=0.15163（Sg=16.085 kVA，Hopf，npos=2）**；低于此值如 Sg=15 kVA 时 α=+0.863、7.8 Hz 振荡发散；高于此值先改善至约 η=0.625（α=−10.75）再随 Sg 增大向 0⁻ 回落（η=0.9955 时 α=−0.090）。上限扫描至 η≈0.9955 未见穿越虚轴，但“趋近 1 时裕度消失”，不能据此认为 GFM 越多越稳。
- 数字延时 Td：默认 150 µs；500 µs 时 F2 α=−9.61、ζ_min,low=0.0299@259.75 Hz、全频段 ζ_min=0.0038；600 µs 时 α=+81.2、npos=8（241.6 Hz 失稳）。建议将实测采样/PWM 延时纳入 E1b/E2 校核，当前 150 µs 约剩 3–4 倍 Td 裕度。
- 线路阻抗/R-X、CPL、虚拟阻抗等扩展模型/基准对照见报告 §6.5–6.6。

## 使用

```matlab
addpath('D:\private\david\model\analysis');
p = mg_default_params('extension'); [x0,ws,info] = mg_equilibrium(p);
u0=info.u0; u1=u0; u1(1)=1.002;
ut = timeseries([u0';u0';u1'],[0;0.049999;0.05]);
S = mg_sim_run('extension_2gfm_3gfl_F1', info.p, x0, ut, 1.2, 2e-4);
```

Simulink 结构、模型工作区变量（`parvec`,`x0`,`u_ts`,`log_ts`）与基准模型相同；求解器 Fixed-step ode4，FixedStep=1e-5 s，默认 StopTime=2 s，To Workspace 采样 2e-4 s。输出 y 顺序（27 通道）：
`[Pg1;Pg2; Qg1;Qg2; ωg1;ωg2; Ppv1..3; Qpv1..3; ωpll1..3; Vbus1..3; fbus1..3; Prl1..3; Qrl1..3]`。
