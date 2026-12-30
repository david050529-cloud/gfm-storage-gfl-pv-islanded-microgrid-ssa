# 第3阶段：扩展模型多工况仿真验证报告

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
阶段目录：`D:\private\david\model\staged_simulation\stage3_extension_conditions`

本阶段在扩展模型上运行四组工况，分别覆盖额定运行、低光伏出力、高光伏出力和负荷阶跃。四组仿真都从各自的平衡点启动，76 个状态全程为有限值，没有出现发散。低光伏工况暴露出末端母线欠压和 GFM 电流偏高的问题，高光伏工况出现 GFM 吸收有功和过频的问题。

![扩展模型四工况指标总览](figures/conditions_overview.png)

## 1. 工况设计与模型设置

阶段模型为 [s3_extension_F1.slx](models/s3_extension_F1.slx)，由现有扩展模型 `extension_2gfm_3gfl_F1.slx` 复制并固化默认工况参数。Simulink 结构检查返回 `healthy`。四个工况共享同一网络、控制参数和线路参数，仅改变 PV 出力设定和负荷导纳。

| 工况 | PV 出力 | 负荷 | 持续时间 | 说明 |
|---|---|---:|---:|---|
| 额定工况 | 60 kW/台，共 180 kW | 300 kW + j80 kvar | 8 s | 平衡点启动，参数不变 |
| 低光伏工况 | 20 kW/台，共 60 kW | 300 kW + j80 kvar | 8 s | PV 降至额定值的约三分之一 |
| 高光伏工况 | 120 kW/台，共 360 kW | 300 kW + j80 kvar | 60 s | 观察长期反送功率和过频 |
| 负荷阶跃工况 | 60 kW/台，共 180 kW | 2.0 s 时由 300 kW 增至 330 kW | 8 s | 负荷导纳变为 1.10 |

所有工况使用 Fixed-step、ode4、1e-5 s 步长，To Workspace 采样周期 1 ms。高光伏工况为 60001 个采样点，其余三个工况各为 8001 个采样点。每个工况都保存了三相电压电流波形、有效值包络、原始状态和指标文件。

## 2. 四组工况的电压与频率结果

| 工况 | 母线相电压峰值标幺范围 | 母线电压有效值稳态 | GFM 等值频率范围 | GFM 频率稳态 | GFM 总有功 | PV 总输出 |
|---|---:|---:|---:|---:|---:|---:|
| 额定工况 | 0.9279 至 0.9485 | 0.9409 pu | 50.0802 Hz | 50.0802 Hz | 87.908 kW | 184.139 kW |
| 低光伏工况 | 0.8787 至 0.9238 | 0.9064 pu | 49.8085 Hz | 49.8085 Hz | 196.583 kW | 60.562 kW |
| 高光伏工况 | 0.9727 至 0.9814 | 0.9766 pu | 50.4810 Hz | 50.4810 Hz | -72.385 kW | 374.840 kW |
| 负荷阶跃工况 | 0.8873 至 0.9568 | 0.9301 pu | 50.0274 至 50.0802 Hz | 50.0274 Hz | 109.029 kW | 184.229 kW |

表中电压标幺以 326.6 V 相电压峰值为基准，频率为 GFM 惯量状态对应的等值频率。额定工况的母线电压范围为 0.9279 至 0.9485 pu，末端 Bus3 最低，这与第 2 阶段一致。

低光伏工况的母线电压降到 0.8787 至 0.9238 pu，GFM 频率降到 49.8085 Hz，GFM 有功增加到 196.583 kW。GFM1 输出电流有效值从额定工况的 75.676 A 增到 152.321 A，增加约一倍。该工况没有低频减载或低压保护，因此系统靠 GFM 下垂承担缺额，运行点偏离额定值较远。

高光伏工况的 GFM 总有功为 -72.385 kW，两台 GFM 转入充电状态吸收 PV 富余功率。GFM 频率升到 50.4810 Hz，母线电压升到 0.9727 至 0.9814 pu。GFM1 电流有效值为 70.708 A，GFL1 为 178.409 A。60 s 内状态保持稳定，说明在没有 SOC 控制和弃光控制时，系统能吸收这部分功率，但运行点长期偏离 50 Hz。

负荷阶跃工况在 2.0 s 把负荷导纳变为 1.10。阶跃前母线相电压峰值为 0.9409 pu，阶跃后稳态为 0.9301 pu，稳态相对降幅为 1.155%。阶跃后的最低值为 0.8873 pu，相对阶跃前下降 5.694%，最低点位于末端 Bus3。GFM 等值频率由 50.0802 Hz 降到 50.0274 Hz，变化 0.0528 Hz。GFM 总有功由 87.908 kW 增到 109.029 kW，承担了负荷增量。

## 3. 阶跃瞬间的母线频率测量值

负荷阶跃工况的母线频率测量值在 2.0 s 出现 48.068 至 52.481 Hz 的瞬时范围，随后回到 50.027 Hz。该范围与 GFM 等值频率的 50.027 至 50.080 Hz 明显不同，原因在于母线频率由母线电压的导数计算，负荷导纳跳变会让导数出现一个采样点的突变。GFM 的惯量状态没有同步出现相同幅度的摆动。

评价旋转惯量和一次调频时应看 GFM 等值频率。评价母线频率测量通道的抗扰性时，应保留这个瞬时尖峰，因为它反映了导数型测频对负荷突变的敏感性。

## 4. 工况图件

各工况的动态响应图和三相对称波形图如下。

| 工况 | 动态响应 | 电压电流波形 |
|---|---|---|
| 额定工况 | [s3_nominal_response.png](figures/s3_nominal_response.png) | [s3_nominal_waveforms.png](figures/s3_nominal_waveforms.png) |
| 低光伏工况 | [s3_pv_low_response.png](figures/s3_pv_low_response.png) | [s3_pv_low_waveforms.png](figures/s3_pv_low_waveforms.png) |
| 高光伏工况 | [s3_pv_high_response.png](figures/s3_pv_high_response.png) | [s3_pv_high_waveforms.png](figures/s3_pv_high_waveforms.png) |
| 负荷阶跃工况 | [s3_load_step_response.png](figures/s3_load_step_response.png) | [s3_load_step_waveforms.png](figures/s3_load_step_waveforms.png) |

## 5. 结果解释与后续接口

四组工况都没有出现数值发散。额定工况和负荷阶跃工况的电压、频率处于可控范围，负荷阶跃后电压最低值为 0.8873 pu，GFM 等值频率变化只有 0.0528 Hz。低光伏工况的末端电压低于 0.90 pu，GFM1 电流翻倍，说明系统在缺额较大时依赖 GFM 过载出力。高光伏工况的 GFM 有功为负，说明富余 PV 功率全部由 GFM 吸收，缺少 SOC 上限保护和弃光控制。

这些结果确定了第 4 阶段的验证重点：在相同 PV 和负荷条件下加入 SOC 分层控制，观察 SOC 均衡、过充限制和功率分配变化，同时检查低光伏工况的频率与电流代价。

## 6. 文件清单

| 内容 | 文件 |
|---|---|
| 阶段模型 | [s3_extension_F1.slx](models/s3_extension_F1.slx) |
| 四工况汇总 | [s3_summary.csv](results/s3_summary.csv) |
| 工况参数 | [conditions.csv](results/conditions.csv) |
| 指标总览图 | [conditions_overview.png](figures/conditions_overview.png) |
| 额定工况数据 | [s3_nominal_metrics.csv](results/s3_nominal_metrics.csv)，[s3_nominal_waveforms_abc.csv](results/s3_nominal_waveforms_abc.csv)，[s3_nominal_envelope.csv](results/s3_nominal_envelope.csv) |
| 低光伏工况数据 | [s3_pv_low_metrics.csv](results/s3_pv_low_metrics.csv)，[s3_pv_low_waveforms_abc.csv](results/s3_pv_low_waveforms_abc.csv)，[s3_pv_low_envelope.csv](results/s3_pv_low_envelope.csv) |
| 高光伏工况数据 | [s3_pv_high_metrics.csv](results/s3_pv_high_metrics.csv)，[s3_pv_high_waveforms_abc.csv](results/s3_pv_high_waveforms_abc.csv)，[s3_pv_high_envelope.csv](results/s3_pv_high_envelope.csv) |
| 负荷阶跃工况数据 | [s3_load_step_metrics.csv](results/s3_load_step_metrics.csv)，[s3_load_step_waveforms_abc.csv](results/s3_load_step_waveforms_abc.csv)，[s3_load_step_envelope.csv](results/s3_load_step_envelope.csv) |

