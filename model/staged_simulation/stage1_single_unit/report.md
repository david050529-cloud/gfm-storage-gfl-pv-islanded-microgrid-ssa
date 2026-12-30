# 第1阶段：单机对基准模型时域验证报告

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
阶段目录：`D:\private\david\model\staged_simulation\stage1_single_unit`

本阶段使用项目最小模型，即一台构网型储能变流器（GFM-ESS，100 kVA）和一台跟网型光伏变流器（GFL-PV，60 kVA）接在同一条 400 V 母线上。模型从平衡点启动，在 2.0 s 把负荷导纳提高 5%，仿真持续到 6 s。29 个状态全程为有限值，三相电压和电流保持对称，阶跃后系统回到稳定运行点。

![单机对模型电压电流波形](figures/s1_base_nominal_step5_waveforms.png)

![单机对模型动态响应](figures/s1_base_nominal_step5_response.png)

## 1. 验证对象与运行条件

模型由 `base_version2_F1.slx` 复制为本阶段的 [s1_single_unit_base_F1.slx](models/s1_single_unit_base_F1.slx)，结构和方程保持原样。Simulink 结构检查返回 `healthy`，未发现未连接端口、悬空连线或 Stateflow 语法问题。

| 项目 | 设置 |
|---|---|
| 网络 | 单母线，1 台 GFM-ESS，1 台 GFL-PV |
| 状态数 | 29 |
| GFM 有功基准 | 40 kW |
| PV 有功设定 | 40 kW |
| 负荷 | 80 kW + j20 kvar |
| 扰动 | 2.0 s 时负荷导纳乘以 1.05 |
| 母线电压基准 | 400 V 线电压有效值，326.6 V 相电压峰值 |
| 求解器 | Fixed-step，ode4，步长 1e-5 s |
| 记录方式 | To Workspace，采样周期 1 ms，6001 个采样点 |

负荷阶跃由 From Workspace 输入第 1 个通道给出，PV 出力保持不变。波形数据由 GFM 和 GFL 的本地 dq 状态反变换到公共三相坐标得到，母线电压由母线 dq 状态反变换得到。

## 2. 电压、电流与功率响应

母线相电压峰值标幺从阶跃前的 0.9702 降到稳态后的 0.9675，相对降幅为 0.275%。阶跃瞬间的最低值为 0.9486，相对阶跃前下降 2.22%。按 400 V 线电压基准折算，最低值约为 379.4 V 线电压有效值。

| 指标 | 阶跃前 | 阶跃后稳态 | 全过程极值 |
|---|---:|---:|---:|
| 母线相电压峰值标幺 | 0.9702 | 0.9675 | 0.9486 至 0.9752 |
| GFM 等值频率 | 50.0215 Hz | 50.0044 Hz | 50.0044 至 50.0215 Hz |
| GFM 有功 | 35.691 kW | 39.116 kW | 见波形数据 |
| PV 输出有功 | 40.602 kW | 40.605 kW | 见波形数据 |
| GFM1 输出电流有效值 | 55.23 A | 60.511 A | 见波形数据 |
| GFL1 输出电流有效值 | 59.71 A | 59.879 A | 见波形数据 |

负荷导纳增加 5% 后（按恒阻抗支路 `P ∝ V²/R`，受母线电压低于 1 pu 及进一步跌落影响，实际有功增量约 3.43 kW，低于标称 4 kW），GFM 有功由 35.691 kW 升到 39.116 kW（+3.425 kW），承担了主要增量。PV 出力从 40.602 kW 变为 40.605 kW，保持在设定值附近，说明该阶段 PV 采用恒功率控制。母线电压有效值由 224.06 V 降到 223.44 V，变化幅度较小。

GFM 等值频率由 50.0215 Hz 降到 50.0044 Hz，变化 0.0171 Hz。母线频率由母线电压导数计算得到，在 2.0 s 阶跃瞬间出现 48.765 至 50.806 Hz 的单采样尖峰，随后回到 50.004 Hz 附近。该尖峰来自负荷导纳突变引起的电压导数跳变，与 GFM 转子或惯量状态的频率摆动不是同一量。报告中的频率范围因此同时列出 GFM 等值频率和母线频率测量值。

三相波形在最后 0.1 s 内保持对称。GFM1 三相电流峰值约为 85 A，GFL1 约为 84 A，母线相电压峰值约为 310 V。平均值模型不产生开关纹波，因此波形以 50 Hz 基波为主。

## 3. 动态指标与稳定性判断

阶跃后电压在约 0.1 s 内回到稳态附近，负荷增加后电压只降低 0.275%，GFM 等值频率只降低 0.0171 Hz。GFM 有功上冲在阶跃瞬间达到约 40.2 kW，随后回落到 39.1 kW，未出现持续振荡。

阶段结论是：单机对基准模型在额定工作点附近承受 5% 负荷阶跃时保持稳定，电压和频率偏差有限，GFM 能承担负荷增量，PV 保持恒功率输出。该结果作为后续扩展网络和 SOC 控制的对照基线。

## 4. 适用边界

模型是三相平衡的基波平均值模型，状态中包含 LCL 滤波器、电压外环、电流内环、虚拟阻抗、洗出阻尼和 SRF-PLL。它不包含开关器件、PWM 谐波、死区、直流母线纹波、电池 DC-DC 动态和 SOC 状态。波形和指标适合判断控制层在小扰动下的稳定性，不能用于开关频率附近的谐波或故障穿越结论。

## 5. 文件清单

| 内容 | 文件 |
|---|---|
| 阶段模型 | [s1_single_unit_base_F1.slx](models/s1_single_unit_base_F1.slx) |
| 汇总指标 | [s1_base_nominal_step5_metrics.csv](results/s1_base_nominal_step5_metrics.csv) |
| 三相电压电流波形 | [s1_base_nominal_step5_waveforms_abc.csv](results/s1_base_nominal_step5_waveforms_abc.csv) |
| 有效值、功率和频率包络 | [s1_base_nominal_step5_envelope.csv](results/s1_base_nominal_step5_envelope.csv) |
| 原始状态与输出 | [s1_base_nominal_step5_raw.mat](results/s1_base_nominal_step5_raw.mat) |
| 复现用配置 | [s1_base_nominal_step5_config.mat](results/s1_base_nominal_step5_config.mat) |
| 波形图 | [s1_base_nominal_step5_waveforms.png](figures/s1_base_nominal_step5_waveforms.png) |
| 动态响应图 | [s1_base_nominal_step5_response.png](figures/s1_base_nominal_step5_response.png) |
