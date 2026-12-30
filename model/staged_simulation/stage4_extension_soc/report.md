# 第4阶段：扩展模型 SOC 控制多工况验证报告

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
阶段目录：`D:\private\david\model\staged_simulation\stage4_extension_soc`

本阶段在扩展模型中启用 SOC（State of Charge，荷电状态）分层控制，状态数由 76 增加到 78，新增两台 GFM 的 SOC 状态。四组工况沿用第 3 阶段的 PV 和负荷设定，重新运行 8 s 或 60 s。三组非对称 SOC 初值下，SOC 差值都减小。高光伏工况下，控制器把 PV 输出降低 86.04 kW，GFM 由深度充电转为接近零功率，SOC 没有越过 0.90。

![SOC 轨迹总览](figures/soc_overview.png)

## 1. SOC 控制结构与参数

阶段模型为 [s4_extension_soc.slx](models/s4_extension_soc.slx)，由 `extension_2gfm_3gfl_F1_soc.slx` 复制并固化默认工况参数。Simulink 结构检查返回 `healthy`。

控制由三部分组成。GFM 有功下垂系数按 SOC 自适应调整，低 SOC 机组少放电，高 SOC 机组少充电。GFM 在 SOC 接近 0.85 或 0.15 时叠加光滑功率偏置，使 SOC 偏离缓冲区后改变出力。GFM 频率超过 50.20 Hz 时，PV 通过公共频率反馈降低有功指令，PV 有功用 softplus 函数平滑处理，避免 max 运算破坏可微性。

SOC 状态按 `dSOC/dt = -P_f / E_eq` 积分，其中 `E_eq=1.5 MJ`。这个容量是加速等值容量，远小于真实电池容量，用来在数十秒内观察控制方向，不能用于推断真实电池的充放电时间尺度。

| 参数 | 数值 |
|---|---:|
| SOC 参考值 | 0.5 |
| 自适应下垂指数 | 1.0 |
| 高 SOC 缓冲区中点 | 0.85 |
| 低 SOC 缓冲区中点 | 0.15 |
| 缓冲区过渡宽度 | 0.025 |
| 高 SOC 偏置增益 | 0.02 倍 GFM 额定容量，即 2 kW |
| 低 SOC 偏置增益 | 0.1 倍 GFM 额定容量，即 10 kW |
| 弃光启动频率 | 50.20 Hz |
| 弃光斜率 | 1.25 p.u./Hz |
| 等效容量 | 1.5 MJ |
| SOC 控制模式 | 2，SOC 作为动态状态积分 |

驱动源模型与第 3 阶段的区别只有 SOC 控制开关、SOC 参数和初始 SOC。网络、线路、负荷、LCL 和电流环参数保持不变。

## 2. 四组工况的 SOC 与电气结果

第 3 阶段与第 4 阶段的 PV 和负荷条件一致，SOC 初值按工况设置。下表列出 SOC、电压、频率和末态功率。

| 工况 | SOC1 初值至末 1 s 均值（终时刻值） | SOC2 初值至末 1 s 均值（终时刻值） | SOC 差值（末 1 s 均值 / 终时刻值） | 电压峰值标幺范围 | GFM 频率范围 | GFM 总有功 | PV 总输出 |
|---|---|---|---|---:|---:|---:|---:|
| 额定工况 | 0.750 至 0.479（0.460） | 0.250 至 0.081（0.071） | 0.500 至 0.398（0.390） | 0.9277 至 0.9487 | 50.0146 至 50.0601 Hz | 88.019 kW | 184.139 kW |
| 低光伏工况 | 0.850 至 0.325（0.288） | 0.650 至 0.192（0.163） | 0.200 至 0.132（0.126） | 0.8785 至 0.9237 | 49.5728 至 49.8738 Hz | 196.871 kW | 60.561 kW |
| 高光伏工况 | 0.820 至 0.891（0.891） | 0.820 至 0.891（0.891） | 0 至约 0 | 0.9598 至 0.9655 | 50.5254 至 50.5579 Hz | -1.395 kW | 288.798 kW |
| 负荷阶跃工况 | 0.800 至 0.521（0.501） | 0.350 至 0.112（0.095） | 0.450 至 0.409（0.406） | 0.8872 至 0.9569 | 50.0021 至 50.0781 Hz | 109.065 kW | 184.228 kW |

表中括号内为仿真终时刻（8 s 或 60 s）的瞬时 SOC（已补充写入 [s4_summary.csv](results/s4_summary.csv) 的 `SOC*_final` 与 `SOC_gap_final` 列），用于与第 5 阶段的终时刻口径对齐。因 `E_eq=1.5 MJ` 为加速容量，SOC 在末 1 s 内仍以较大斜率变化，终时刻 SOC 差值降幅大于末 1 s 均值口径（额定：-22.06% vs -20.37%；低光伏：-37.23% vs -33.77%；负荷阶跃：-9.78% vs -9.04%）。

额定工况下，SOC1 下降 0.271，SOC2 下降 0.169。高 SOC 机组的放电量比低 SOC 机组多 0.102，SOC 差值由 0.500 降到 0.398，减小 20.37%。GFM 总有功为 88.019 kW，与第 3 阶段的 87.908 kW 只差 0.111 kW。母线电压范围为 0.9277 至 0.9487 pu，与第 3 阶段接近。

低光伏工况下，两台 GFM 需要承担约 240 kW 的功率缺额。SOC1 由 0.850 降到 0.325，SOC2 由 0.650 降到 0.192，SOC 差值由 0.200 降到 0.132，减小 33.77%。GFM 总有功为 196.871 kW，与第 3 阶段的 196.583 kW 接近。GFM1 电流有效值为 165.644 A，比第 3 阶段的 152.321 A 高 8.75%。

高光伏工况下，PV 总输出由无 SOC 时的 374.840 kW 降到 288.798 kW，减少 86.042 kW，相对第 3 阶段下降 22.95%。相对 360 kW 的设定值，PV 输出下降 19.78%。GFM 总有功由 -72.385 kW 变为 -1.395 kW，充电功率幅值减少 70.990 kW。SOC 由 0.820 升到 0.8908，两台 GFM 的 SOC 差值约为 0.0000019，接近完全一致。

负荷阶跃工况下，SOC1 由 0.800 降到 0.521，SOC2 由 0.350 降到 0.112，SOC 差值由 0.450 降到 0.409，减小 9.04%。阶跃前母线相电压峰值为 0.9409 pu，阶跃后稳态为 0.9301 pu，最低值为 0.8872 pu，与第 3 阶段的 0.8873 pu 基本一致。GFM 等值频率由 50.0781 Hz 降到 50.0029 Hz。

![高光伏工况 SOC 控制响应](figures/s4_pv_high_response.png)

## 3. SOC 均衡与防过充的效果

额定、低光伏和负荷阶跃三组工况的 SOC 差值都减小，方向与设定一致。高 SOC 机组承担更多放电，低 SOC 机组少放电。额定工况 SOC 差值减少 0.102，低光伏减少 0.068，负荷阶跃减少 0.041。三者都没有出现 SOC 差值反向扩大。

高光伏工况的 SOC 从 0.820 升到 0.891，60 s 内没有越过 0.90。PV 输出下降 86.042 kW，GFM 充电功率幅值从 72.385 kW 降到 1.395 kW。母线电压范围为 0.9598 至 0.9655 pu，比第 3 阶段的 0.9727 至 0.9814 pu 低。GFM1 电流有效值为 41.294 A，比第 3 阶段的 70.708 A 低 41.60%。GFL1 电流有效值为 139.861 A，比第 3 阶段的 178.409 A 低。

高光伏工况的 GFM 频率为 50.5254 至 50.5579 Hz，高于第 3 阶段的 50.4810 Hz。机理上，高 SOC（0.891）且 `Δω>0` 时，自适应下垂系数 `m_eff = m_droop·(0.891/0.5)^1.0 ≈ 1.782·m_droop` 接近翻倍，同时 `P0=60 kW` 未变并叠加高 SOC 偏置 `+2 kW`，导致即使 GFM 功率降至 `-0.7 kW/台`，下垂频差仍由 `0.481 Hz` 升至约 `0.558 Hz`。该结果支持“防过充和限制充电功率有效”，不支持“过频已被消除”的结论。

## 4. 与第 3 阶段的同工况对比

![第3阶段与第4阶段对比](figures/stage3_vs_stage4.png)

对比结果显示，SOC 控制对额定、低光伏和负荷阶跃工况的末态 GFM 总有功影响很小，三者变化分别为 0.111 kW、0.288 kW 和 0.036 kW。高光伏工况的 GFM 总有功变化 70.990 kW，PV 总输出变化 86.042 kW，是四组工况中差异最大的一组。

频率方面，SOC 控制在额定工况把 GFM 末态频率从 50.0802 Hz 降到 50.0162 Hz，在负荷阶跃工况从 50.0274 Hz 降到 50.0029 Hz。低光伏工况的 GFM 末态频率从 49.8085 Hz 降到 49.6320 Hz，最低值降到 49.5728 Hz，频率偏差比无 SOC 时更大。高光伏工况的末态频率从 50.4810 Hz 升到 50.5578 Hz。

电流方面，SOC 控制使额定工况 GFM1 电流增加 18.77%，低光伏工况增加 8.75%，高光伏工况下降 41.60%。低光伏工况的电流增加和频率下降说明，SOC 均衡与低 SOC 出力限制会让高 SOC 机组承担更多功率，同时系统整体缺额没有得到补充。模型没有低频减载，也没有低 SOC 切负荷逻辑，这一工况的代价应在后续控制设计中单独处理。

## 5. 其他工况图件

| 工况 | 动态响应 | 电压电流波形 |
|---|---|---|
| 额定工况 | [s4_nominal_response.png](figures/s4_nominal_response.png) | [s4_nominal_waveforms.png](figures/s4_nominal_waveforms.png) |
| 低光伏工况 | [s4_pv_low_response.png](figures/s4_pv_low_response.png) | [s4_pv_low_waveforms.png](figures/s4_pv_low_waveforms.png) |
| 高光伏工况 | [s4_pv_high_response.png](figures/s4_pv_high_response.png) | [s4_pv_high_waveforms.png](figures/s4_pv_high_waveforms.png) |
| 负荷阶跃工况 | [s4_load_step_response.png](figures/s4_load_step_response.png) | [s4_load_step_waveforms.png](figures/s4_load_step_waveforms.png) |

## 6. 适用边界

SOC 状态采用 1.5 MJ 加速等值容量，观察的是控制方向和几十秒内的相对趋势，不能据此给出真实电池的充放电时间。模型仍是三相平衡基波平均值模型，不包含开关谐波、PWM 死区、DC-DC 动态、电池电压随 SOC 的变化和温度效应。高 SOC 工况的 SOC 末值为 0.891，距离 0.90 上限仍有约 0.009，60 s 窗口内的渐近行为已在结果中给出。

## 7. 文件清单

| 内容 | 文件 |
|---|---|
| 阶段模型 | [s4_extension_soc.slx](models/s4_extension_soc.slx) |
| 四工况汇总 | [s4_summary.csv](results/s4_summary.csv) |
| 与第3阶段对比 | [stage3_vs_stage4.csv](results/stage3_vs_stage4.csv) |
| 指标总览图 | [conditions_overview.png](figures/conditions_overview.png) |
| SOC 轨迹图 | [soc_overview.png](figures/soc_overview.png) |
| 阶段对比图 | [stage3_vs_stage4.png](figures/stage3_vs_stage4.png) |
| 额定工况数据 | [s4_nominal_metrics.csv](results/s4_nominal_metrics.csv)，[s4_nominal_waveforms_abc.csv](results/s4_nominal_waveforms_abc.csv)，[s4_nominal_envelope.csv](results/s4_nominal_envelope.csv) |
| 低光伏工况数据 | [s4_pv_low_metrics.csv](results/s4_pv_low_metrics.csv)，[s4_pv_low_waveforms_abc.csv](results/s4_pv_low_waveforms_abc.csv)，[s4_pv_low_envelope.csv](results/s4_pv_low_envelope.csv) |
| 高光伏工况数据 | [s4_pv_high_metrics.csv](results/s4_pv_high_metrics.csv)，[s4_pv_high_waveforms_abc.csv](results/s4_pv_high_waveforms_abc.csv)，[s4_pv_high_envelope.csv](results/s4_pv_high_envelope.csv) |
| 负荷阶跃工况数据 | [s4_load_step_metrics.csv](results/s4_load_step_metrics.csv)，[s4_load_step_waveforms_abc.csv](results/s4_load_step_waveforms_abc.csv)，[s4_load_step_envelope.csv](results/s4_load_step_envelope.csv) |
