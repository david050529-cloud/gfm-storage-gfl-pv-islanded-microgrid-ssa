# 第5阶段：公共电网接口与平滑并离网切换验证报告

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
阶段目录：`D:\private\david\model\staged_simulation\stage5_grid_interface`

第5阶段在第4阶段 SOC 控制模型上增加公共电网戴维南等值支路、连续化静态并网开关和 GFM 预同步控制，状态数由 78 增加到 85。经模态诊断后，本阶段已实施控制策略改进：将预同步频率前馈与非线性 SOC 自适应下垂解耦（改用固定 `m_droop`）、将符号过渡宽度 `w_soc` 放宽至 `2π×0.05 rad/s` 并对 `m_eff` 钳位在 `[0.5, 1.5]×m_droop`、为预同步 PI 增加条件积分抗饱和，并将同期频率判据扩展至全部 GFM。本报告记录改进模型下的额定长时序结果，85 个状态全程有限，五个工况及改进前后对比见 [多工况报告](conditions/report.md) 与 [stage5_before_after.csv](results/stage5_before_after.csv)。

![公共电网接口与切换响应](figures/stage5_nominal_switching_switching_response.png)

![重合闸附近局部波形](figures/stage5_nominal_switching_reclose_zoom.png)

## 1. 公共电网接口与切换控制

阶段模型为 [s5_grid_interface_soc.slx](models/s5_grid_interface_soc.slx)，由第4阶段模型复制后替换 RHS 并更新模型工作区变量得到。模型保留第4阶段的 76 个电气状态和 2 个 SOC 状态，追加 7 个状态，分别为并网支路 dq 电流两个、STS 电导一个、预同步相位积分器一个、预同步频率修正滤波状态一个、预同步电压积分器一个、预同步电压修正滤波状态一个。

公共电网接在 Bus1，即 GFM1 和 GFL1 所在母线。电网按理想三相电压源串联等效阻抗建模，电压为 400 V 线电压有效值，频率为 50 Hz，相电压峰值为 326.6 V。电网阻抗取 `Rg=0.02 Ω`、`Lg=0.25 mH`，按总变流容量 380 kVA 折算的短路比约为 5.2。

| 参数 | 数值 |
|---|---:|
| 公共电网相电压峰值 | 326.6 V |
| 公共电网频率 | 50 Hz |
| 电网等效电阻 | 0.02 Ω |
| 电网等效电感 | 0.25 mH |
| 接入点 | Bus1 |
| STS 电导时间常数 | 0.01 s |
| 断开支路电流衰减时间常数 | 0.02 s |
| 预同步相位比例增益 | 4.0 rad/s per rad |
| 预同步相位积分增益 | 3.0 |
| 预同步电压比例增益 | 0.5 V/V |
| 预同步电压积分增益 | 2.0 |
| 预同步输出滤波时间常数 | 0.05 s |
| 预同步修正量释放时间常数 | 0.5 s |
| 同期相位差阈值 | 2° |
| 同期电压差阈值 | 2% 额定电压 |
| 同期频率差阈值 | 0.05 Hz |

电网支路电流正方向定义为从微网 Bus1 流向公共电网。支路方程为 `Lg di/dt = v_bus1 - v_grid - Rg i - j ω Lg i`，Bus1 的 KCL 方程减去 `k_sw i_grid`。`k_sw` 是按一阶惯性在 0 和 1 之间变化的连续电导，用来代替理想硬开关。支路断开时，支路电流按 0.02 s 时间常数衰减到零，避免状态突变。

预同步控制器同时作用于两台 GFM。相位误差取 `θ_grid-θ_Bus1`，经带条件积分抗饱和的 PI 后形成两台 GFM 的频率参考修正量 `domega_sync`，并按基准下垂系数 `m_droop`（而非随 SOC 非线性变化的 `m_eff`）折算为有功参考修正，避免 `d(domega_sync/m_eff)/d(dw)` 在低 SOC 且 `domega_sync>0` 时引入强负阻尼。电压误差取 `V_grid-V_Bus1`，经带抗饱和的 PI 后叠加到两台 GFM 的电压参考。预同步使能时修正量按 0.05 s 滤波，退出时按 0.5 s 释放。同期判据要求相位差 `< 2°`、电压差 `< 2% V_g` 且**所有 GFM** 与电网频差均 `< 0.05 Hz`；合闸请求只在同期判据同时满足时生效，`k_sw` 超过 0.5 后保持合闸状态并自动退出预同步。

指标定义方面，本版将重合闸并网电流峰值拆分为**合闸瞬态窗口峰值**（`reclose_Ipeak_50ms_A`，取 `[tClose, tClose+0.05 s]`）和**恢复过程窗口最大值**（`reclose_Ipeak_250ms_A`，取 `[tClose, tClose+0.25 s]`，同时保留原字段 `reclose_Ipeak_A` 与其对齐），避免将预同步修正量释放期间向稳态并网电流的爬坡误读为合闸冲击电流；并新增 `first_sync_ok_s` 显式记录同期判据首次满足时刻。

模型输出在原有 27 个通道后增加 13 个通道，包括 PCC 有功和无功、并网支路 dq 电流、PCC 电压、电网电压、相位误差、电压误差、STS 电导、预同步频率修正、预同步电压修正、同期就绪标志和合闸命令。

## 2. 单组切换时序

为了让切换过程从稳定的并网点开始，先执行 8.5 s 的并网初始化。初始化从带 SOC [0.95, 0.90] 的孤岛平衡点启动，在 0.5 s 投入预同步，在 4.5 s 发出合闸请求并自动合闸，随后自动退出预同步，到 8.5 s 得到并网稳态初值。正式切换时序开始时，两台 GFM 的 SOC 为 0.6239 和 0.5768。

正式的 11 s 切换时序如下。

| 时间 | 事件 | 控制状态 |
|---:|---|---|
| 0 至 1.5 s | 并网稳态 | 合闸请求为 1，预同步关闭 |
| 1.5 s | 分闸离网 | 合闸请求变为 0，STS 电导按 0.01 s 时间常数下降到 0 |
| 1.5 至 3.0 s | 孤岛运行 | GFM 保持构网控制，SOC 控制保持使能 |
| 3.0 s | 投入预同步 | 两台 GFM 根据 PCC 与电网误差调整频率和电压参考 |
| 5.393 s | 同期判据首次满足 | `first_sync_ok_s = 5.393 s`，等待合闸请求 |
| 7.0 s | 发出重合闸请求 | 同期判据已持续满足，STS 电导立即上升 |
| 7.007 s | 重合闸时刻 | STS 电导超过 0.5，记为重合闸时刻 |
| 7.007 至 11.0 s | 并网运行 | 合闸后预同步自动退出，修正量按 0.5 s 时间常数释放 |

重合闸时刻由同期判据决定，不由固定时间直接合闸。改进后同期判据在 5.393 s 首次满足（改进前原数据实测为 5.681 s，早期版本报告误写为 6.677 s），7.0 s 发出请求后 STS 电导立即上升，在 7.007 s 超过 0.5。

## 3. 分闸离网过程

分闸前系统处于并网稳态，PCC 电压为 319.43 V，GFM 频率为 50 Hz，PCC 有功为 18.74 kW，按本文符号为向电网送出有功。PCC 无功为 -48.27 kvar，负值表示微网从电网吸收无功。并网支路电流 dq 分量为 37.5 A 和 101.3 A。

分闸指令在 1.5 s 发出后，STS 电导从 1 快速下降到 0.129 用时约 20 ms，支路电流随之衰减。GFM 保持构网控制，没有切换控制结构，负荷由 GFM 自主承担。

| 指标 | 数值 |
|---|---:|
| 分闸前 PCC 电压 | 319.43 V |
| 离网过程 PCC 电压最低值 | 307.92 V |
| 离网过程 PCC 电压最低标幺 | 0.9428 pu |
| 离网过程 GFM 频率最低值 | 50.0000 Hz |
| 离网过程 GFM 频率最高值 | 50.0856 Hz |
| 孤岛阶段末段 PCC 电压 | 309.80 V |
| 孤岛阶段末段 GFM 频率 | 50.0808 Hz |
| PCC 电压进入孤岛末值 ±2% 所需时间 | 约 0.01 s |

离网过程 PCC 电压相对分闸前下降 3.6%，GFM 频率最高上升 0.0856 Hz，随后进入 50.08 Hz 附近的孤岛运行点。PCC 电压在分闸后一个 10 ms 采样点内已经进入孤岛末值的 ±2% 范围，后续没有持续振荡。分闸时联络线仍有无功和有功交换，因此这是带交换功率的按计划分闸，没有实现联络线功率先归零再分闸。

## 4. 预同步与重合闸过程

预同步在 3.0 s 投入，投入时刻（`t=3.000 s`）PCC 与电网相位差为 -45.33°（3.031 s 处达最负值附近，改进前最负值 -45.85°），PCC 电压为 309.80 V，低于电网 326.6 V。预同步控制器先拉低两台 GFM 的频率，使 PCC 相位追赶电网，随后抬升两台 GFM 的电压参考，使 PCC 电压接近 326.6 V。预同步期间 GFM 频率最低 49.634 Hz，没有出现发散。

7.007 s 重合闸时刻，相位差为 0.204°，电压差为 0.072 V，同期就绪标志为 1。

| 重合闸指标 | 数值 |
|---|---:|
| 预同步投入时刻 | 3.000 s |
| 同期判据首次满足时刻 | 5.393 s |
| 重合闸时刻 | 7.007 s |
| 预同步到合闸用时 | 4.007 s |
| 合闸时相位差 | 0.204° |
| 合闸时电压差 | 0.072 V |
| 合闸 50 ms 瞬态电流峰值（+0.026 s） | 19.94 A |
| 合闸 250 ms 恢复窗口电流最大值（+0.250 s） | 38.84 A |
| 合闸窗口 PCC 有功最小值 | -9.75 kW |
| 合闸窗口 PCC 电压范围 | 323.81 至 326.61 V |
| 退出预同步后 PCC 电压终值 | 319.45 V |
| 退出预同步后 PCC 电压标幺终值 | 0.9781 pu |
| 退出预同步后 GFM 频率终值 | 49.9999 Hz |
| 退出预同步后 PCC 有功终值 | 18.09 kW |
| 退出预同步后 PCC 无功终值 | -48.00 kvar |

合闸局部放大图已扩展至 `[tClose-0.05 s, tClose+0.25 s]`，清晰区分了合闸瞬间（`+0.026 s`）的局部电流峰值 **19.94 A** 与预同步修正量释放过程中向稳态电流（`107.05 A`）爬坡在 `+0.250 s` 处达到的 **38.84 A**。PCC 有功短时达到 -9.75 kW，较改进前的 -11.03 kW 进一步减小。退出预同步后电压与功率经约 1 s 平滑过渡回并网稳态点，无振荡。

## 5. 电压电流波形与 SOC

最后 0.1 s 的 Bus1 三相电压、GFM1 三相电流和 GFL1 三相电流保持三相对称，波形以 50 Hz 基波为主。GFM1 和 GFL1 电流峰值约为 120 A 和 125 A，与终态并网运行点一致。

![切换终态电压电流波形](figures/stage5_nominal_switching_waveforms.png)

并网电流幅值在分闸后衰减到零，在重合闸瞬间达到 19.94 A 局部峰值（250 ms 恢复窗口最大值 38.84 A），随后平滑回落并建立稳态交换功率。切换时序结束时的 SOC 为 0.2083 和 0.1646，均未越过 0.05 下限。

## 6. 平滑性判断与适用边界

重合闸的平滑性由同期判据保证。合闸时相位差 0.204°，电压差 0.072 V，50 ms 合闸瞬态电流峰值 19.94 A，PCC 电压变化范围为 323.81 至 326.61 V。预同步退出时采用 0.5 s 释放时间常数，将电压与功率过渡分摊到约 1 s，消除了修正量直接切除带来的阶跃。

分闸离网没有额外的模式切换，GFM 依靠电压源自同步外特性接管负荷。PCC 电压最低 307.92 V，GFM 频率最高 50.0859 Hz，系统在约 0.01 s 内进入孤岛末值的 ±2% 范围。分闸时仍有 18.74 kW 和 -48.27 kvar 的联络线交换功率，后续若要求联络线功率先归零再分闸，需要增加计划离网功率转移外环。

本报告记录额定长时序基准，低光伏、高光伏、负荷阶跃和弱电网的验证结果见 [多工况报告](conditions/report.md)。模型是三相平衡基波平均值模型，公共电网按理想电压源处理，不包含电网频率波动、电压跌落、变压器饱和、保护动作、开关电弧、限流和故障穿越。STS 用连续电导代替机械开关，不包含开关弹跳和同期失败的重复合闸逻辑。预同步同时调节两台 GFM，依赖集中控制器获取 PCC 与电网的相位和幅值。

## 7. 文件清单

| 内容 | 文件 |
|---|---|
| 阶段模型 | [s5_grid_interface_soc.slx](models/s5_grid_interface_soc.slx) |
| 阶段脚本 | [run_stage5.m](run_stage5.m)，[build_stage5_model.m](build_stage5_model.m)，[mg_core_stage5.m](mg_core_stage5.m) |
| 参数与布局 | [stage5_params.m](stage5_params.m)，[stage5_pack.m](stage5_pack.m)，[stage5_layout.m](stage5_layout.m) |
| 汇总指标 | [stage5_nominal_switching_metrics.csv](results/stage5_nominal_switching_metrics.csv) |
| 时序数据 | [stage5_nominal_switching_timeseries.csv](results/stage5_nominal_switching_timeseries.csv) |
| 三相波形 | [stage5_nominal_switching_waveforms_abc.csv](results/stage5_nominal_switching_waveforms_abc.csv) |
| 原始状态 | [stage5_nominal_switching_raw.mat](results/stage5_nominal_switching_raw.mat) |
| 并网初始化状态 | [pretest_grid_state.mat](results/pretest_grid_state.mat) |
| 切换响应图 | [stage5_nominal_switching_switching_response.png](figures/stage5_nominal_switching_switching_response.png) |
| 重合闸局部图 | [stage5_nominal_switching_reclose_zoom.png](figures/stage5_nominal_switching_reclose_zoom.png) |
| 终态波形图 | [stage5_nominal_switching_waveforms.png](figures/stage5_nominal_switching_waveforms.png) |
| 多工况报告 | [conditions/report.md](conditions/report.md) |
