# 光储微电网五阶段分阶段仿真交付

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
交付目录：`D:\private\david\model\staged_simulation`

该目录保存了从单机对基准模型到扩展模型、再到多工况、SOC 控制和公共电网接口的五阶段仿真结果。每个阶段都有独立的模型、三相电压电流波形、有效值包络、原始状态、指标文件和 Markdown 报告。原始 `base-model`、`extension-model` 和 `analysis` 目录未被改写。

| 阶段 | 内容 | 阶段模型 | 报告 |
|---|---|---|---|
| 第1阶段 | 1 台 GFM-ESS 和 1 台 GFL-PV，2.0 s 时加 5% 负荷阶跃 | [s1_single_unit_base_F1.slx](stage1_single_unit/models/s1_single_unit_base_F1.slx) | [第1阶段报告](stage1_single_unit/report.md) |
| 第2阶段 | 2 台 GFM-ESS 和 3 台 GFL-PV，三母线，2.0 s 时加 5% 负荷阶跃 | [s2_extension_F1.slx](stage2_extension/models/s2_extension_F1.slx) | [第2阶段报告](stage2_extension/report.md) |
| 第3阶段 | 扩展模型四工况，分别为额定、低光伏、高光伏和 10% 负荷阶跃 | [s3_extension_F1.slx](stage3_extension_conditions/models/s3_extension_F1.slx) | [第3阶段报告](stage3_extension_conditions/report.md) |
| 第4阶段 | 扩展模型启用 SOC 分层控制，重复四工况 | [s4_extension_soc.slx](stage4_extension_soc/models/s4_extension_soc.slx) | [第4阶段报告](stage4_extension_soc/report.md) |
| 第5阶段 | 在第4阶段基础上加入公共电网戴维南支路、STS 和预同步，完成额定基准时序和五工况并离网验证 | [s5_grid_interface_soc.slx](stage5_grid_interface/models/s5_grid_interface_soc.slx) | [基准报告](stage5_grid_interface/report.md)，[多工况报告](stage5_grid_interface/conditions/report.md) |
| 第5阶段（创新提高） | 基于 63 篇文献引入 MCCA 多层协同自适应约束（动态虚拟阻抗限流、并网低 SOC 储备、预同步协同弃光）与 FT-MSMR 保稳定混合降阶，突破 120 kW/台并网与 0.70 pu 跌落限流 | [s5_mcca_soc.slx](stage5_improved_constraints_mor/models/s5_mcca_soc.slx) | [创新与验证报告](stage5_improved_constraints_mor/report.md) |

## 阶段结果摘要

第1阶段 29 状态模型全程有限。相电压峰值标幺范围为 0.9486 至 0.9752，GFM 等值频率范围为 50.0044 至 50.0215 Hz，负荷阶跃后系统回到稳定运行点。

第2阶段 76 状态扩展模型全程有限。相电压峰值标幺范围为 0.9067 至 0.9530，GFM 等值频率范围为 50.0536 至 50.0802 Hz，末端 Bus3 电压最低。

第3阶段四组工况均未发散。低光伏工况的相电压最低值为 0.8787 pu，GFM 频率为 49.8085 Hz，GFM1 电流有效值为 152.321 A。高光伏工况的 GFM 总有功为 -72.385 kW，频率为 50.4810 Hz，GFM 吸收富余 PV 功率。

第4阶段加入 SOC 控制后，额定、低光伏和负荷阶跃工况的 SOC 差值分别减小 20.37%、33.77% 和 9.04%。高光伏工况的 PV 总输出降低 86.042 kW，GFM 总有功由 -72.385 kW 变为 -1.395 kW，SOC 从 0.820 升到 0.891。低光伏工况的 GFM 末态频率为 49.6320 Hz，低于无 SOC 时的 49.8085 Hz，这是这组参数下的实际代价。

第1至第4阶段保持原模型基线结果，第4阶段汇总表补充 `SOC*_final`（终时刻瞬时值）并与末 1 s 均值口径并列展示。第5阶段已完成控制策略改进（预同步频率前馈与非线性 SOC 自适应下垂解耦、`w_soc` 放宽至 0.05 Hz、`m_eff` 限幅 `[0.5, 1.5]×m_droop`、预同步 PI 条件积分抗饱和、全 GFM 同期频率判据）及完整仿真复核，消除低光伏重合闸后约 3.3 Hz 欠阻尼振荡。

第5阶段 85 状态改进模型额定长时序中，同期判据在 5.393 s 首次满足，7.007 s 自动合闸，合闸时相位差 0.204°、电压差 0.072 V，合闸 50 ms 瞬态电流峰值 19.94 A（250 ms 恢复窗口最大值 38.84 A），分闸离网时 PCC 电压最低 307.92 V。

第5阶段多工况验证包含额定、低光伏、高光伏（80 kW/台）、负荷阶跃和弱电网五组工况，五组均完成自动重合闸，合闸相位差绝对值最大 0.780°。低光伏工况 250 ms 窗口电流峰值由改进前的 109.16 A 降至 69.28 A（降幅 36.5%），PCC 有功最小值由 -52.20 kW 改善为 -33.39 kW，4.5 s 处主导机电模态由 `+15.746 ± 15.002j`（`ζ=-0.724`）改善为 `-11.821 ± 18.380j`（`ζ=+0.541`）。负荷阶跃工况 PCC 电压最低 297.15 V（0.910 pu）。高光伏工况终态 PCC 外送 54.44 kW。弱电网工况 50 ms 瞬态电流峰值 18.52 A（250 ms 窗口 35.26 A）。前后对比见 [stage5_before_after.csv](stage5_grid_interface/results/stage5_before_after.csv)。

## 模型与波形口径

五个阶段模型均通过 Simulink `model_check` 的 `all` 检查，状态为 `healthy`。模型为三相平衡基波平均值模型，求解器采用 Fixed-step、ode4、1e-5 s 步长，To Workspace 采样周期为 1 ms。电压标幺以 326.6 V 相电压峰值为基准。第5阶段增加了公共电网戴维南等值支路、连续化 STS 和两台 GFM 的预同步控制，并完成额定基准和五种工况的并离网验证。

三相电压和电流由状态量反变换得到。GFM 和 GFL 的输出电流采用各自本地 dq 电流，经本地角度转到公共轴系后再反变换到 abc。母线电压由母线公共 dq 状态反变换到 abc。波形 CSV 包含各母线三相电压、各 GFM 三相输出电流、各 GFL 三相输出电流和各负荷三相电流。包络 CSV 包含母线电压有效值、频率、设备有功无功和电流有效值，SOC 阶段还包含两路 SOC。

频率指标同时保留两类量。GFM 等值频率来自 GFM 惯量状态 `omega_g/(2*pi)`，用于评价一次调频和惯量响应。母线频率来自母线电压导数，负荷导跃变时会出现单采样尖峰，报告在负荷阶跃工况中单独列出。

## 目录结构

```text
staged_simulation/
  README.md
  run_staged_simulation.m
  stage1_single_unit/
    models/
    results/
    figures/
    report.md
  stage2_extension/
    models/
    results/
    figures/
    report.md
  stage3_extension_conditions/
    models/
    results/
    figures/
    report.md
  stage4_extension_soc/
    models/
    results/
    figures/
    report.md
  stage5_grid_interface/
    models/
    results/
    figures/
    report.md
    run_stage5.m
    run_stage5_conditions.m
    conditions/
      results/
      figures/
      report.md
```

## 复现方法

在 MATLAB 命令窗口运行以下命令可重新生成第1至第4阶段。脚本会复制源模型到本目录，再用 `Simulink.SimulationInput` 设置 `parvec`、`x0`、`u_ts` 和 `log_ts`。第1至第4阶段全部重新运行约需 6 至 8 分钟。

```matlab
addpath('D:\private\david\model\staged_simulation');
run_staged_simulation([1 2 3 4]);
```

单独重跑某一阶段时，把输入改为 `run_staged_simulation(3)` 或对应的阶段编号。脚本依赖 `D:\private\david\model\analysis` 中的参数、平衡点和状态布局函数，运行时需要该目录以及 `base-model`、`extension-model` 在路径中。

第5阶段可直接运行 `run_stage5`，也可运行 `run_staged_simulation(5)`。该阶段先完成并网稳态初始化，再执行一次分闸离网、预同步和自动重合闸时序。多工况验证运行 `run_stage5_conditions`，脚本依次执行五组工况的初始化和切换仿真，全部完成后写入汇总指标和图件。

## 结果文件命名

每个工况使用统一的文件名前缀。`*_raw.mat` 保存状态矩阵、输出矩阵、时间、参数、初值和输入时间序列。`*_config.mat` 保存复现配置。`*_waveforms_abc.csv` 保存三相瞬时波形。`*_envelope.csv` 保存有效值和功率包络。`*_metrics.csv` 保存该工况的汇总指标。`s3_summary.csv`、`s4_summary.csv` 和 `stage3_vs_stage4.csv` 保存前四阶段的跨工况汇总。第5阶段基准用 `stage5_nominal_switching_*` 保存，多工况用 `conditions/results/s5c_*` 保存，汇总表为 `s5_conditions_summary.csv`。

数据共约 358 MB，其中第5阶段多工况波形与原始状态、高光伏 60 s 工况和第3、第4阶段原始状态占主要部分。第1至第4阶段若只需画图，读取 `*_envelope.csv`，第5阶段读取 `*_timeseries.csv`。若需要重新计算波形或核对状态，读取 `*_raw.mat`。
