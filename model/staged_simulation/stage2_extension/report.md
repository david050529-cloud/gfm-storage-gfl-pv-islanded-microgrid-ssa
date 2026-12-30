# 第2阶段：扩展模型基准时域验证报告

日期：2026年12月30日  
运行环境：MATLAB R2027a Prerelease，Simulink 27.1  
阶段目录：`D:\private\david\model\staged_simulation\stage2_extension`

本阶段把网络扩展为两台 GFM-ESS 和三台 GFL-PV，经两条线路连接三条母线。模型从平衡点启动，在 2.0 s 对总负荷施加 5% 阶跃，仿真持续到 6 s。76 个状态全程为有限值，三条母线电压和五台设备电流保持稳定，阶跃后系统收敛到新的运行点。

![扩展模型电压电流波形](figures/s2_ext_nominal_step5_waveforms.png)

![扩展模型动态响应](figures/s2_ext_nominal_step5_response.png)

## 1. 验证对象与运行条件

模型由 `extension_2gfm_3gfl_F1.slx` 复制为 [s2_extension_F1.slx](models/s2_extension_F1.slx)。Simulink 结构检查返回 `healthy`，模型保持 76 阶，包含 2 台 GFM、3 台 GFL、3 条母线、2 条联络线和 3 条 RL 负荷支路。

| 项目 | 设置 |
|---|---|
| 网络 | 三母线辐射网，Bus1 至 Bus2 经 Line1，Bus2 至 Bus3 经 Line2 |
| 设备连接 | GFM1 和 GFL1 接 Bus1，GFM2 和 GFL2 接 Bus2，GFL3 接 Bus3 |
| 总负荷 | 300 kW + j80 kvar，Bus1 为 120 kW + j30 kvar，Bus2 为 100 kW + j30 kvar，Bus3 为 80 kW + j20 kvar |
| PV 设定 | 每台 GFL 60 kW，共 180 kW |
| GFM 有功基准 | 每台 60 kW |
| 线路 | Line1 为 0.05 Ω 和 0.40 mH，Line2 为 0.08 Ω 和 0.60 mH |
| 母线并联电容 | 每条母线 100 μF |
| 扰动 | 2.0 s 时负荷导纳乘以 1.05 |
| 求解器 | Fixed-step，ode4，步长 1e-5 s |
| 记录方式 | To Workspace，采样周期 1 ms，6001 个采样点 |

## 2. 电压、电流与功率响应

扩展网络的母线相电压峰值标幺在阶跃前为 0.9409，阶跃后稳态为 0.9355，相对降幅为 0.579%。阶跃瞬间最低值出现在 Bus3，为 0.9067，相对阶跃前下降 3.64%。阶跃后三条母线依次为 Bus1 约 0.942、Bus2 约 0.937、Bus3 约 0.929，末端 Bus3 电压最低，符合辐射网阻抗累积和末端负荷较重的结构。

| 指标 | 阶跃前 | 阶跃后稳态 | 全过程极值 |
|---|---:|---:|---:|
| 母线相电压峰值标幺 | 0.9409 | 0.9355 | 0.9067 至 0.9530 |
| GFM 等值频率 | 50.0802 Hz | 50.0536 Hz | 50.0536 至 50.0802 Hz |
| GFM 总有功 | 87.908 kW | 98.575 kW | 见波形数据 |
| PV 总输出有功 | 184.139 kW | 184.184 kW | 见波形数据 |
| GFM1 输出电流有效值 | 75.68 A | 83.896 A | 见波形数据 |
| GFL1 输出电流有效值 | 91.52 A | 91.948 A | 见波形数据 |

负荷导纳增加 5% 后（因三条母线电压约 0.93–0.94 pu 且阶跃后继续跌落，恒阻抗 RL 负荷实际有功增量小于标称 15 kW），GFM 总有功由 87.908 kW 升到 98.575 kW，增加 10.667 kW。两台 GFM 的有功增量接近，说明负荷增量主要由构网型设备分担。PV 总输出从 184.139 kW 变为 184.184 kW，保持在设定值附近（观测功率取自滤波电容端 `v_c`，略高于母线侧电流指令基准 `v_b`）。

GFM 等值频率由 50.0802 Hz 降到 50.0536 Hz，变化 0.0267 Hz。母线频率测量值在 2.0 s 阶跃瞬间出现 49.142 至 51.273 Hz 的单采样尖峰，随后回到 50.054 Hz 附近。与第 1 阶段一样，这个尖峰来自母线频率的导数定义，不作为 GFM 惯量频率的稳定性指标。

三条母线的电压有效值在阶跃后分别由 219.06 V、218.53 V 和 214.30 V 降到 218.04 V、217.42 V 和 212.65 V。阶跃后的五台设备输出电流保持三相正弦且对称，GFM1 电流峰值约 119 A，GFL1 电流峰值约 130 A，波形光滑，没有出现持续的高频振荡。

## 3. 与第 1 阶段的对照

第 1 阶段单机对的相电压最低值为 0.9486，第 2 阶段扩展网络为 0.9067，扩展网络的电压跌落更深。第 1 阶段 GFM 等值频率变化 0.0171 Hz，第 2 阶段为 0.0267 Hz，扩展网络的频率变化也更大。两组实验的负荷总功率和网络规模不同，这些数值只用于说明同一类 5% 负荷扰动下扩展网络更难维持电压，不能作为同一对象的参数比较。

扩展模型在 6 s 内全程有限，没有出现小信号模型预测的 21 Hz 交互振荡，说明本阶段采用的 `gamma_dec=0` 设计在时域中保持稳定。该判断覆盖的是本工况的时域响应，扩展模型的频域阻尼仍应结合项目已有的特征值结果单独评估。

## 4. 适用边界

模型是三相平衡平均值模型，未包含开关过程、PWM 死区、直流母线动态、电池 SOC 和 DC-DC 变换器。线路和负荷按集中参数处理，负荷为对称 RL 负荷。该阶段结果可作为后续不同 PV 出力和负荷阶跃工况的基准。

## 5. 文件清单

| 内容 | 文件 |
|---|---|
| 阶段模型 | [s2_extension_F1.slx](models/s2_extension_F1.slx) |
| 汇总指标 | [s2_ext_nominal_step5_metrics.csv](results/s2_ext_nominal_step5_metrics.csv) |
| 三相电压电流波形 | [s2_ext_nominal_step5_waveforms_abc.csv](results/s2_ext_nominal_step5_waveforms_abc.csv) |
| 有效值、功率和频率包络 | [s2_ext_nominal_step5_envelope.csv](results/s2_ext_nominal_step5_envelope.csv) |
| 原始状态与输出 | [s2_ext_nominal_step5_raw.mat](results/s2_ext_nominal_step5_raw.mat) |
| 复现用配置 | [s2_ext_nominal_step5_config.mat](results/s2_ext_nominal_step5_config.mat) |
| 波形图 | [s2_ext_nominal_step5_waveforms.png](figures/s2_ext_nominal_step5_waveforms.png) |
| 动态响应图 | [s2_ext_nominal_step5_response.png](figures/s2_ext_nominal_step5_response.png) |
