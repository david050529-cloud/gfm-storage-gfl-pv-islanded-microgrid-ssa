# 孤岛光储微电网基础模型：完成与验证报告

## 0. 交付结论

- **最终可运行模型**：`base_version1.slx`（按要求由 `demo.slx` 更名；请求名中的连字符会触发 Simulink `OpenSystemInvalidName`，因此规范化为下划线）。
- **验证环境**：MATLAB R2027a Prerelease / Simulink 27.1。
- **最终状态**：`model_check(["all"])` 返回 `healthy`，无 error、无 warning；10 s 闭环时域仿真成功，共 200001 个采样点，所有记录量有限且后段完全进入稳态。
- **重要说明**：原始 `demo.slx` 的 Simscape 主电路只是一个未完成、参数仍为库默认值的骨架，无法仅靠补 PI 参数成为可仿真微电网。本次保留并归档了补全后的原控制层，同时把模型替换为可闭环、可验证的**三相平衡平均值基础模型**，最终重命名为 `base_version1.slx`。原文件和原控制层分别保存在：
  - `..\..\.work\backups\demo_original_20261226_224200.slx`
  - `demo_control_layer_legacy.slx`（以及 `.work\backups\demo_control_layer_tuned.slx`）

## 1. 最终演示模型结构

`base_version1.slx` 共 14 个顶层模块：

- `GFM_Math`：MATLAB Function，完成 GFM 的电量测量、Park/Clarke 变换、P/Q 计算、P–ω/Q–V 下垂、频率限幅、dθ/dt 积分、外环电压误差提取、电流误差提取及逆 Park 三相调制电压重建。
- `Plant_Avg`：MATLAB Function，50 kHz 离散采样的非线性平均值对象：
  - BESS 平均值 VSC：理想受控三相电压源 `Vabc_conv` 经 `Lf=1.35 mH、Rf=0.1 Ω` 接至 PCC；
  - PCC 并联滤波电容 `Cf=50 μF`；
  - 三相平衡 RL 负荷：80 kW+j20 kvar，`R=1.88235 Ω、L=1.49793 mH`（星形每相）；
  - 光伏并网：SRF-PLL + dq 一阶电流环，`Ppv_ref=40 kW、Qpv_ref=0`，电流环时间常数 2 ms；PLL 固有频率 12 Hz、阻尼比 0.707，使用归一化 q 轴电压；
  - 离散步长 `dt=50 μs`，Heun 积分。
- `PID_Voltage_d/q`：实际 Simulink PI 模块，外环电压控制。
- `PID_Current_d/q`：实际 Simulink PI 模块，内环电流控制。
- `Delay_Idref/Iqref/Vdref/Vqref/Vconv`：50 μs 单位延迟，切断代数环并模拟数字一拍延迟。
- `Clock`、`Mon_Plant`、`Mon_GFM`：时间源及工作区记录。

求解器：Fixed-step、ode4、FixedStep=5e-5 s、Start=0、Stop=10 s、SaveFormat=Dataset。

## 2. 最终 GFM 参数与实现

| 参数 | 最终值 | 说明 |
|---|---:|---|
| P0 | 40 kW | BESS 有功基准 |
| Q0 | 0 var | 无功给定 |
| ω0 | 2π50 rad/s | 50 Hz |
| V0 | 400√(2/3)=326.5986 V | 400 V 线电压对应的相峰值 |
| mp | 3.1415927e-5 rad/(s·W) | 100 kW 对应 1% 频率下垂 |
| nq | 6.5319726e-5 V/var | 100 kvar 对应 2% 相电压下垂 |
| 频率限幅 | ±5%×ω0 | 298.4513…329.8672 rad/s |
| P 测量 | P=(2/3)(Vd·Id+Vq·Iq) | 补偿 mcbee 变换的 1.5 倍幅值缩放 |
| Q 测量 | Q=(2/3)(Vq·Id−Vd·Iq) | 正 Q 为向母线注入感性无功 |
| 下垂符号 | ω=ω0+mp(P0−P)，V=V0+nq(Q0−Q) | 正反馈方向已按发电注入约定统一 |
| 调制重建 | Va=Vd·cosθ−Vq·sinθ；b/c 相移 ∓2π/3 | 逆 Park，d 轴对齐 |

### 最终四个生效的 GFM PI 参数

全部为 Parallel、连续时间、PI、`D=0`、clamping 抗积分饱和：

| 控制器 | P | I | D | 输出限幅 | 作用 |
|---|---:|---:|---:|---|---|
| `PID_Voltage_d` | 0.01 | 50 | 0 | ±300 A | 生成 Id_ref |
| `PID_Voltage_q` | 0.01 | 50 | 0 | ±300 A | 生成 Iq_ref |
| `PID_Current_d` | 3 | 2000 | 0 | ±500 V | 生成 Vd_conv_ref |
| `PID_Current_q` | 3 | 2000 | 0 | ±500 V | 生成 Vq_conv_ref |

这组值由仿真整定：先采用参考控制的较高增益时出现外环积分饱和与 PLL 交互振荡；降低电压外环增益、降低电流内环增益并归一化 PLL 相位检测后，在本平均值对象上得到稳定闭环。`D=0` 是抑制测量噪声的有意选择。

## 3. 原控制层归档的补全内容

`demo_control_layer_legacy.slx` 保留了原始 Simscape 设计，并完成了以下控制层修改：

- 将 GFM 原来错误的 Park 角度（接到零序输出）改为接 `theta`，角度单位设为 Radians，零序接终止器。
- 将原功率计算 Gain 32 改为 2/3，匹配实际变换缩放。
- 填入 P0/Q0/ω0/V0/mp/nq；修正 P/Q 下垂符号。
- 原 Saturation 错误地限幅角度积分输出 `[0.95,1.05] rad`，改为限幅频率输出、角度直接积分。
- 原三个 TI C2000 `CLAsin` CLA S-Function 换为原生三角函数，并补齐逆 Park 调制重建，输出 `Vabc_conv`。
- DCDC 电池电压、电流取样补接到控制器；删除悬空 From、无效外部参数端口和 8 个闲置 Constant；补充三个物理网络的 Solver Configuration。
- 原控制层的 6 个 PID 均设为内部 PI 参数、D=0、带限幅和抗积分饱和：

| 原控制层控制器 | P | I | D | 限幅 | 验证状态 |
|---|---:|---:|---:|---|---|
| GFM PI_Voltage_d / q | 0.01 | 50 | 0 | ±300 A | 参数同步到最终平均模型并经时域验证 |
| GFM PI_Current_d / q | 3 | 2000 | 0 | ±500 V | 参数同步到最终平均模型并经时域验证 |
| DCDC PI_Vdc | 0.8 | 80 | 0 | ±300 A，离散 Ts=1e-5 s | 仅作工程初值，保存在 legacy，未闭环验证 |
| DCDC PI_Current | 0.02 | 20 | 0 | 0…0.98，离散 Ts=1e-5 s | 仅作工程初值，保存在 legacy，未闭环验证 |

原 control-layer 文件的作用是保留用户在 Simscape 层的控制搭建思路与 DCDC 参数；它不是本次时域验证通过的模型。原骨架缺失 VSC、滤波器、物理并网接线，物理参数仍为默认值（12 V/50 Ah 电池、单片光伏、24 kV/60 Hz 负载、1 μF 电容等），这些仍是若将来升级为开关级模型必须重做的部分。

## 4. 10 s 闭环仿真实测结果

命令等价于 `out = sim(Simulink.SimulationInput('demo').setModelParameter('StopTime','10'))`。

- 采样：200001 点，t∈[0,10] s，全部有限，无 NaN/Inf。
- 软启动：负荷导纳指令从 t=0.1 s 线性升至 t=1.6 s 的额定值；PV 有功指令从 t=0.3 s 的 0 W 线性升至 t=1.8 s 的 40 kW。
- t∈[8,10] s 稳态统计：

| 量 | 稳态均值 |
|---|---:|
| PCC 相电压峰值 Vmag | 325.4625 V（对应线电压约 398.61 V rms，较400 V 低约0.35%） |
| GFM 频率 fGFM | 50.002744 Hz |
| GFL PLL 频率 fPLL | 50.004065 Hz |
| BESS 注入有功 Pbess | 39.45110 kW |
| BESS 注入无功 Qbess | 17.39335 kvar |
| PV 注入有功 Ppv | 39.99700 kW |
| PV 注入无功 Qpv | 约 3.13 var（≈0） |
| 负荷指令 | 1.0000（80 kW+j20 kvar） |
| PV 指令 | 40.000 kW |

稳态标准差：Vmag≈4×10⁻¹¹ V、Pbess≈6.6×10⁻⁹ W、Qbess≈2.1×10⁻⁹ var，表明已进入数值稳态。

- 启动过程（0.3 s 以后）范围：Vmag 324.41～326.55 V（偏离326.6 V基准不超过约0.67%）；fGFM 49.9771～50.1476 Hz；BESS 有功短暂上冲至约44.58 kW 后回落，稳态39.45 kW；BESS 无功最高约17.50 kvar 后稳态17.39 kvar。PV 平滑升到约40 kW。
- 0～0.3 s 含初值建立和斜坡启机的快速暂态，电压/频率曲线局部超出上面展示范围；这是软启动过程，不应当作小扰动性能指标。
- 功率平衡核对：BESS 约39.45 kW + PV 约40.00 kW ≈ 负荷约80 kW − 小量滤波损耗；BESS 17.39 kvar 与 PCC 电容提供的无功共同满足负荷20 kvar。GFM 频率略高于50 Hz 来自无二次调频的下垂稳态误差与损耗。

波形见 `base_version1_validation.png`。

## 5. 剩余适用范围与隐患

1. **模型定位**：最终 `base_version1.slx` 是三相平衡、基波平均值模型，适合负荷/PV/下垂/控制参数的初步时域与小信号研究；不含开关谐波、PWM饱和、死区、直流母线纹波、电池SOC、DC-DC动态、负序/零序、不平衡、故障限流及保护。不能据此给出开关频率附近或故障穿越结论。
2. **参数来源**：滤波 Lf/Rf/Cf、PLL、电流环时间常数是平均值基准假设，不是实测硬件参数；GFM PI 只对本平均值对象整定，未来换成详细 Simscape 主电路必须重调。
3. **原主电路未完成**：原 control-layer 的 8 个结构 error/23 个 warning、缺失三相 VSC/滤波器/门极驱动、默认物理参数等问题尚未解决；本项目采取的是建立可验证平均值基础模型并保留原控制层，而不是声称原开关级骨架已经完成。DCDC 两个 PI 参数未在所交付平均模型中闭环验证。
4. **启动暂态**：为稳定建立电压采用负荷/PV斜坡；若用于真实并网/离网切换，需要额外预同步、软启动、限流和保护逻辑。
5. **命名**：请求的 `base-version1.slx` 含连字符，Simulink 27.1 以 `open_system` 打开时拒绝并报告 `Simulink:Commands:OpenSystemInvalidName`。因此模型命名为合法的 `base_version1.slx`，不再与 MATLAB 内置 `demo.m` 重名，加载时不再出现 shadowing 警告。后续请在 `base_version1.slx` 上开发并保留版本备份。
6. **参数可调性**：当前关键参数在 `GFM_Math`、`Plant_Avg` 的 MATLAB Function 脚本内部（以及生成用 `.work/GFM_Math.m`、`.work/Plant_Avg.m`）。后续做扫描时建议把 P0/Q0/mp/nq/PV功率/负荷等提升为模型工作区变量或掩码参数。

## 6. 文件清单

- `base_version1.slx`：最终验证通过的平均值基础模型（最终命名）。
- `base_version1_validation.png`：10 s 仿真响应曲线。
- `demo_control_layer_legacy.slx`：保留的原始 Simscape + 补全控制层/全部6个PID参数的归档，不属于已验证运行模型。
- 原始备份：`D:\private\david\.work\backups\demo_original_20261226_224200.slx`。
