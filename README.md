# 含构网型储能与跟网型光伏的孤岛微电网小信号稳定性研究

本项目用十二阶双机平均值模型研究两个问题。光伏承担更多负荷时，哪些振荡模态会发生变化？在相同光伏出力下，增大构网储能的虚拟阻尼能否加快频率振荡衰减？

**从 [IslandStudy](IslandStudy/) 开始。** 这里集中存放研究报告、最终工况、仿真源码和验证数据。报告中的数值与波形来自 Python 计算。MATLAB/Simulink 脚本已通过静态检查，本机因许可证过期未能生成或验证 `.slx` 模型。

## 按用途查找文件

| 用途 | 入口 |
|---|---|
| 核对学校任务要求和 17 周安排 | [原任务书转录版](含构网型储能与跟网型光伏的孤岛微电网小信号稳定性研究（任务书）.md) |
| 查看细化后的研究内容与时间分配 | [任务书 Markdown](IslandStudy/毕业设计任务书（研究内容细化版）.md) · [任务书 Word](IslandStudy/毕业设计任务书（研究内容细化版）.docx) |
| 阅读模型、文献、计算方法和结论 | [研究报告 Markdown](IslandStudy/小信号稳定性研究报告.md) · [研究报告 Word](IslandStudy/小信号稳定性研究报告.docx) |
| 查看数据列、单位和压缩数组读取示例 | [成果目录说明](IslandStudy/README.md) |
| 打包提交或换机复现 | [毕业设计任务书与研究成果.zip](毕业设计任务书与研究成果.zip)（约 106 MB，含源码和全量压缩数据） |

## 研究设计与主要结果

构网储能建立电压与频率参考，并承担负荷与光伏之间的功率差额。跟网光伏经锁相环（PLL）跟踪公共交流母线（PCC）的相位。基准为 100 kVA、400 V、50 Hz，扰动前负荷为 80 kW、20 kvar。光伏占比按母线侧光伏有功除以扰动前负荷有功计算，装机容量保持不变。

| 工况 | 光伏占比 | 光伏有功 | 虚拟阻尼 D | 主导振荡频率 | 主导模态阻尼比 | 阶跃验证 |
|---|---:|---:|---:|---:|---:|---|
| L | 20% | 16 kW | 12 | 0.59017 Hz | 0.375 | — |
| M | 50% | 40 kW | 12 | 0.59018 Hz | 0.375 | 基准 |
| H | 80% | 64 kW | 12 | 0.59018 Hz | 0.375 | 与 M 比较出力 |
| M- | 50% | 40 kW | 8 | 0.61642 Hz | 0.250 | 与 M 比较阻尼 |
| M+ | 50% | 40 kW | 16 | 0.55134 Hz | 0.500 | — |

- **光伏出力**。在 20% 至 80% 的 13 个扫描点中，所有特征值实部均为负。主导慢模态阻尼比约为 0.375，PLL 模态阻尼比从 0.70605 降至 0.70252。
- **虚拟阻尼**。固定光伏占比为 50%，D 由 8 增至 16 时，主导慢模态的衰减时间常数由约 1.00 s 缩短到 0.50 s。
- **时域验证**。M、H、M- 均在 1 s 时增加 0.8 kW 有功负荷，仿真至 9 s。三组标准试验的拟合振荡频率与线性预测之间的最大相对误差约为 0.000161%。另做了扰动减半和步长减半各三组复核。

![母线频率阶跃响应，上图展示阶跃后的快速振荡，下图展示慢模态衰减](IslandStudy/figures/step.png)

模型将构网内电势幅值固定为 1.02 pu，未显式建模电压调节器、开关过程和限流器。上述结果适用于本算例的局部小扰动分析，不能据此确定实机最大光伏接入比例或高频稳定裕度。

## 复现 Python 结果

以下 PowerShell 命令均从本 README 所在的项目根目录执行。只阅读报告或查看 CSV 无需安装依赖。复算会更新同名结果，建议先复制项目或另行解压成果包。完整运行建议预留至少 1 GB 可用空间。

### 1. 准备环境

原计算环境为 Python 3.12.14。**在本机复现**时，可直接使用原计算环境。系统的 `py` 启动器当前没有注册这个解释器。

```powershell
$pythonExe = "$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
& $pythonExe -c "import sys, numpy, scipy, matplotlib; print(sys.version, numpy.__version__, scipy.__version__, matplotlib.__version__)"
```

**在其他电脑复现**时，可用已安装的 Python 3.12 创建独立虚拟环境。以下两种复核方式都使用上一步选定的 `$pythonExe`，请在同一个 PowerShell 窗口中执行。

```powershell
py -3.12 -m venv .venv
$pythonExe = '.\.venv\Scripts\python.exe'
& $pythonExe -m pip install numpy==2.3.5 scipy==1.16.3 matplotlib==3.10.7
```

若没有 `py` 启动器，可用本机 Python 3.12 解释器路径替换 `py -3.12`。中文图形优先使用微软雅黑。

### 2. 选择复核方式

**只用现有数据核对报告**时运行以下两条命令，无需重新积分。程序优先读取 `IslandStudy/python/wave_*/` 下的原始 CSV，缺少对应文件时读取 `IslandStudy/tables/` 下的 NPZ。成果包省去了重复的大型 CSV。

```powershell
& $pythonExe IslandStudy/python/compare.py
& $pythonExe IslandStudy/python/plots.py
```

**从模型完整复算**时按下面的顺序运行。若修改了 [模型参数或工况](IslandStudy/python/model.py)，请重算所有相关试验，避免把旧波形与新的线性化结果混用。

```powershell
& $pythonExe IslandStudy/python/analyze.py                 # 平衡点、矩阵、全谱、参与因子
& $pythonExe IslandStudy/python/scan.py                    # 13 点出力扫描
& $pythonExe IslandStudy/python/steady.py                  # 解析相量重构
& $pythonExe IslandStudy/python/check_steady.py            # 三档无扰动积分及三相基波
& $pythonExe IslandStudy/python/verify_step.py             # 0.8 kW，50 μs
& $pythonExe IslandStudy/python/verify_step.py --half-step # 0.4 kW，50 μs
& $pythonExe IslandStudy/python/verify_step.py --fine      # 0.8 kW，25 μs
& $pythonExe IslandStudy/python/compare.py                 # 统一拟合并核对线性预测
& $pythonExe IslandStudy/python/plots.py                   # 生成报告插图
```

### 3. 检查输出

| 结果 | 文件与检查要点 |
|---|---|
| 工作点与初值 | [points.csv](IslandStudy/python/results/points.csv) · [states.csv](IslandStudy/python/results/states.csv)。M 点母线线电压约 399.50 V，储能送端有功约 40.372 kW |
| 特征值与参与因子 | [modes.csv](IslandStudy/python/results/modes.csv)。五组共 60 个根，实根的振荡阻尼比留空 |
| 稳态与出力扫描 | [无扰动检查](IslandStudy/tables/hold.csv) · [出力扫描](IslandStudy/tables/share_scan.csv) · [三相基波](IslandStudy/figures/steady.png) · [特征根分布](IslandStudy/figures/poles.png) |
| 阶跃与误差 | [标准试验](IslandStudy/tables/validation.csv) · [九组拟合](IslandStudy/tables/fit_all.csv) · [收敛复核](IslandStudy/tables/robustness.csv) · [绘图用频差数据](IslandStudy/tables/response_mHz.csv) |

报告采用 `compare.py` 在统一 1 ms 网格、1.25 至 5 s 窗口内的独立拟合结果。`verify_step.py` 生成的各组 `fit.csv` 使用带约束的快速拟合，末位数字可能不同。

## MATLAB 与 Simulink

在有有效 MATLAB 和 Simulink 许可的环境中，从项目根目录执行以下 MATLAB 命令。仅计算工作点和特征值时执行前两行即可。

```matlab
cd('IslandStudy/matlab')
mg_study("static")
run_study
```

[run_study.m](IslandStudy/matlab/run_study.m) 会在缺少模型时调用 [mg_build.m](IslandStudy/matlab/mg_build.m) 创建 `IslandPV12.slx`，随后更新框图，运行稳态与三组阶跃设置。预期输出位于 `IslandStudy/matlab/mat_out/`。如需手工搭建，参阅[双平台仿真方案第 3 节](孤岛光储微电网仿真方案_Python与MATLAB.md#simulink)，批量试验请采用 [IslandStudy/matlab](IslandStudy/matlab/) 中的最终版脚本。

## 其他目录与版本区别

| 路径 | 用途 |
|---|---|
| [IslandStudy/](IslandStudy/) | 最终成果目录。复算报告、修改模型或继续研究时从这里开始 |
| [microgrid/](microgrid/) 与 [光储微电网复算包.zip](光储微电网复算包.zip) | 早期 Python 算例，阶跃对照为 M-、M、M+ |
| [Simulink光储微电网/](Simulink光储微电网/) 与 [Simulink_model_kit.zip](Simulink_model_kit.zip) | 早期建模方案。最终版增加状态记录和批量入口，阶跃工况改为 M、H、M- |
| [前期方案](孤岛光储微电网小信号稳定性研究方案.docx) 与 [后续研究计划](含构网型储能与跟网型光伏的孤岛微电网小信号稳定性研究_毕业设计后续研究方案.md) | 研究设计与方法演进。进度安排以正式任务书的 17 周为准，计算结果以最终报告为准 |
| `.work/` | 文档生成、排版和校验的中间文件，复现研究结果无需使用 |
