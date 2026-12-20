# 含构网型储能与跟网型光伏的孤岛微电网小信号稳定性研究

本目录保留任务书细化版、研究报告、可运行的 Python 仿真和配套 MATLAB 源码。任务书沿用原件的四项任务和 17 周总安排，采用两页排版。备注和各阶段方法为本算例补充内容。个人信息、日期、签字均待填写。

## 结果与原始记录

- [任务书](毕业设计任务书（研究内容细化版）.md)和[技术报告](小信号稳定性研究报告.md)均另附 Word 版。报告含文献、方程、参数、误差和适用范围。
- [工作点](python/results/points.csv)、[初值](python/results/states.csv)、[全谱与参与因子](python/results/modes.csv)和 matrix_工况.npz 位于 python/results。5 个工况、3 种稳态功率分配、每组 12 个根。频率单位 Hz，实部单位每秒，虚部单位 rad/s。实根的阻尼比留空。
- [13 点扫描](tables/share_scan.csv)、[稳态检查](tables/hold.csv)、[阶跃验证](tables/validation.csv)、[收敛检查](tables/robustness.csv)、[9 次拟合](tables/fit_all.csv)及[局部波形与线性预测](tables/response_mHz.csv)位于 tables。后一个 CSV 仅用于快速画图，时间列单位 s，其他列为相对 50 Hz 的偏差，单位 mHz。1.15 s 前为原网格，之后为 1 ms。
- tables/hold_工况.npz 为 0 至 2 s 无扰动积分，含 t、x、measurements。x 按 12 个状态逐行排列，measurements 按下方阶跃文件的 11 个通道逐行排列。abc_工况.csv 是末 10 周期的基波重构。图像位于 figures。
- tables/800W_50us_工况.npz 是标准试验的全量等间隔数据，400W_50us 和 800W_25us 分别为幅度和步长复核。三个工况是 M、H、M-。与技术报告中的 M− 相同。每份 NPZ 内 data 的行是采样点，columns 是列名。前三组标准文件每份 180001 行。九份压缩数组均已与原始 CSV 逐值比对，归档时省去重复的大型 CSV。阶跃前使用精确平衡状态，1 s 时开始积分，9 s 结束。
- 标准数据列依次为时间、PCC 频率、构网频率、PLL 频率、线电压、两路电源电流、储能送端有功、光伏有功、负荷有功、负荷无功和归一化锁相误差。单位依次为 s、Hz、Hz、Hz、V、A、A、kW、kW、kW、kvar、无量纲。

## 读取全量阶跃数据

从本目录运行以下 Python 片段可导出单个工况，文件体积约 54 MB。

```python
import numpy as np
with np.load("tables/800W_50us_M.npz", allow_pickle=False) as z:
    print(z["columns"], z["data"].shape)
    np.savetxt("M.csv", z["data"], delimiter=",", header=",".join(z["columns"]), comments="")
```

## 复现

本次计算环境为 Python 3.12.14，NumPy 2.3.5，SciPy 1.16.3，Matplotlib 3.10.7。脚本以自身所在目录确定输出路径。建议在副本中复跑，避免覆盖本次结果。完整复跑需预留约 1 GB 空间，Windows 图形使用微软雅黑。直接利用压缩记录复核只需运行最后两条命令。

```bash
python python/analyze.py
python python/scan.py
python python/steady.py
python python/check_steady.py
python python/verify_step.py
python python/verify_step.py --half-step
python python/verify_step.py --fine
python python/compare.py
python python/plots.py
```

verify_step.py 使用约束拟合提供快速检查。报告数据采用 compare.py 的统一 1 ms 网格、无符号约束的独立拟合，并与全谱线性阶跃解析解对比。若 python/wave_* 文件夹内存在原始阶跃 CSV，compare.py 会优先加载它并更新压缩记录，否则直接读归档 NPZ。数值收敛复核按对齐后的公共网格计算最大差，扰动复核将 0.4 kW 频差加倍后与 0.8 kW 对比。

## MATLAB 与 Simulink

本机 MATLAB R2025b 报告 MathWorks Licensing Error 10，许可已过期，未进入模型生成阶段。本包不含 SLX 文件，所有报告结果均来自 Python。matlab 目录中的六个函数已做静态检查，尚未完成编译与运行验证。

在具备有效许可的 MATLAB 和 Simulink 环境中，将 matlab 设为当前目录，执行 run_study 即可发起自动建模、更新框图和分组试验。各步骤也可分别调用 mg_build、mg_study("static")、mg_study("steady")、mg_study("step")。建模入口拒绝覆盖已有模型。此版本的 mg_build 新增 stateLog，只读记录 15 维输入向量。mg_study 的工况选择为 [2 3 4]，无扰动试验另存 abc 波形。Simulink 版本用 ode15s 从 0 s 积分，拟合方式与 Python 略有不同，复核时按量纲和模态比较。
