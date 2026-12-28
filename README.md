# SEM–FDM 混合正演与三维 P 波走时成像

程序按震源与台站的位置提取大圆剖面，在二维弯曲剖面中用浅部谱元法（SEM）和深部有限差分法（FDM）计算正演与伴随波场。程序用垂直分量波形的互相关时移构建走时残差，将二维有限频敏感核回投到经度、纬度、深度网格，迭代更新三维 P 波速度。波场在各二维剖面内求解。

## 环境与配置

主流程需要 Bash、GNU Make、GCC、ar、MPI（mpicc、mpirun）以及安装 NumPy 和 SciPy 的 Python 3 环境。震源绘图另需 Matplotlib。建议将仓库放在不含空格的路径下。

- `Input/parameters_inversion3d.config` 控制网格、源台数量、互相关筛选和迭代。最后两行是 Python 命令和 MPI 进程数，当前为 `pythonx` 和 `9`，请按本机环境调整。
- `Input/parameters_forward.config` 设置时间步长、主频和 SEM 参数。`Input/parameters_hybrid.config` 设置交界面深度、FDM 网格和震源文件。
- `source_3d.txt` 和 `receiver_3d.txt` 每行依次为经度、地心纬度（度）和向下为正的深度（米）。`arrival_p.txt` 每行为震源编号、台站编号和计算截止时间（秒），编号从 1 开始。

## 运行

在仓库根目录用 Bash 编译并建立输出目录。

```bash
bash -e compile1.sh
```

首次运行前需自行准备以下两类数据，仓库未附带。

1. `Output/Model/Forward/vel_ini3d.txt` 为六列初始模型，依次为经度、地心纬度、深度（m）、Vp（m/s）、Vs（m/s）、密度（kg/m³）。范围和节点数应与正演网格一致。当前配置为 10 × 10 × 10。
2. `Obs/Receivers_obs/wave_s1_r1.txt` 等观测文件，每个源台对一份，三列依次为时间（s）、X 和 Z 分量。时间轴应与合成记录一致。当前算例从 0.01 s 开始，间隔 0.01 s，记录至各自的截止时间。

确认已备份旧结果后启动全新反演。

```bash
bash compile2.sh
```

脚本会重新初始化模型、生成共用的 `Input/pulse.txt` 并覆盖 `logfile.txt`。随后自动建网、切片、并行计算波场和敏感核、筛选走时并反演。若全部记录被筛除，请检查波形时间轴、时间窗及互相关阈值。

## 查看结果

- `Output/Receivers_syn/` 和 `Output/Kernel/` 保存合成波形与敏感核。
- `Output/Error/Error.txt` 保存通过筛选的记录，`Error_1.txt` 保存全部成功测量的记录。
- `Output/Model/Forward/`、`Output/Model/Inversion/` 和 `Output/Result/` 保存模型、敏感矩阵及迭代结果。
- 可选运行 `pythonx Plot/Source/plot_pulse.py` 查看震源波形，图片写入 `Plot/Source/pulse.png`。
