# SEM–FDM 混合正演与三维 P 波走时成像

程序按震源与台站的位置提取大圆剖面，在二维弯曲剖面中用浅部谱元法（SEM）和深部有限差分法（FDM）计算正演与伴随波场。程序用垂直分量波形的互相关时移构建走时残差，将二维有限频敏感核回投到经度、纬度、深度网格，迭代更新三维 P 波速度。波场在各二维剖面内求解。

## 环境与配置

主流程需要 Bash、GNU Make、GCC、ar、MPI（mpicc、mpirun）以及安装 NumPy 和 SciPy 的 Python 3 环境。震源绘图另需 Matplotlib。建议将仓库放在不含空格的路径下。

- `Input/parameters_inversion3d.config` 控制网格、源台数量、互相关筛选和迭代。第 17、18 个有效参数行是 Python 命令和 MPI 进程数，当前为 `pythonx` 和 `9`，请按本机环境调整。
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

## 共震源双差成像（CS-DD）

在 `Input/parameters_inversion3d.config` 的第 16 个有效参数行选择方法。填 `1` 使用单走时 TT，填 `2` 使用三维共震源双差。用 `bash compile1.sh` 编译四个入口，再用 `bash compile2.sh` 启动选定方法。四种方法共用工作目录及模型输出，做对比实验时请使用不同的算例副本。

1. `time_diff_cs.py` 调用 TT 的单道互相关测量及筛选。在同一震源 s 下，对有效台站按 r1 < r2 两两配对。单道残差保留在 `Output/Error/Error.txt`，双差表 `Output/Error/Error_dd_cs.txt` 每行为 `s r1 r2 (dt1-dt2)`，单位为秒。没有可配对的记录时停止。
2. 单道核先平滑并回投到同一三维反演网格，再由 `kernel_cs.py` 按双差表顺序计算 K1 − K2。矩阵保存在 `Output/Model/Inversion/Sensitivity_in_cs.dat`，每对台站连续写入 nx × ny × nz 个值，深度变化最快。`Sensitivity_sum_cs.dat` 是各行的有符号和。
3. `Inversion_cs_3d` 沿用 TT 的符号约定，右端项为 −(dt1 − dt2)。首轮读取预计算矩阵，后续每轮重新正演、筛选、配对和组装矩阵。每轮测量保存为 `Output/Error/Error_dd_cs_0.txt`、`Error_dd_cs_1.txt` 等。RMS 使用该轮有效台站对，比较不同迭代时需核对配对集合。

默认不限制台站间距。可用 `CS_MAX_RECEIVER_DISTANCE_M=25000 bash compile2.sh` 仅保留球面弧长不超过 25 km 的台站对。当前相邻台站相距约 22.24 km。双差可以抵消同一震源的公共时间偏移，也会丢失该公共分量的约束。各行等权，全部配对不是相互独立的观测。

用 `pythonx SRC/tests/test_cs_3d.py -v` 运行独立的脉冲、配对、核差分和模型更新测试，无需观测文件和 MPI。

## 共台站双差成像（CT-DD）

将 `Input/parameters_inversion3d.config` 第 16 个有效参数行改为 `3`，在独立算例目录下执行 `bash compile1.sh` 和 `bash compile2.sh`。入口源文件为 `SRC/Inver/Inversion_t_3d.c`，生成的可执行文件名为 `SRC/Inversion_ct_3d`。TT、CS 和 CT 都使用相同的三维求解器，方法 4 复用这三个分支。

- `time_diff_ct.py` 复用 TT 的波形互相关，先筛选单道，再对同一台站 r 的不同震源两两配对。按台站、第一震源、第二震源排序，双差表 `Output/Error/Error_dd_ct.txt` 每行按 `s1 s2 r dt` 写入，其中 s1 < s2，dt = dt(s1,r) − dt(s2,r)，单位为秒。每轮归档为 `Error_dd_ct_0.txt`、`Error_dd_ct_1.txt` 等。
- `kernel_ct.py` 在三维回投之后构建 K(s1,r) − K(s2,r)，右端为 −dt。每行核按深度最快的顺序展开，连续写入 `Output/Model/Inversion/Sensitivity_in_ct.dat`。有符号行和保存在 `Sensitivity_sum_ct.dat`。
- 默认使用全部有效震源对。可执行 `CT_MAX_SOURCE_DISTANCE_M=25000 bash compile2.sh` 限制三维震源间距，按球心坐标 (R − 深度) × 单位方向向量计算直线距离，单位为米。当前 3 个震源、3 个台站全部有效时，默认有 9 对，25 km 上限保留 6 对。
- 同台站公共加性时移在差分中抵消。各震源自身的发震时刻误差仍会进入双差。台站内的全部震源对等权，存在相关性，不应将配对数当作独立观测数。

使用 `pythonx SRC/tests/test_ct_3d.py -v` 测试共台站流程，或用 `pythonx -m unittest discover -s SRC/tests -p 'test_c*_3d.py' -v` 同时验证 CS 和 CT。

## 联合反演（Joint）

在独立算例中，将 `Input/parameters_inversion3d.config` 第 16 个有效参数行改为 `4`。运行 `bash compile1.sh` 后，准备好初始模型和观测波形，再运行 `bash compile2.sh`。已具备同一模型对应的三套残差和矩阵时，可用 `bash SRC/Inver/run.sh` 从求解阶段开始。

- 每轮只计算一批正演和伴随波场。`time_diff_joint.py` 只调用一次 TT 测量，从通过筛选的同一批记录生成 CS 和 CT。`kernel_joint.py` 从同一批回投核组装三套矩阵。两个距离筛选环境变量在联合模式下同时生效。
- `Inversion_joint_3d.c` 对同一个模型 Vₖ 依次独立求解三个相对扰动，各自沿用单独反演的 CG 阻尼策略和第 13 行最大扰动限制。每个候选模型为 Vₖ × (1 − ΔX)。按节点计算三个候选 Vp 的加权平均，只有平均结果进入下一轮。正演网格沿用三线性插值，插值量为 1 − Vₖ₊₁ / Vₖ。
- 在 `Input/parameters_inversion3d.config` 第 19 个有效参数行依次填写 TT、CS、CT 的三个非负有限权重，至少一个为正。默认 `1.0 1.0 1.0`，旧版 18 行配置按等权读取，独立权重文件已停用。将 TT 权重加倍可填 `2 1 1`。程序按权重总和归一化。即使某项权重为零，三套数据仍需有效。
- 任一分支没有有效数据即报错停止。有效记录的残差全为零时，该分支保留本轮输入模型并参与平均。所有正权重分支残差均为零时提前结束。
- `Output/Model/Inversion/vel_{tt,cs,ct,joint}_001.txt` 为第一轮的六列候选模型与联合模型，后续按编号递增。第 4 列为 Vp（m/s）。`Output/Result/vel3d_1.txt` 是第一次联合更新后的正演网格模型。
- `Output/Result/rms_joint.txt` 依次记录已完成的更新次数、TT、CS 和 CT 的 RMS（秒）。第 0 行对应初始模型。最后一次更新后不额外正演，因此没有该次更新后的 RMS。比较各轮时应同时核对有效记录和配对是否变化。

运行 `pythonx -m unittest discover -s SRC/tests -p 'test_*_3d.py' -v` 验证单独和联合反演。测试在临时目录中使用合成数据。

## 三维 RMS 与共轭梯度求解

TT、CS、CT 和 Joint 共用 `SRC/Inver/Inversion_3d.c`。各分支的实测 RMS 为 `sqrt(sum(dt_i²) / N)`，单位为秒。N 取当前分支筛选后的实际行数，包含有效的零残差。TT 使用单道时移，CS 和 CT 使用各自的双差值。模型融合权重不参与 RMS 计算。单独反演分别写入 `Output/Result/rms_tt.txt`、`rms_cs.txt` 和 `rms_ct.txt`，联合反演在 `rms_joint.txt` 中并列记录三种 RMS。

每次外层更新后，下一轮会重新计算波场、残差和敏感核。内层固定 G 和 b = −dt，以相对扰动 x 为未知量，最小化 `J = (||Gx − b||² + λ||x||²)/2`。这里 λ 为阻尼，梯度为 `g = Gᵀ(Gx − b) + λx`。两种求解方式均采用 PR+ 方向，方向不下降时重启为 −g。

默认运行 `bash compile2.sh` 使用潘阳等（2024）《全球非均匀模型中的远震走时层析成像》附录 A 的改进 CG。程序按 A3 试步，若 f₂ > f₁，则按 A6–A9 用缩减后的步长从当前模型重新试算，并按分支汇总警告。按 A4–A5 拟合二次系数并计算更新步长。若曲率非正，打印警告并保留当前内层迭代点。每次尝试新阻尼均重新记录初始目标函数 fixe。fixe 为零时直接返回，否则沿用项目判据 `(J / fixe) / (1 + 1e-3) <= 0.01`。乘法修正影响判停边界，零值保护单独执行。

运行 `CG_SOLVER=analytic bash compile2.sh` 可切换到解析步长函数 `CG_analytic_step()`，步长为 `−(gᵀp)/(||Gp||² + λ||p||²)`。该版本沿用相对梯度范数 1e−8 判据。默认版本也保留此保护，避免有残差下限时持续迭代。两种方式内层均最多 100 步。日志中的 objective 是二次目标，不能当作更新后重新正演的 RMS。对比实验请用独立算例目录，避免覆盖输出。

第 14 行给出 λ 的初值和下限。若更新超过第 13 行的最大相对扰动，程序寻找满足上限的阻尼，并报告实际采用的 λ。上限为零时不更新。第 15 行平滑系数尚未接入三维 CG 目标函数，核平滑仍由 `soomth_optimized.py` 完成。
