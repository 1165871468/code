#!/usr/bin/env python3
"""逐点绘制二维速度数据（x, depth, Vp, Vs, rho），不进行插值。"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# 把速度文件放在本脚本所在目录，之后只需运行：python3 plot_velocity_points.py
ns = 1
nr = 3
INPUT_FILE = (Path(__file__).resolve().parent / "../../../Output/Model/Forver/"f"vel2d_s{ns}_r{nr}.txt").resolve()
INPUT_FILE = (Path(__file__).resolve().parent / "../../../Output/Model/profile2d/"f"profile2d_s{ns}_r{nr}.txt").resolve()
OUTPUT_FILE = (Path(__file__).resolve().parent / "points_"f"vel2d_s{ns}_r{nr}.png").resolve()
VALUE = "vp"             # vp、vs 或 rho
VMIN = 6000.0             # 色标下限；设置为 None 则使用数据最小值
VMAX = 8200.0             # 色标上限；设置为 None 则使用数据最大值
POINT_SIZE = 64         # 方形点的面积（pt²）
DPI = 200

def main():
    data = np.loadtxt(INPUT_FILE, ndmin=2)
    if data.shape[0] == 0 or data.shape[1] < 5 or not np.isfinite(data[:, :5]).all():
        raise ValueError("输入应为非空的五列有限数值：x depth Vp Vs rho")

    column = {"vp": 2, "vs": 3, "rho": 4}[VALUE]
    x, depth, values = data[:, 0], data[:, 1], data[:, column]

    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    dots = ax.scatter(x, -depth, c=values, s=POINT_SIZE, marker="s",
                      cmap="jet_r", vmin=VMIN, vmax=VMAX,
                      linewidths=0, rasterized=True)
    ax.set_xlabel("Distance x (m)")
    ax.set_ylabel("Depth (m; shown negative downward)")
    ax.set_title(f"{INPUT_FILE.name}: {VALUE.upper()} at each data point")

    ax.set_xlim(x.min() - 1000, x.max() + 1000)
    ax.set_ylim(-depth.max() - 1000, -depth.min() + 1000)

    # ax.set_xlim(0, 100000)
    # ax.set_ylim(-50000, 0)
    # ax.set_xticks(np.arange(0, 100001, 20000))   # 水平每 20000 m 一个刻度
    # ax.set_yticks(np.arange(-50000, 1, 10000))   # 纵向每 10000 m 一个刻度

    ax.grid(alpha=0.15)
    fig.colorbar(dots, ax=ax, label={"vp": "Vp (m/s)", "vs": "Vs (m/s)",
                                     "rho": "Density (kg/m³)"}[VALUE])
    fig.savefig(OUTPUT_FILE, dpi=DPI)
    plt.close(fig)
    print(f"已绘制 {len(data)} 个点：{OUTPUT_FILE}")


if __name__ == "__main__":
    main()
