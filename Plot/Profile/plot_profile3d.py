#!/usr/bin/env python3
"""读取文本文件前三列 X、Y、Z，绘制三维散点及 XY、YZ 投影。"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# ==================== 用户参数 ====================
ns=2
nr=3
path1="../../Output/Model/profile3d/"

INPUT_FILE = path1 + f"profile3d_s{ns}_r{nr}.txt"
OUTPUT_FILE = f"profile3d_s{ns}_r{nr}_distribution.png"
COORD_SCALE = 1.0       # 原始坐标乘以此系数；若原单位为 m，设 0.001 可转为 km
UNIT = ""               # 例如 "m" 或 "km"；应与 COORD_SCALE 对应
DEPTH_DOWN = False      # 第三列为向下增加的深度时，改为 True
POINT_SIZE = 6
CMAP = "viridis"
ELEV = 23               # 三维视角仰角（度）
AZIM = -55              # 三维视角方位角（度）
DPI = 300
SHOW = True             # 是否打开绘图窗口；无图形界面的服务器可设为 False
# ==================================================


def main():
    if COORD_SCALE <= 0:
        raise ValueError("COORD_SCALE must be positive")
    points = np.loadtxt(INPUT_FILE, usecols=(0, 1, 2), ndmin=2) * COORD_SCALE
    if len(points) == 0 or not np.isfinite(points).all():
        raise ValueError("Input coordinates must be nonempty and finite")
    x, y, z = points.T
    labels = [f"{name} ({UNIT})" if UNIT else name for name in ("X", "Y", "Z")]

    # 固定坐标轴仍需有显示宽度；三维坐标轴保持相同的单位长度比例。
    lower, upper = points.min(axis=0), points.max(axis=0)
    spans = upper - lower
    reference = spans.max() if spans.max() > 0 else 1.0
    widths = np.where(spans > 0, spans * 1.06, reference)
    centers = (lower + upper) / 2
    limits = [(c - w / 2, c + w / 2) for c, w in zip(centers, widths)]

    fig = plt.figure(figsize=(14, 7))
    grid = fig.add_gridspec(2, 2, left=0.04, right=0.97, bottom=0.12,
                           top=0.86, wspace=0.33, hspace=0.5,
                           width_ratios=[1.15, 1])
    ax3d = fig.add_subplot(grid[:, 0], projection="3d")
    ax3d.scatter(x, y, z, c=z, cmap=CMAP, s=POINT_SIZE, depthshade=False)
    ax3d.set(xlabel=labels[0], ylabel=labels[1], zlabel=labels[2],
             title="3D point distribution", xlim=limits[0],
             ylim=limits[1], zlim=limits[2])
    ax3d.set_box_aspect(widths)
    ax3d.view_init(elev=ELEV, azim=AZIM)
    ax3d.tick_params(labelsize=8, pad=0)

    axxy = fig.add_subplot(grid[0, 1])
    axxy.scatter(x, y, s=POINT_SIZE, color="#276c9c")
    axxy.set(xlabel=labels[0], ylabel=labels[1], title="XY projection (top view)",
             xlim=limits[0], ylim=limits[1])

    axyz = fig.add_subplot(grid[1, 1])
    axyz.scatter(y, z, c=z, cmap=CMAP, s=POINT_SIZE)
    axyz.set(xlabel=labels[1], ylabel=labels[2], title="YZ projection (profile view)",
             xlim=limits[1], ylim=limits[2])
    for ax in (axxy, axyz):
        ax.grid(alpha=0.2)
        ax.tick_params(labelsize=9)

    if DEPTH_DOWN:
        ax3d.invert_zaxis()
        axyz.invert_yaxis()

    fig.suptitle(f"{Path(INPUT_FILE).name} | {len(points):,} points", fontsize=16)
    direction = "downward" if DEPTH_DOWN else "upward"
    fig.text(0.5, 0.025, f"Z increases {direction}. Colors indicate Z coordinate.",
             ha="center", color="#555555")
    fig.savefig(OUTPUT_FILE, dpi=DPI)
    print(f"Saved: {Path(OUTPUT_FILE).resolve()}")
    for name, low, high in zip(("X", "Y", "Z"), lower, upper):
        print(f"{name}: {low:g} to {high:g}")
    if SHOW:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
